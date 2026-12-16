// Riverscape characteristics per DGO and date from the Landsat archive.
// Steps as in Section 3.3 and 3.4 of the paper:
//   Landsat Collection 2 Level-2 surface reflectance, 30 m, native UTM of each scene
//   L5 Jan 1988 - Nov 2011, L7 Dec 2011 - Feb 2013, L8 Mar 2013 - Oct 2021
//   scenes kept when cloud < 2% within the MWRE
//   L7 scan-line gaps filled with the mean of the two neighbouring lines
//   wetted channel: MNDWI > -0.05 and NDVI < 0.025
//   active channel: NDVI < 0.08, vegetation: NDVI > 0.08
//   pixel counts per class and wetted-channel perimeter (vectorised) per DGO
// Output table goes to python/03_riverscape_metrics.py.

// DGOs from python/02_dgo_segmentation.py (ganga_dgos_wgs84.shp), property 'DGO'
var dgos = ee.FeatureCollection('users/YOUR_USER/ganga_dgos');
var mwre = dgos.geometry(1);

var MAX_CLOUD = 0.02;

// common band names: green, red, nir, swir1
var SENSORS = [
  {id: 'LANDSAT/LT05/C02/T1_L2', name: 'L5', start: '1988-01-01', end: '2011-12-01',
   bands: ['SR_B2', 'SR_B3', 'SR_B4', 'SR_B5']},
  {id: 'LANDSAT/LE07/C02/T1_L2', name: 'L7', start: '2011-12-01', end: '2013-03-01',
   bands: ['SR_B2', 'SR_B3', 'SR_B4', 'SR_B5']},
  {id: 'LANDSAT/LC08/C02/T1_L2', name: 'L8', start: '2013-03-01', end: '2021-11-01',
   bands: ['SR_B3', 'SR_B4', 'SR_B5', 'SR_B6']}
];
var NAMES = ['green', 'red', 'nir', 'swir1'];

// QA_PIXEL bits 1 (dilated cloud), 3 (cloud) and 4 (cloud shadow)
function cloudMask(img) {
  var qa = img.select('QA_PIXEL');
  return qa.bitwiseAnd(1 << 1).neq(0)
    .or(qa.bitwiseAnd(1 << 3).neq(0))
    .or(qa.bitwiseAnd(1 << 4).neq(0));
}

// share of cloudy pixels within the part of the MWRE covered by the scene
function addCloudShare(img) {
  var proj = img.select('QA_PIXEL').projection();
  var share = cloudMask(img).rename('cloud').reduceRegion({
    reducer: ee.Reducer.mean(), geometry: mwre, crs: proj, scale: 30, maxPixels: 1e13
  }).get('cloud');
  return img.set('mwre_cloud', share);
}

// surface reflectance scaling for Collection 2: DN * 0.0000275 - 0.2
function reflectance(img, bands) {
  return img.select(bands, NAMES).multiply(0.0000275).add(-0.2);
}

// L7 SLC-off: a missing pixel takes the mean of the lines above and below
function fillGaps(sr) {
  var lines = ee.Kernel.fixed(1, 3, [[1], [0], [1]], 0, 1, false);
  var filled = sr.reduceNeighborhood({reducer: ee.Reducer.mean(), kernel: lines})
    .rename(NAMES);
  return sr.unmask(filled);  // only inside the scene footprint
}

function perDgo(img, sensor) {
  var sr = reflectance(img, sensor.bands);
  if (sensor.name === 'L7') {
    sr = fillGaps(sr);
  }
  var proj = img.select('QA_PIXEL').projection();
  var mndwi = sr.normalizedDifference(['green', 'swir1']);
  var ndvi = sr.normalizedDifference(['nir', 'red']);

  var valid = sr.select('green').mask().gt(0).unmask(0);
  var wet = mndwi.gt(-0.05).and(ndvi.lt(0.025));
  var active = ndvi.lt(0.08);
  var veg = ndvi.gt(0.08);

  var counts = ee.Image.cat([
    ee.Image.constant(1).rename('n_mwre'),
    valid.rename('n_valid'),
    wet.unmask(0).rename('n_wet'),
    active.unmask(0).rename('n_active'),
    veg.unmask(0).rename('n_veg')
  ]);

  var date = ee.Date(img.get('system:time_start')).format('YYYY-MM-dd');
  var scene = img.get('system:index');

  return dgos.filterBounds(img.geometry()).map(function (dgo) {
    var g = dgo.geometry();
    var n = counts.reduceRegion({
      reducer: ee.Reducer.sum().unweighted(), geometry: g, crs: proj, scale: 30, maxPixels: 1e10
    });
    // wetted channel vectorised inside the DGO, perimeter in metres
    var polys = wet.selfMask().reduceToVectors({
      geometry: g, crs: proj, scale: 30, geometryType: 'polygon',
      eightConnected: false, maxPixels: 1e10
    });
    var perimeter = polys.map(function (p) {
      return p.set('perim', p.geometry().perimeter(1, proj));
    }).aggregate_sum('perim');

    return ee.Feature(null, n)
      .set('DGO', dgo.get('DGO'))
      .set('DATE', date)
      .set('sensor', sensor.name)
      .set('scene', scene)
      .set('mwre_cloud', img.get('mwre_cloud'))
      .set('wet_perimeter_m', perimeter);
  });
}

var tables = SENSORS.map(function (s) {
  var scenes = ee.ImageCollection(s.id)
    .filterBounds(mwre)
    .filterDate(s.start, s.end)
    .map(addCloudShare)
    .filter(ee.Filter.lt('mwre_cloud', MAX_CLOUD));
  print(s.name + ' scenes kept', scenes.size());
  return scenes.map(function (img) { return perDgo(img, s); }).flatten();
});

var result = ee.FeatureCollection(tables).flatten();

Export.table.toDrive({
  collection: result,
  description: 'ganga_riverscape_gee',
  fileFormat: 'CSV',
  selectors: ['DGO', 'DATE', 'sensor', 'scene', 'mwre_cloud', 'n_mwre', 'n_valid',
              'n_wet', 'n_active', 'n_veg', 'wet_perimeter_m']
});
