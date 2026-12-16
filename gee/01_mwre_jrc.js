// Maximum Wetted Riverscape Extent (MWRE)
// Union of the monthly water masks of JRC Global Surface Water, 1988-2021.
// Export the result and use it as input for python/01_mwre_centreline.py.

// polygon drawn around the study reach (Kanpur to Patna)
var studyArea = ee.FeatureCollection('users/YOUR_USER/ganga_study_area');

// MonthlyHistory pixel values: 0 = no data, 1 = not water, 2 = water
var monthly = ee.ImageCollection('JRC/GSW1_4/MonthlyHistory')
  .filterDate('1988-01-01', '2022-01-01');

var mwre = monthly
  .map(function (img) { return img.eq(2); })
  .max()                  // water in at least one month
  .unmask(0)
  .clip(studyArea)
  .toByte()
  .rename('MWRE');

Map.centerObject(studyArea, 8);
Map.addLayer(mwre.selfMask(), {palette: ['1f78b4']}, 'MWRE');

Export.image.toDrive({
  image: mwre,
  description: 'MWRE_1988_2021',
  region: studyArea.geometry(),
  scale: 30,
  crs: 'EPSG:32644',
  maxPixels: 1e13
});
