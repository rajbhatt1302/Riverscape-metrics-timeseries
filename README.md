# Riverscape-metrics-timeseries

Code and data for the Ganga riverscape study (Kanpur to Patna, 147 DGOs of about 6 km, LANDSAT 1988-2021):

*An R-based workflow and user interfaces to explore multi-spatiotemporal patterns of riverscapes using Google Earth Engine and LANDSAT data archives: Insight from the Ganga River*

The scripts follow the steps of the Materials and Methods section. 

## Workflow

| Step | Script |
|---|---|
| 1. Maximum Wetted Riverscape Extent (MWRE) from JRC Global Surface Water, 1988-2021 | `gee/01_mwre_jrc.js` |
| 2. Vectorise the MWRE and draw its centreline | `python/01_mwre_centreline.py` |
| 3. Split the MWRE into 6-km DGOs (0 to 146, upstream to downstream) | `python/02_dgo_segmentation.py` |
| 4. LANDSAT pixel counts and wetted-channel perimeter per DGO and date | `gee/02_riverscape_timeseries.js` |
| 5. Equivalent widths (ACw, Ww, Vw) and braiding index (BI) | `python/03_riverscape_metrics.py` |
| 6. Change-points on the four metrics (Segment Neighbourhood) | `R/changepoints_segneigh.R` |
| 7. Section summaries and correlations (Table S1) | `python/04_section_summary.py` |
| 8. Trends: Sen's slope and modified Mann-Kendall (Table S2) | `python/05_trend_analysis.py` |


## Files

**gee/** (run in the Google Earth Engine code editor)

- `01_mwre_jrc.js`: takes the monthly water maps of JRC Global Surface Water (1988-2021) and keeps every pixel that was water in at least one month. The result is the MWRE raster, exported as `MWRE_1988_2021.tif`.
- `02_riverscape_timeseries.js`: filters LANDSAT 5, 7 and 8 surface reflectance scenes for cloud cover within the MWRE, fills the LANDSAT 7 scan-line gaps, computes MNDWI and NDVI, classifies wetted channel, active channel and vegetation, and exports for every DGO and date the pixel count of each class and the wetted-channel perimeter.

**python/**

- `common.py`: shared settings and helper functions used by the other scripts, so they all read the data and define sections in the same way. It sets the folder paths and the list of metrics, excludes 2002, reads `data_ganga_raw.csv`, computes annual means per DGO (with the October-November ACw), reads the change-points saved by the R script and assigns each DGO to its section. It is not run on its own.
- `01_mwre_centreline.py`: turns the MWRE raster into a polygon (EPSG:32644) and draws its centreline with the `centerline` library, from Kanpur downstream. Output: `mwre_polygon.gpkg`, `mwre_centreline.gpkg`.
- `02_dgo_segmentation.py`: every 6 km along the centreline, draws a line perpendicular to the centreline across the full width of the MWRE, splits the polygon with all lines together and numbers the DGOs from 0 (upstream) to 146. Output: `ganga_dgos_utm44n.gpkg`, and `ganga_dgos_wgs84.shp` for upload to Earth Engine.
- `03_riverscape_metrics.py`: reads the Earth Engine export, multiplies pixel counts by 900 m2 and divides by the DGO length to get ACw, Ww and Vw, and computes BI from the wetted perimeter. Output: `data/data_ganga_raw.csv`.
- `04_section_summary.py`: median corridor width (ACw + Vw) and water occupancy of each section, and the Spearman correlations of Table S1. Output: `section_summary.csv`, `table_S1_spearman.csv`.
- `05_trend_analysis.py`: Sen's slope and the modified Mann-Kendall test for the section-mean annual series and for each DGO, with the false discovery rate correction (Table S2). Output: `table_S2_trends.csv`, `dgo_trends.csv`.

**R/**

- `changepoints_segneigh.R`: Segment Neighbourhood change-point detection with the cost summed over the four metrics, and a check of each metric against `cpt.mean()` of the `changepoint` package. Output: `ganga_change_points_joint.csv`, and `change_points.csv` for the Python scripts.


## How to run

```bash
pip install -r requirements.txt

# 1. change-points (run from the repository folder; needs dplyr and changepoint)
Rscript R/changepoints_segneigh.R

# 2. section summaries and trends (run from the python folder)
cd python
python 04_section_summary.py
python 05_trend_analysis.py
```

Rebuilding the dataset from the start:

1. Run `gee/01_mwre_jrc.js` in the Earth Engine code editor and download the MWRE raster.
2. `python 01_mwre_centreline.py --raster MWRE_1988_2021.tif`
3. `python 02_dgo_segmentation.py`, then upload `outputs/ganga_dgos_wgs84.shp` to Earth Engine.
4. Set the asset paths in `gee/02_riverscape_timeseries.js`, run it and download the CSV.
5. `python 03_riverscape_metrics.py ganga_riverscape_gee.csv`

Results are written to `outputs/`.

## Licence

GPL-2.0 (see `LICENSE`).
