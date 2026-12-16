"""Riverscape metrics from the GEE export (gee/02_riverscape_timeseries.js).

Per DGO and date:
  area  = pixel count x 900 m2 (30-m pixels)
  ACw, Ww, Vw = area / DGO length (equivalent widths)
  BI    = (wetted perimeter / 2) / DGO length
Writes data/data_ganga_raw.csv (one row per DGO and date).
"""

import argparse
from pathlib import Path

import geopandas as gpd
import pandas as pd

from common import DATA, OUT

PIXEL_AREA_M2 = 30 * 30
MIN_COVERAGE = 0.99  # share of the DGO covered by valid pixels of the scene

parser = argparse.ArgumentParser()
parser.add_argument("csv", nargs="+", help="CSV file(s) exported from GEE")
parser.add_argument("--dgos", default=OUT / "ganga_dgos_utm44n.gpkg")
parser.add_argument("--out", default=DATA / "data_ganga_raw.csv")
args = parser.parse_args()

gee = pd.concat([pd.read_csv(f) for f in args.csv], ignore_index=True)
length = gpd.read_file(args.dgos)[["DGO", "length_m"]]
df = gee.merge(length, on="DGO", how="left", validate="many_to_one")
if df["length_m"].isna().any():
    raise SystemExit(f"DGOs missing from {args.dgos}: {sorted(df.loc[df.length_m.isna(), 'DGO'].unique())}")

# keep DGOs that lie fully inside the scene
df["coverage"] = df["n_valid"] / df["n_mwre"]
n_all = len(df)
df = df[df["coverage"] >= MIN_COVERAGE]

# overlapping scenes of the same day: keep the one covering the DGO best
df = (df.sort_values(["DGO", "DATE", "coverage", "mwre_cloud"], ascending=[True, True, False, True])
        .drop_duplicates(["DGO", "DATE"]))

out = pd.DataFrame({
    "ID": df["DGO"] + 1,
    "DGO": df["DGO"],
    "DATE": df["DATE"],
    "ACw": df["n_active"] * PIXEL_AREA_M2 / df["length_m"],
    "Ww": df["n_wet"] * PIXEL_AREA_M2 / df["length_m"],
    "Vw": df["n_veg"] * PIXEL_AREA_M2 / df["length_m"],
    "BI": df["wet_perimeter_m"] / 2 / df["length_m"],
}).sort_values(["DATE", "DGO"])

Path(args.out).parent.mkdir(parents=True, exist_ok=True)
out.to_csv(args.out, index=False)
print(f"{n_all} DGO-scene rows read, {len(out)} DGO-date rows kept "
      f"({out.DATE.nunique()} dates, DGOs {out.DGO.min()} to {out.DGO.max()})")
print(f"Saved {args.out}")
