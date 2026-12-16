"""Shared helpers for the Ganga riverscape analysis."""

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
OUT = ROOT / "outputs"
OUT.mkdir(exist_ok=True)

METRICS = ["ACw", "Ww", "Vw", "BI"]
EXCLUDED_YEARS = [2002]  # no scene met the cloud criterion over almost the whole reach


def load_raw():
    """One row per DGO and Landsat date (DGO 0 = Kanpur, 146 = Patna)."""
    df = pd.read_csv(DATA / "data_ganga_raw.csv", parse_dates=["DATE"])
    df["year"] = df["DATE"].dt.year
    df["month"] = df["DATE"].dt.month
    return df


def annual_means(raw, drop_excluded=True):
    """Annual mean of each metric per DGO, plus post-monsoon (Oct-Nov) ACw."""
    ann = raw.groupby(["DGO", "year"])[METRICS].mean()
    post = raw[raw["month"].isin([10, 11])].groupby(["DGO", "year"])["ACw"].mean()
    ann = ann.join(post.rename("ACw_ON")).reset_index()
    if drop_excluded:
        ann = ann[~ann["year"].isin(EXCLUDED_YEARS)]
    return ann


def load_change_points():
    """First DGO of each new section, as saved by R/changepoints_segneigh.R."""
    path = OUT / "change_points.csv"
    if not path.exists():
        raise SystemExit("outputs/change_points.csv not found: run R/changepoints_segneigh.R first")
    cp = pd.read_csv(path)
    return sorted(cp["first_DGO_of_new_section"].astype(int).tolist())


def section_of(dgo, change_points):
    """Section number (1, 2, ...) for each DGO."""
    return np.searchsorted(change_points, dgo, side="right") + 1
