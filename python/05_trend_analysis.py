"""Trend tests (Table S2): section-mean annual series and DGO-scale trends.

- annual means per DGO, 1988-2021, 2002 excluded
- Sen's slope against calendar year (per year)
- Mann-Kendall test modified for serial correlation (Hamed and Rao, 1998)
- DGO-scale p-values corrected with the false discovery rate (Benjamini-Hochberg),
  separately for each metric; significant when q < 0.05
"""

import numpy as np
import pandas as pd
import pymannkendall as mk
from scipy.stats import theilslopes

from common import OUT, annual_means, load_change_points, load_raw, section_of

MIN_YEARS = 8  # DGOs with fewer yearly values are not tested
COLUMNS = {"ACw": "ACw (m)", "ACw_ON": "ACw O-N (m)", "Ww": "Ww (m)", "Vw": "Vw (m)", "BI": "BI (-)"}


def trend(series):
    """Sen's slope per year and modified Mann-Kendall p-value of a yearly series."""
    s = series.dropna().sort_index()
    slope = theilslopes(s.values, s.index.values)[0]
    p = mk.hamed_rao_modification_test(s.values).p
    return len(s), slope, p


def fdr(p):
    """Benjamini-Hochberg adjusted p-values (q-values); missing p-values stay missing."""
    p = np.asarray(p, dtype=float)
    out = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    order = np.argsort(p[ok])
    ranked = p[ok][order] * ok.sum() / np.arange(1, ok.sum() + 1)
    q = np.minimum(np.minimum.accumulate(ranked[::-1])[::-1], 1)
    vals = np.empty_like(q)
    vals[order] = q
    out[ok] = vals
    return out


ann = annual_means(load_raw())
cps = load_change_points()
ann["section"] = section_of(ann["DGO"], cps)

# DGO-scale trends
dgo_rows = []
for col in COLUMNS:
    res = [(dgo, *trend(g.set_index("year")[col])) for dgo, g in ann.groupby("DGO")
           if g[col].notna().sum() >= MIN_YEARS]
    t = pd.DataFrame(res, columns=["DGO", "years", "slope", "p"])
    t["q"] = fdr(t["p"])
    t["metric"] = col
    dgo_rows.append(t)
dgo_trends = pd.concat(dgo_rows)
dgo_trends["section"] = section_of(dgo_trends["DGO"], cps)
dgo_trends.to_csv(OUT / "dgo_trends.csv", index=False)

# section-mean annual series
rows = []
for col, label in COLUMNS.items():
    for sec, g in ann.groupby("section"):
        n_years, slope, p = trend(g.groupby("year")[col].mean())
        d = dgo_trends[(dgo_trends.metric == col) & (dgo_trends.section == sec)]
        sig = d["q"] < 0.05
        rows.append({
            "Metric (unit)": label,
            "Section": f"R{sec}",
            "Years": n_years,
            "Sen's slope (per year)": slope,
            "p (modified MK)": p,
            "DGOs decrease / increase (q < 0.05)":
                f"{(sig & (d.slope < 0)).sum()} / {(sig & (d.slope > 0)).sum()} of {len(d)}",
        })
table_s2 = pd.DataFrame(rows)
table_s2.to_csv(OUT / "table_S2_trends.csv", index=False)

pd.set_option("display.width", 200)
show = table_s2.copy()
show["Sen's slope (per year)"] = show["Sen's slope (per year)"].map(lambda v: f"{v:.4g}")
show["p (modified MK)"] = show["p (modified MK)"].map(lambda v: "< 0.001" if v < 0.001 else f"{v:.3f}")
print(show.to_string(index=False))
