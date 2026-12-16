"""Corridor width and water occupancy of each section, and Table S1 (correlations).

All values use the annual means per DGO (2002 excluded).
Corridor width = ACw + Vw.
"""

import pandas as pd

from common import METRICS, OUT, annual_means, load_change_points, load_raw, section_of

ann = annual_means(load_raw())
cps = load_change_points()
ann["section"] = section_of(ann["DGO"], cps)

ann["corridor"] = ann["ACw"] + ann["Vw"]
ann["occ_corridor"] = ann["Ww"] / ann["corridor"]
ann["occ_active"] = ann["Ww"] / ann["ACw"]

rows = []
for sec, g in ann.groupby("section"):
    rows.append({
        "section": f"R{sec}",
        "DGOs": f"{g.DGO.min()}-{g.DGO.max()} ({g.DGO.nunique()})",
        "corridor_width_median_m": round(g["corridor"].median()),
        "water_share_of_corridor_pct": round(100 * g["occ_corridor"].median(), 1),
        "water_share_of_active_channel_pct": round(100 * g["occ_active"].median(), 1),
        "Vw_median_m": round(g["Vw"].median()),
    })
summary = pd.DataFrame(rows)
summary.to_csv(OUT / "section_summary.csv", index=False)
print(summary.to_string(index=False))

# Table S1: Spearman correlations
# lower triangle: DGO medians of the annual means (n = 147)
# upper triangle: all DGO-year annual means
by_dgo = ann.groupby("DGO")[METRICS].median().corr("spearman")
all_years = ann.dropna(subset=METRICS)
by_year = all_years[METRICS].corr("spearman")

table_s1 = by_dgo.copy()
for i, a in enumerate(METRICS):
    for j, b in enumerate(METRICS):
        if j > i:
            table_s1.loc[a, b] = by_year.loc[a, b]
table_s1 = table_s1.round(3)
table_s1.to_csv(OUT / "table_S1_spearman.csv")
print(f"\nTable S1 (lower: n = {ann.DGO.nunique()} DGOs, upper: n = {len(all_years)} DGO-years)")
print(table_s1)
