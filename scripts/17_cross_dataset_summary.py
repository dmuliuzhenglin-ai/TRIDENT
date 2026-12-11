# -*- coding: utf-8 -*-
"""
17_cross_dataset_summary.py
Align the human (GSE138852) and mouse (GSE162610) trade-off statistics into one
reproducibility table and flag whether the effect direction agrees. The two
datasets differ in species, disease and platform, so matching effect sizes are
strong evidence the FR->cuproptosis coupling is not a cohort-specific artefact.

Outputs
-------
results/cross_dataset_consistency.csv
"""
from __future__ import annotations
import os
import numpy as np
import pandas as pd

import config as C

# harmonise analysis labels across the two cohorts
CANON = {
    "marginal Spearman": "marginal Spearman",
    "partial Spearman (condition)": "partial Spearman (condition)",
    "partial Spearman (injury)": "partial Spearman (condition)",
    "partial Spearman (condition+LDAM)": "partial Spearman (condition+LDAM)",
    "partial Spearman (injury+LDAM)": "partial Spearman (condition+LDAM)",
    "standardised regression FR coefficient": "standardised regression FR coefficient",
    "median-split odds ratio": "median-split odds ratio",
}
# null value for direction judgement: OR null = 1, everything else null = 0
NULL = {"median-split odds ratio": 1.0}


def load(path):
    d = pd.read_csv(path)
    d["analysis_canon"] = d["analysis"].map(CANON)
    d = d.dropna(subset=["analysis_canon"])
    return d


def main():
    hum = load(os.path.join(C.RESULTS, "WP2_tradeoff_summary.csv"))
    mus = load(os.path.join(C.RESULTS, "external_tradeoff_summary.csv"))

    rows = []
    for death in ["cuproptosis", "disulfidptosis"]:
        h = hum[hum["death_mode"] == death].set_index("analysis_canon")
        mm = mus[mus["death_mode"] == death].set_index("analysis_canon")
        for key in h.index:
            if key not in mm.index:
                continue
            hs, ms = float(h.loc[key, "statistic"]), float(mm.loc[key, "statistic"])
            null = NULL.get(key, 0.0)
            same = (hs > null and ms > null) or (hs < null and ms < null)
            rows.append({
                "death_mode": death,
                "analysis": key,
                "human_stat": round(hs, 4),
                "human_p": h.loc[key, "p"],
                "mouse_stat": round(ms, 4),
                "mouse_p": mm.loc[key, "p"],
                "same_direction": same,
            })

    out = pd.DataFrame(rows)
    out_path = os.path.join(C.RESULTS, "cross_dataset_consistency.csv")
    out.to_csv(out_path, index=False)

    print(out.to_string(index=False))
    n_agree = int(out["same_direction"].sum())
    print(f"\n{ n_agree}/{len(out)} matched effects share the same direction.")
    cu = out[out["death_mode"] == "cuproptosis"]
    print(f"Cuproptosis: {int(cu['same_direction'].sum())}/{len(cu)} directions agree.")
    print("Saved ->", out_path)


if __name__ == "__main__":
    main()
