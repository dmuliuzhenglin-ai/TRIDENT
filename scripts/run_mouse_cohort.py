# -*- coding: utf-8 -*-
"""Driver: independent GSE162610 mouse cohort certification and cross-cohort
anchor (T10-b external information)."""
import os
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

import pandas as pd

from demos.realdata import (
    anchor_logits_from_scores, certify_logits, condition_consistency,
    cross_cohort_anchor)

MOUSE = r"D:\LDAM_Metabolism\data\processed\external_microglia_metadata.csv"
HUMAN_SUMMARY = r"D:\LDAM_Metabolism\results\realdata_certification.csv"
OUT = r"D:\LDAM_Metabolism\results"

mouse = pd.read_csv(MOUSE)
print(f"mouse cohort: {len(mouse)} cells")

L = anchor_logits_from_scores(mouse)
t0 = time.time()
res = certify_logits(L, rho_grid=(0.30, 0.50, 0.70, 0.90))
print(f"certification took {time.time()-t0:.1f}s")

print("\n=== mouse per-rho summary ===")
print(res["per_rho"].round(3).to_string(index=False))

for rho in (0.30, 0.90):
    print(f"\n=== time-point consistency @rho={rho} ===")
    print(condition_consistency(
        res["boxes"], rho, mouse["time"], "time")
        .round(3).to_string(index=False))

# cross-cohort anchor: mouse ambiguity at the known uninjured condition informs
# the human cohort budget (T10-b(ii), external independent data source).
human_summary = pd.read_csv(HUMAN_SUMMARY)
uninj = condition_consistency(res["boxes"], 0.30, mouse["time"], "time")
uninj_frac = 1.0 - float(
    uninj.loc[uninj["time"] == "Uninjured", "certified_fraction"].iloc[0])
anchor = cross_cohort_anchor(human_summary, uninj_frac, "mouse_Uninjured")
print("\n=== cross-cohort anchor ===")
print(anchor)

res["per_rho"].to_csv(os.path.join(OUT, "mouse_certification.csv"),
                      index=False)
pd.DataFrame([anchor]).to_csv(
    os.path.join(OUT, "cross_cohort_anchor.csv"), index=False)
print("\nsaved mouse_certification.csv and cross_cohort_anchor.csv")
