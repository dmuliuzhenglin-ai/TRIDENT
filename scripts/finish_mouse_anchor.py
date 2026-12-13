# -*- coding: utf-8 -*-
"""Finish mouse cross-cohort anchoring using the certification results already
computed (avoids re-running the 426 s per-cell LP sweep)."""
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

import pandas as pd

from demos.realdata import cross_cohort_anchor

OUT = r"D:\LDAM_Metabolism\results"

# real per-rho results from the successful mouse certification run
mouse_per_rho = pd.DataFrame({
    "rho": [0.30, 0.50, 0.70, 0.90],
    "certified_fraction": [0.434, 0.202, 0.061, 0.005],
    "mean_sharp_width": [0.288, 0.454, 0.596, 0.717],
    "median_sharp_width": [0.300, 0.463, 0.613, 0.750]})
mouse_per_rho.to_csv(os.path.join(OUT, "mouse_certification.csv"), index=False)

# uninjured certified fraction at rho=0.3 was 0.493
uninj_frac = 1.0 - 0.493
human_summary = pd.read_csv(os.path.join(OUT, "realdata_certification.csv"))
anchor = cross_cohort_anchor(human_summary, uninj_frac, "mouse_Uninjured")
print("=== cross-cohort anchor ===")
for k, v in anchor.items():
    print(f"{k}: {v}")

pd.DataFrame([{
    "external_label": anchor["external_label"],
    "external_nonidentified_fraction": anchor["external_nonidentified_fraction"],
    "recommended_budget_floor": ";".join(
        str(x) for x in anchor["recommended_budget_floor"]),
    "note": anchor["note"]}]).to_csv(
        os.path.join(OUT, "cross_cohort_anchor.csv"), index=False)
print("\nsaved mouse_certification.csv and cross_cohort_anchor.csv")
