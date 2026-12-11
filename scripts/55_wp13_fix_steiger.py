# -*- coding: utf-8 -*-
"""Fix Steiger p for FinnGen pairs whose sample_size is missing (use ncase+ncontrol)."""
import os, json, numpy as np, pandas as pd
from scipy import stats
# Portable repo root (this script lives in <ROOT>/scripts).
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
gwinfo = json.load(open(os.path.join(ROOT, "data", "reference", "opengwas_gwasinfo.json")))
st = pd.read_csv(os.path.join(ROOT, "results", "wp13_steiger.csv"))
st["note"] = st["note"].astype("object").where(st["note"].notna(), "")

def sample_n(i):
    d = gwinfo[i]
    if d.get("sample_size"): return d["sample_size"]
    nc, nct = d.get("ncase"), d.get("ncontrol")
    if nc and nct: return nc + nct
    return None

for i, r in st.iterrows():
    if not np.isnan(r["steiger_p"]):
        continue
    nx = sample_n(r["exposure_id"]); ny = sample_n(r["outcome_id"])
    if not nx or not ny:
        st.loc[i, "note"] = "sample size unavailable; direction only"
        continue
    rx, ry = np.sqrt(max(r["r2_exposure"], 0)), np.sqrt(max(r["r2_outcome"], 0))
    neff = max(min(nx, ny), 4)
    z = (np.arctanh(min(rx, 0.999)) - np.arctanh(min(ry, 0.999))) * np.sqrt(neff - 3)
    st.loc[i, "steiger_p"] = 2 * stats.norm.sf(abs(z))
    st.loc[i, "note"] = f"n={neff} (ncase+ncontrol)"
st.to_csv(os.path.join(ROOT, "results", "wp13_steiger.csv"), index=False)
print(st.to_string(index=False, float_format=lambda x: f"{x:.4g}"))
