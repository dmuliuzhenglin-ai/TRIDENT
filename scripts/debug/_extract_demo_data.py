# -*- coding: utf-8 -*-
"""Extract real WP5 results into compact JSON for the static TRIDENT web demo."""
import json
import pandas as pd
import numpy as np

ROOT = "D:/LDAM_Metabolism"
out = {}

# representative baseline liabilities: a real high-FR (high P_cupro) cell
dm = pd.read_csv(f"{ROOT}/data/processed/decision_model_human.csv")
target = float(dm["P_cupro"].quantile(0.75))
idx = (dm["P_cupro"] - target).abs().idxmin()
rep = dm.loc[idx]
out["baseline_L"] = {d: round(float(rep[f"L_{d}"]), 4)
                     for d in ("cupro", "disulf", "ferro")}
out["baseline_P"] = {d: round(float(rep[f"P_{d}"]), 4)
                     for d in ("cupro", "disulf", "ferro")}

# decision validation (human liabilities)
val = pd.read_csv(f"{ROOT}/results/decision_model_validation.csv")
hv = val[val.model == "human"]
out["validation"] = [
    {"liability": r.liability, "rho": round(float(r.spearman_vs_signature), 3)}
    for r in hv[hv.liability.isin(["cupro", "disulf", "ferro"])].itertuples()]

# generalizability (23 cell types)
gen = pd.read_csv(f"{ROOT}/results/generalizability_by_celltype.csv")
out["generalizability"] = [
    {"celltype": f"{'H' if 'human' in r.cohort else 'M'}:{r.celltype}",
     "rho": round(float(r.rho_FR_cupro), 3),
     "fdr_sig": bool(r.FDR < 0.05)}
    for r in gen.itertuples()]

# SHAP top 15 (mouse), aggregate across classes
sh = pd.read_csv(f"{ROOT}/results/shap_global_importance.csv")
sh = (sh[sh.cohort == "mouse"].groupby("feature")
      .agg(total=("mean_abs_shap", "sum"), rank=("overall_feature_rank", "first"))
      .sort_values("rank").head(15))
out["shap"] = [{"feature": i, "value": round(float(r.total), 3)}
               for i, r in sh.iterrows()]

# pseudotime binned curves
pt = pd.read_csv(f"{ROOT}/results/trajectory_binned_curves.csv")
out["pseudotime"] = {}
for cohort, grp in pt.groupby("cohort"):
    key = "human" if "human" in cohort else "mouse"
    out["pseudotime"][key] = [
        {"t": round(float(r.pseudotime), 3),
         "cupro": round(float(r.P_cupro), 3),
         "disulf": round(float(r.P_disulf), 3),
         "ferro": round(float(r.P_ferro), 3)}
        for r in grp.itertuples()]

with open(f"{ROOT}/release/demo_data.json", "w", encoding="utf-8") as f:
    json.dump(out, f, ensure_ascii=False)
print(json.dumps(out, ensure_ascii=False)[:600])
print("...keys:", list(out.keys()))
