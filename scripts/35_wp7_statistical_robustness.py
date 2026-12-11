# -*- coding: utf-8 -*-
"""
WP7 driver: hierarchical, sample-level, lag, IV, permutation and sensitivity
inference that addresses the cell-level pseudoreplication limitation.
Writes wp7_* tables to results/.
"""
import os, sys, numpy as np, pandas as pd
import config as C
from demos.robustness import (mixed_effects_model, sample_level_inference,
                              lagged_time_analysis, iv_2sls,
                              permutation_null, sensitivity_grid)

RES = C.RESULTS
np.random.seed(C.SEED)

# ---------------------------------------------------------------- load
mouse = pd.read_csv(os.path.join(C.DATA_PROC, "decision_model_external.csv"))
human = pd.read_csv(os.path.join(C.DATA_PROC, "decision_model_human.csv"))
human["donor"] = human["barcode"].str.split("_", n=1).str[1]

# ============================================================ 1. LMM
lmm_rows = []
lmm_rows.append(mixed_effects_model(
    mouse, "L_cupro", "FR_score", "sample_id", covariates=["is_injured"]))
lmm_rows.append(mixed_effects_model(
    mouse, "P_cupro", "FR_score", "sample_id", covariates=["is_injured"]))
lmm_rows.append(mixed_effects_model(
    human, "L_cupro", "FR_score", "donor"))
lmm = pd.DataFrame(lmm_rows)
lmm.to_csv(os.path.join(RES, "wp7_lmm_summary.csv"), index=False)
print("=== 1. Linear mixed models (REML) ===")
print(lmm[["outcome","n_groups","beta","ci_low","ci_high","p",
            "icc_unconditional","icc_conditional","converged"]].to_string(index=False))

# ============================================================ 2. sample level
sl_rows = []
for outcome in ["L_cupro", "P_cupro"]:
    r = sample_level_inference(mouse, outcome, "FR_score", "sample_id",
                               seed=C.SEED)
    r["outcome"] = outcome
    sl_rows.append(r)
hr = sample_level_inference(human, "L_cupro", "FR_score", "donor", seed=C.SEED)
hr["outcome"] = "human L_cupro"
sl_rows.append(hr)
sl = pd.DataFrame(sl_rows)
sl.to_csv(os.path.join(RES, "wp7_sample_level.csv"), index=False)
print("\n=== 2. Sample-level (animal/donor) inference ===")
print(sl[["outcome","n_samples","spearman","perm_p","boot_ci_low",
          "boot_ci_high"]].to_string(index=False))

# ============================================================ 3. lag
time_order = {"Uninjured": 0, "1dpi": 1, "3dpi": 3, "7dpi": 7}
lag = lagged_time_analysis(mouse, "L_cupro", "FR_score", "time", time_order)
lag.to_csv(os.path.join(RES, "wp7_lag.csv"), index=False)
print("\n=== 3. Time cross-lag (mouse) ===")
print(lag.to_string(index=False))

# ============================================================ 4. IV
iv = iv_2sls(mouse, "L_cupro", "FR_score", "disulfidptosis_score",
              covariates=["is_injured"])
iv["iv_credible"] = bool(
    iv["first_stage_F"] >= 10 and abs(iv["iv_beta"]) <= 3 * abs(iv["ols_beta"]))
iv["interpretation"] = (
    "credible" if iv["iv_credible"] else
    "invalid/weak instrument: exclusion violated, do not use for causal claim")
pd.DataFrame([iv]).to_csv(os.path.join(RES, "wp7_iv.csv"), index=False)
print("\n=== 4. IV-2SLS (instrument: disulfidptosis score) ===")
print(pd.DataFrame([iv]).to_string(index=False))

# ============================================================ 5. permutation null
pn = permutation_null(mouse, "L_cupro", "FR_score", "sample_id",
                      n_perm=1000, seed=C.SEED)
pd.DataFrame([{k: v for k, v in pn.items() if k != "null_values"}]).to_csv(
    os.path.join(RES, "wp7_permutation_null.csv"), index=False)
pd.DataFrame({"null_value": pn["null_values"]}).to_csv(
    os.path.join(RES, "wp7_permutation_null_distribution.csv"), index=False)
print("\n=== 5. Within-group permutation null ===")
print(pd.DataFrame([pn]).to_string(index=False))

# ============================================================ 6. sensitivity
m_settings = {
    "all": lambda d: d,
    "injured_only": lambda d: d[d["is_injured"] == 1],
    "uninjured_only": lambda d: d[d["is_injured"] == 0],
    "top_half_FR": lambda d: d[d["FR_score"] >= d["FR_score"].median()],
    "bottom_half_FR": lambda d: d[d["FR_score"] < d["FR_score"].median()],
}
h_settings = {
    "all": lambda d: d,
    "AD_only": lambda d: d[d["condition"] == "AD"],
    "control_only": lambda d: d[d["condition"] == "ct"],
    "top_half_FR": lambda d: d[d["FR_score"] >= d["FR_score"].median()],
    "bottom_half_FR": lambda d: d[d["FR_score"] < d["FR_score"].median()],
}
sens = pd.concat([
    sensitivity_grid(mouse, "L_cupro", "FR_score", m_settings).assign(cohort="mouse"),
    sensitivity_grid(mouse, "P_cupro", "FR_score", m_settings).assign(cohort="mouse"),
    sensitivity_grid(human, "L_cupro", "FR_score", h_settings).assign(cohort="human"),
], ignore_index=True)
sens.to_csv(os.path.join(RES, "wp7_sensitivity.csv"), index=False)
print("\n=== 6. Sensitivity across settings ===")
print(sens.to_string(index=False))

print("\nWP7 statistical robustness tables written.")
