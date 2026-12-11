# -*- coding: utf-8 -*-
"""
WP6  Algorithmic / computational-tool contributions (A-D) on real cohorts.
=========================================================================
Runs the four new methods on the human (GSE138852) and mouse (GSE162610)
microglia and writes auditable result tables:

  A constrained maximum-entropy allocation (biochemical hard gates)
  B invariant causal prediction across cohorts + structural counterfactuals
  C group split-conformal uncertainty (coverage guarantee)
  D end-to-end differentiable surrogate (agreement, integrated gradients,
    gradient-based minimal counterfactual)

Everything is fully computational; no wet-lab data are introduced.
"""
import os, sys, numpy as np, pandas as pd
import config as C
from demos.model import DEATH_MODES, softmax
from demos.allocation import (constrained_allocation, compare_with_unconstrained,
                              biochemical_gates)
from demos.icp import icp, structural_counterfactual
from demos.conformal import conformal_predict, coverage_curve
from demos.differentiable import DifferentiableDeathModel

np.random.seed(C.SEED)
PROC, RES = C.DATA_PROC, C.RESULTS
DEATHS = list(DEATH_MODES)
MODE_IDX = {d: i for i, d in enumerate(DEATHS)}

MOD_TCA = [f"M_{i}" for i in range(7, 14)]
MOD_LIPOYL = ["M_9", "M_10"]
MOD_GSH = ["M_23", "M_26"]
MOD_PPP = ["M_33"]
MOD_FAO = ["M_35"]


def zvec(x):
    x = np.asarray(x, float)
    sd = x.std(ddof=0)
    return (x - x.mean()) / (sd if sd > 0 else 1.0)


def _mean_present(df, cols):
    cols = [c for c in cols if c in df.columns]
    return df[cols].mean(axis=1).to_numpy() if cols else None


def build_Z(scores, flux=None):
    """Standardised mechanistic axes (the exact input to the gate functions)."""
    raw = {
        "cupro_g": scores["cuproptosis_score"].to_numpy(float),
        "disulf_g": scores["disulfidptosis_score"].to_numpy(float),
        "FR": scores["FR_score"].to_numpy(float),
        "ldam": scores["LDAM_score"].to_numpy(float),
    }
    if flux is not None:
        raw["tca"] = _mean_present(flux, MOD_TCA)
        raw["lipoyl"] = _mean_present(flux, MOD_LIPOYL)
        raw["gsh"] = _mean_present(flux, MOD_GSH)
        raw["ppp"] = _mean_present(flux, MOD_PPP)
        raw["fao"] = _mean_present(flux, MOD_FAO)
    return {k: zvec(v) for k, v in raw.items()}


def L_matrix(dec):
    return np.column_stack([dec[f"L_{d}"] for d in DEATHS])


def P_matrix(dec):
    return np.column_stack([dec[f"P_{d}"] for d in DEATHS])


# ---------------------------------------------------------------- load
hmeta = pd.read_csv(os.path.join(PROC, "microglia_death_metadata.csv")).rename(
    columns={"ldam_score": "LDAM_score"})
flux = pd.read_csv(os.path.join(PROC, "scfea_output", "microglia_flux.csv")).rename(
    columns={"Unnamed: 0": "barcode"}).set_index("barcode")
flux = flux.loc[hmeta["barcode"].to_numpy()].reset_index(drop=True)
hdec = pd.read_csv(os.path.join(PROC, "decision_model_human.csv"))
hgroups = hmeta["barcode"].str.split("_", n=1).str[1].to_numpy()

mmeta = pd.read_csv(os.path.join(PROC, "external_microglia_metadata.csv"))
mdec = pd.read_csv(os.path.join(PROC, "decision_model_external.csv"))
mgroups = mdec["sample_id"].to_numpy()

Zh, Zm = build_Z(hmeta, flux), build_Z(mmeta)
Lh, Lm = L_matrix(hdec), L_matrix(mdec)
Ph, Pm = P_matrix(hdec), P_matrix(mdec)

# ============================================================ A
def run_A(L, Z, tag):
    detail = constrained_allocation(L, Z)
    cmp = compare_with_unconstrained(L, Z)
    cmp.insert(0, "cohort", tag)
    cmp.attrs["mean_kl"] = compare_with_unconstrained(L, Z).attrs["mean_kl_divergence"]
    cmp.attrs["slsqp_err"] = detail.attrs["max_slsqp_discrepancy"]
    detail.insert(0, "cohort", tag)
    return detail, cmp

hA_detail, hA_cmp = run_A(Lh, Zh, "human")
mA_detail, mA_cmp = run_A(Lm, Zm, "mouse")
pd.concat([hA_cmp, mA_cmp], ignore_index=True).to_csv(
    os.path.join(RES, "wp6_A_allocation_comparison.csv"), index=False)
print("=== A: allocation comparison ===")
print(pd.concat([hA_cmp, mA_cmp]).to_string(index=False))
print("SLSQP discrepancy human/mouse:",
      round(hA_detail.attrs["max_slsqp_discrepancy"], 2),
      round(mA_detail.attrs["max_slsqp_discrepancy"], 2))

# ============================================================ B
COMMON = ["LDAM_score", "FR_score", "cuproptosis_score", "disulfidptosis_score"]


def common_block(meta, env_label):
    Xb = np.column_stack([zvec(meta[c]) for c in COMMON])
    eb = np.full(len(meta), env_label)
    return Xb, eb


Xh, eh = common_block(hmeta, "human")
Xm, em = common_block(mmeta, "mouse")
Xall = np.vstack([Xh, Xm])
eall = np.concatenate([eh, em])
Lall = np.vstack([Lh, Lm])

# environments for within-cohort ICP
env_mouse = mdec["time"].to_numpy()
env_human = hmeta["condition"].to_numpy()


def run_icp_scope(X, L, env, scope):
    rows, info = [], {}
    for j, d in enumerate(DEATHS):
        info[d] = {}
        for strict in (True, False):
            tab, parents = icp(X, L[:, j], env, COMMON, alpha=0.05,
                               test_variance=strict)
            crit = "strict" if strict else "coefficient-stability"
            info[d][crit] = parents
            info[d][crit + "_maximal"] = tab.attrs["maximal_accepted_set"]
            t = tab.copy()
            t["target_liability"] = d
            t["scope"] = scope
            t["criterion"] = crit
            rows.append(t)
    return pd.concat(rows, ignore_index=True), info


cross_tbl, cross_info = run_icp_scope(Xall, Lall, eall, "cross_cohort")
mouse_tbl, mouse_info = run_icp_scope(Xm, Lm, env_mouse, "within_mouse_time")
human_tbl, human_info = run_icp_scope(Xh, Lh, env_human, "within_human_condition")

icp_df = pd.concat([cross_tbl, mouse_tbl, human_tbl], ignore_index=True)
icp_df.to_csv(os.path.join(RES, "wp6_B_icp_tests.csv"), index=False)
print("\n=== B: ICP parent sets (strict | coefficient-stability) ===")
for scope, inf in [("cross_cohort", cross_info),
                   ("within_mouse_time", mouse_info),
                   ("within_human_condition", human_info)]:
    print(f" {scope}")
    for d in DEATHS:
        print(f"   {d:6s} strict={inf[d]['strict']}  "
              f"stable={inf[d]['coefficient-stability']}  "
              f"max_stable={inf[d]['coefficient-stability_maximal']}")

# structural counterfactual on the coefficient-stability maximal cupro set
def build_counterfactual(X, Lcupro, max_set, scope):
    if not max_set:
        return None
    do_var = "cuproptosis_score" if "cuproptosis_score" in max_set else max_set[0]
    grid = np.linspace(-2.0, 2.0, 9)
    scf = structural_counterfactual(X, Lcupro, COMMON, max_set, do_var, grid)
    scf["do_variable"] = do_var
    scf["scope"] = scope
    return scf


scf = build_counterfactual(Xall, Lall[:, 0],
                           cross_info["cupro"]["coefficient-stability_maximal"],
                           "cross_cohort")
if scf is None:
    scf = build_counterfactual(Xm, Lm[:, 0],
                               mouse_info["cupro"][
                                   "coefficient-stability_maximal"],
                               "within_mouse_time")
if scf is not None:
    scf.to_csv(os.path.join(RES, "wp6_B_structural_counterfactual.csv"),
               index=False)
    print("\n=== B: structural do-counterfactual (target L_cupro) ===")
    print(scf.to_string(index=False))

# ============================================================ C
def labels(dec):
    return np.array([MODE_IDX[v] for v in dec["dominant_death"]])

yh, ym = labels(hdec), labels(mdec)
cc_h = coverage_curve(Ph, yh, hgroups, seed=C.SEED)
cc_h.insert(0, "cohort", "human")
cc_m = coverage_curve(Pm, ym, mgroups, seed=C.SEED)
cc_m.insert(0, "cohort", "mouse")
cc = pd.concat([cc_h, cc_m], ignore_index=True)
cc.to_csv(os.path.join(RES, "wp6_C_conformal_coverage.csv"), index=False)
print("\n=== C: conformal coverage ===")
print(cc.to_string(index=False))

# detailed per-class coverage at alpha=0.1
pc_rows = []
for tag, P, y, g in [("human", Ph, yh, hgroups), ("mouse", Pm, ym, mgroups)]:
    for method in ("naive", "aps"):
        r = conformal_predict(P, y, g, alpha=0.1, method=method, seed=C.SEED)
        for c, cov in r.attrs["per_class_coverage"].items():
            pc_rows.append({"cohort": tag, "method": method,
                            "death_mode": DEATHS[c], "class_coverage": cov})
pd.DataFrame(pc_rows).to_csv(os.path.join(RES, "wp6_C_per_class_coverage.csv"),
                             index=False)

# ============================================================ D
def run_D(X, Z, L, P, tag, epochs):
    names = list(Z.keys())
    Xa = np.column_stack([Z[k] for k in names])
    model = DifferentiableDeathModel(Xa.shape[1], hidden=16, seed=C.SEED)
    model.fit(Xa, L, epochs=epochs)
    ag = model.agreement(Xa, P)
    ag["cohort"] = tag
    ig = model.integrated_gradients(Xa, steps=24)
    ig_df = pd.DataFrame(ig, columns=[f"IG_{d}" for d in DEATHS])
    ig_df.insert(0, "feature", names)
    ig_df.insert(0, "cohort", tag)
    # one minimal counterfactual on the first cell toward a non-dominant mode
    cur = int(P[0].argmax())
    tgt = (cur + 1) % 3
    cf = model.minimal_counterfactual(Xa[0], tgt, max_change=1.5, iters=200)
    return ag, ig_df, {"cohort": tag, "target_mode": DEATHS[tgt],
                       "flipped": cf["dominant_after"] == tgt,
                       "l2_change": cf["l2_change"]}

ag_h, ig_h, cf_h = run_D(None, Zh, Lh, Ph, "human", 400)
ag_m, ig_m, cf_m = run_D(None, Zm, Lm, Pm, "mouse", 200)
pd.DataFrame([ag_h, ag_m]).to_csv(os.path.join(RES, "wp6_D_agreement.csv"),
                                   index=False)
pd.concat([ig_h, ig_m], ignore_index=True).to_csv(
    os.path.join(RES, "wp6_D_integrated_gradients.csv"), index=False)
pd.DataFrame([cf_h, cf_m]).to_csv(os.path.join(RES, "wp6_D_counterfactual.csv"),
                                  index=False)
print("\n=== D: differentiable surrogate ===")
print(pd.DataFrame([ag_h, ag_m]).to_string(index=False))
print(pd.DataFrame([cf_h, cf_m]).to_string(index=False))

print("\nWP6 complete. Tables written with wp6_ prefix to results/.")
