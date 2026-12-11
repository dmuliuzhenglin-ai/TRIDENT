# -*- coding: utf-8 -*-
"""WP10 driver: three original estimators (random-set PI, structural theta,
stoichiometrically-constrained OT) on the real human microglia cohort."""
import os, sys, numpy as np, pandas as pd
import config as C
from demos.signatures import cp10k_log1p
from demos.learnable import LearnableDecisionModel
from demos.allocation import biochemical_gates, masked_softmax
from demos.randomset import (random_set_allocation, collapse_check,
                             gate_inclusion_disulf, smooth_gate_inclusion)
from demos.structural import structural_table
from demos.cotransport import (stoichiometric_cost, constrained_ot,
                               sinkhorn_ot, ot_diagnostics, split_fr_groups)

# ---------- real human microglia (same loading as WP9) ----------
SRC = C.GSE138852_DIR
C.require(C.GSE138852_COUNTS, "GSE138852 dataset")
counts = pd.read_csv(os.path.join(SRC, "GSE138852_counts.csv.gz"), index_col=0).T
cov = pd.read_csv(SRC + r"\GSE138852_covariates.csv.gz").set_index("Unnamed: 0")
lib = counts.sum(axis=1)
labels = cov.loc[counts.index, "oupSample.cellType"]
mg = labels[labels == "mg"].index
expr = cp10k_log1p(counts.loc[mg], library_size=lib.loc[mg])

GSET = os.path.join(C.DATA, "reference", "genesets")
def load(fn):
    with open(os.path.join(GSET, fn), encoding="utf-8") as f:
        return [x.strip() for x in f if x.strip()]
gl = {"cupro": [g for g in load("cuproptosis_geneset.txt") if g in expr],
      "disulf": [g for g in load("disulfidptosis_geneset.txt") if g in expr],
      "ferro": [g for g in load("ferroptosis_resistance_geneset.txt") if g in expr]}
scores = np.column_stack([expr[gl[m]].mean(axis=1) for m in gl])
Z = (scores - scores.mean(0)) / scores.std(0)
gvar = scores[:, 1]
model = LearnableDecisionModel(seed=C.SEED).fit(Z, gvar)

# standardized mechanistic axes dict (score-only cohort)
Zdict = {"cupro_g": Z[:, 0], "disulf_g": Z[:, 1], "FR": Z[:, 2]}
hard_G = biochemical_gates(Zdict)

# ===== 1. random-set partial-identification allocation =====
# sharp logistic gates centered at the hard-gate thresholds; disulf uses the
# learned mechanistic gate (estimated tau/scale).
smooth = smooth_gate_inclusion(Zdict)
inclusion = smooth.copy()
inclusion[:, 1] = gate_inclusion_disulf(gvar, model.tau, model.scale)
plugin = masked_softmax(Z, hard_G)
rs = random_set_allocation(Z, inclusion, n_draw=500, seed=C.SEED,
                           plug_in=plugin)
rs.to_csv(os.path.join(C.RESULTS, "wp10_randomset.csv"), index=False)
diag = rs.attrs["diagnostics"]
col = collapse_check(Z, hard_G)
diag_df = pd.DataFrame(
    [{"check": k, "value": v} for k, v in {**diag, **{
        "P2_collapse_max_width": col["max_interval_width"],
        "P2_collapse_matches_point": col["matches_masked_softmax"]}}.items()])
diag_df.to_csv(os.path.join(C.RESULTS,
                            "wp10_randomset_diagnostics.csv"), index=False)
print("=== RS-PIA formal properties ===")
print(diag_df.to_string(index=False))
print("mean pignistic:",
      np.round([rs[f"pign_{m}"].mean() for m in
                ("cupro", "disulf", "ferro")], 3))

# ===== 2. structural trade-off parameter =====
stbl = structural_table(Z[:, 2], Z[:, 0], g=gvar, tau=model.tau)
stbl.to_csv(os.path.join(C.RESULTS, "wp10_structural.csv"), index=False)
print("\n=== structural trade-off theta ===")
print(stbl.to_string(index=False))

# ===== 3. stoichiometrically-constrained OT =====
flux = pd.read_csv(
    os.path.join(C.DATA_PROC, "scfea_output", "microglia_flux.csv"),
    index_col=0).reindex(expr.index).fillna(0.0)
src_m, tgt_m = split_fr_groups(Z[:, 2])
cost = stoichiometric_cost(flux[src_m].to_numpy(), flux[tgt_m].to_numpy())
allowed = hard_G[tgt_m, 0]
T_con, c_con = constrained_ot(cost, allowed_target=allowed)
T_un, c_un = constrained_ot(cost)
T_sk, c_sk = sinkhorn_ot(cost, reg=0.05)
pd.DataFrame(T_con).to_csv(os.path.join(C.RESULTS,
                                        "wp10_ot_coupling.csv"), index=False)
d_con = ot_diagnostics(T_con, cost, allowed_target=allowed)
d_un = ot_diagnostics(T_un, cost)
ot_df = pd.DataFrame([
    {"plan": "unconstrained LP", **d_un},
    {"plan": "gate-constrained LP", **d_con},
    {"plan": "sinkhorn (entropic)", "total_cost": c_sk,
     "mass_conservation_ok": np.allclose(T_sk.sum(1), 1 / T_sk.shape[0],
                                         atol=1e-4)}])
ot_df.to_csv(os.path.join(C.RESULTS, "wp10_ot_diagnostics.csv"), index=False)
print("\n=== constrained OT diagnostics ===")
print(ot_df[["plan", "total_cost", "mass_conservation_ok",
             "gate_respected"]].to_string(index=False))
print("\nWP10 done.")
