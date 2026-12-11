# -*- coding: utf-8 -*-
"""WP9 driver: learnable model, simulation benchmark, uncertainty, identifiability."""
import os, sys, numpy as np, pandas as pd
import config as C
from demos.signatures import cp10k_log1p
from demos.learnable import LearnableDecisionModel
from demos import simulation as S
from demos.uncertainty import monte_carlo_uncertainty, posterior_true_mode_score
from demos.identifiability import identifiability_report, identifiable_estimands

# ---------- real human microglia ----------
SRC = C.GSE138852_DIR
C.require(C.GSE138852_COUNTS, "GSE138852 dataset")
counts = pd.read_csv(os.path.join(SRC, "GSE138852_counts.csv.gz"), index_col=0).T
cov = pd.read_csv(SRC + r"\GSE138852_covariates.csv.gz").set_index("Unnamed: 0")
lib = counts.sum(axis=1)
labels = cov.loc[counts.index, "oupSample.cellType"]
mg = labels[labels == "mg"].index
expr = cp10k_log1p(counts.loc[mg], library_size=lib.loc[mg])
donor = pd.Series(mg).str.split("_").str[1:].str.join("_").to_numpy()
print("donor groups:", len(np.unique(donor)), np.unique(donor))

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

# ---- WP9-1 learnable model + grouped bootstrap ----
model = LearnableDecisionModel(seed=C.SEED).fit(Z, gvar)
model.fit_bootstrap(Z, gvar, donor, n_boot=200)
coef = model.coefficient_table()
coef.to_csv(os.path.join(C.RESULTS, "wp9_learned_coefficients.csv"), index=False)
print("\n=== learned coefficients (95% CI) ===")
print(coef.to_string(index=False))

# ---- WP9-2 simulation gold-standard benchmark ----
grid = S.scenario_grid(seed=C.SEED)
grid.to_csv(os.path.join(C.RESULTS, "wp9_simulation_benchmark.csv"), index=False)
print("\n=== simulation benchmark (head) ===")
print(grid.head(9).to_string(index=False))

# ---- WP9-3 end-to-end uncertainty on real data ----
unc = monte_carlo_uncertainty(model, Z, gvar, expr, gl, n_mc=400,
                              seed=C.SEED)
flip = unc.attrs["flip_rate"]
unc_df = unc.drop(columns=[]).assign(flip_rate=np.tile(flip, 3))
unc_df.to_csv(os.path.join(C.RESULTS, "wp9_uncertainty.csv"), index=False)
print("\nmean 95% CI width:",
      round((unc_df.ci_high - unc_df.ci_low).mean(), 3),
      "| mean flip rate:", round(flip.mean(), 3))
# coverage on a simulated ground-truth set
c_counts, c_lab, c_gl = S.simulate_scrna(seed=11, separation=1.0)
c_expr = S._normalize(c_counts)
c_scores = np.column_stack([c_expr[c_gl[m]].mean(axis=1) for m in c_gl])
c_Z = (c_scores - c_scores.mean(0)) / c_scores.std(0)
cm = LearnableDecisionModel(seed=1).fit(c_Z, c_scores[:, 1])
cm.fit_bootstrap(c_Z, c_scores[:, 1], c_lab, n_boot=100)
csum = monte_carlo_uncertainty(cm, c_Z, c_scores[:, 1], c_expr, c_gl,
                              n_mc=300, seed=2)
p_true = posterior_true_mode_score(csum.attrs["samples"], c_lab)
print("mean posterior probability on true mode (simulated):", round(p_true, 3))

# ---- WP9-4 identifiability ----
rep = identifiability_report(Z, gvar)
rep.to_csv(os.path.join(C.RESULTS, "wp9_identifiability.csv"), index=False)
estimands = identifiable_estimands(rep)
estimands.to_csv(os.path.join(C.RESULTS, "wp9_estimands.csv"), index=False)
print("\n=== identifiability ===")
print(rep[["assumption", "status"]].to_string(index=False))
print(estimands.to_string(index=False))
print("\nWP9 done.")
