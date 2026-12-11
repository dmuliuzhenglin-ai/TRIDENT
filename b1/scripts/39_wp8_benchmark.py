# -*- coding: utf-8 -*-
"""WP8 driver: random gene-set negative controls and method benchmarking."""
import os, sys, numpy as np, pandas as pd
import config as C
from demos.signatures import cp10k_log1p
from demos.benchmark import (random_geneset_null, two_random_sets_null,
                             method_comparison, _score)

SRC = C.GSE138852_DIR
C.require(C.GSE138852_COUNTS, "GSE138852 dataset")
counts = pd.read_csv(os.path.join(SRC, "GSE138852_counts.csv.gz"),
                     index_col=0).T
cov = pd.read_csv(os.path.join(SRC, "GSE138852_covariates.csv.gz")
                  ).set_index("Unnamed: 0")
lib = counts.sum(axis=1)
labels = cov.loc[counts.index, "oupSample.cellType"]
mg = labels[labels == "mg"].index
expr = cp10k_log1p(counts.loc[mg], library_size=lib.loc[mg])

GSET = os.path.join(C.DATA, "reference", "genesets")
def load(fn):
    with open(os.path.join(GSET, fn), encoding="utf-8") as f:
        return [x.strip() for x in f if x.strip()]
signatures = {"cupro": load("cuproptosis_geneset.txt"),
              "disulf": load("disulfidptosis_geneset.txt"),
              "fr": load("ferroptosis_resistance_geneset.txt")}

fr_score = _score(expr, signatures["fr"])
cupro_score = _score(expr, signatures["cupro"])
real_rho = fr_score.corr(cupro_score, method="spearman")
print("real FR-cupro Spearman:", round(real_rho, 4))

# ---- negative control 1: random cupro-sized sets vs FR ----
n1 = random_geneset_null(expr, fr_score, set_size=len(signatures["cupro"]),
                         n_sets=500, seed=C.SEED)
p1 = float((n1 >= real_rho).mean())
# ---- negative control 2: two independent random sets ----
n2 = two_random_sets_null(expr, len(signatures["cupro"]),
                          len(signatures["fr"]), n_sets=500, seed=C.SEED)
p2 = float((n2 >= real_rho).mean())
nc = pd.DataFrame({
    "control": ["random cupro-sized set vs FR", "two random sets"],
    "null_mean": [n1.mean(), n2.mean()], "null_sd": [n1.std(), n2.std()],
    "null_max": [n1.max(), n2.max()], "empirical_p": [p1, p2],
    "real_rho": real_rho})
nc.to_csv(os.path.join(C.RESULTS, "wp8_negative_control.csv"), index=False)
print("\n=== Negative controls ===")
print(nc.to_string(index=False))

# ---- method benchmark ----
cmp = method_comparison(expr, signatures, cupro_score)
cmp.to_csv(os.path.join(C.RESULTS, "wp8_method_benchmark.csv"), index=False)
print("\n=== Method benchmark ===")
print(cmp.to_string(index=False))

# save null distributions for the figure
pd.DataFrame({"random_set_vs_FR": pd.Series(n1),
              "two_random_sets": pd.Series(n2)}).to_csv(
    os.path.join(C.RESULTS, "wp8_null_distributions.csv"), index=False)
print("\nWP8 benchmark tables written.")
