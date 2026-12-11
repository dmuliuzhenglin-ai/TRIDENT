# -*- coding: utf-8 -*-
"""WP8 driver: validate TRIDENT predictions on FDX1 knockdown (GSE343704)."""
import os, sys, numpy as np, pandas as pd
import config as C
from demos.perturbation import (log2_normalize, sample_scores,
                                perturbation_test, validate_predictions)

GSE343704_FPKM = os.path.join(C.DATA_RAW, "GSE343704",
                              "GSE343704_RNAseq_FPKM_matrix.txt.gz")
C.require(GSE343704_FPKM, "GSE343704 FPKM matrix")
fpkm = pd.read_csv(GSE343704_FPKM, sep="\t").set_index("id")
expr = log2_normalize(fpkm)
samples = list(fpkm.columns)
groups = np.array(["SH3" if s.startswith("SH3") else "NC" for s in samples])

GSET = os.path.join(C.DATA, "reference", "genesets")
def load(fn):
    with open(os.path.join(GSET, fn), encoding="utf-8") as f:
        return [x.strip() for x in f if x.strip()]
genesets = {"cupro": load("cuproptosis_geneset.txt"),
            "disulf": load("disulfidptosis_geneset.txt"),
            "fr": load("ferroptosis_resistance_geneset.txt")}

scores = sample_scores(expr, genesets)
print("=== per-sample scores ===")
print(scores.assign(group=groups).to_string())

test = perturbation_test(scores, groups, control="NC", treatment="SH3")
# a priori directional predictions (only where the model makes a clear claim)
expected = {"cupro": -1}   # FDX1 knockdown must lower cuproptosis liability
val = validate_predictions(test, expected)
val.to_csv(os.path.join(C.RESULTS, "wp8_fdx1_perturbation.csv"), index=False)
print("\n=== FDX1 KD perturbation test ===")
print(val.to_string(index=False))

# manipulation check + key cupro machinery genes
key = ["FDX1", "LIAS", "LIPT1", "DLAT", "DLST", "DBT", "ATP7A", "ATP7B",
       "NFE2L2", "MTF1"]
rows = []
for g in key:
    if g in expr.index:
        a = expr.loc[g, groups == "SH3"].to_numpy(float)
        b = expr.loc[g, groups == "NC"].to_numpy(float)
        t, p = __import__("scipy").stats.ttest_ind(a, b, equal_var=False)
        rows.append({"gene": g, "NC_mean": b.mean(), "SH3_mean": a.mean(),
                     "delta": a.mean() - b.mean(), "p": p})
kg = pd.DataFrame(rows)
kg.to_csv(os.path.join(C.RESULTS, "wp8_fdx1_key_genes.csv"), index=False)
print("\n=== key cupro genes ===")
print(kg.to_string(index=False))

n_conf = int(val["sig_and_confirmed"].sum())
n_pred = len(expected)
print(f"\nConfirmed directional predictions: {n_conf}/{n_pred}")
