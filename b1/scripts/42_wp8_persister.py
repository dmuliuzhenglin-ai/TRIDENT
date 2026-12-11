# -*- coding: utf-8 -*-
"""
WP8 ready-to-run analysis for GSE343941 (ferroptosis survivors -> cuproptosis).
Download GSE343941_RAW.tar and extract into data/raw/GSE343941 before running.
Tests whether copper-ionophore exposure (disulfiram/elesclomol) raises the
cuproptosis liability of cells that survived ferroptosis - the core trade-off.
"""
import os, sys, gzip, numpy as np, pandas as pd
from scipy.io import mmread
from scipy import stats
import config as C

RAW = os.path.join(C.DATA_RAW, "GSE343941")
COND = {
    "persister": ("GSM9965253_pers_barcodes.tsv.gz",
                  "GSM9965253_pers_features.tsv.gz",
                  "GSM9965253_pers_matrix.mtx.gz"),
    "plus_disulfiram": ("GSM9965254_pers_dsf_barcodes.tsv.gz",
                        "GSM9965254_pers_dsf_features.tsv.gz",
                        "GSM9965254_pers_dsf_matrix.mtx.gz"),
    "plus_elesclomol": ("GSM9965255_pers_elesc_barcodes.tsv.gz",
                        "GSM9965255_pers_elesc_features.tsv.gz",
                        "GSM9965255_pers_elesc_matrix.mtx.gz"),
}
GSET = os.path.join(C.DATA, "reference", "genesets")
def load(fn):
    with open(os.path.join(GSET, fn), encoding="utf-8") as f:
        return [x.strip() for x in f if x.strip()]
cupro = load("cuproptosis_geneset.txt")
fr = load("ferroptosis_resistance_geneset.txt")

if not all(os.path.exists(os.path.join(RAW, v[0])) for v in COND.values()):
    print("GSE343941 not extracted; skipping (ready-to-run path documented).")
    sys.exit(0)

def read_genes(path):
    with gzip.open(path, "rt") as f:
        return [line.split("\t")[1] if "\t" in line else line.strip()
                for line in f]

records = []
for name, (bc, feat, mtx) in COND.items():
    genes = read_genes(os.path.join(RAW, feat))
    M = mmread(os.path.join(RAW, mtx)).tocsr()
    gi = {g: i for i, g in enumerate(genes)}
    def score(gs):
        idx = [gi[g] for g in gs if g in gi]
        lib = np.asarray(M.sum(axis=1)).ravel()
        sub = M[:, idx]
        # cp10k log1p mean over signature genes
        norm = sub.multiply(1e4 / np.clip(lib, 1, None)[:, None])
        vals = np.log1p(norm.toarray()).mean(axis=1)
        return vals
    cs = score(cupro)
    records.append(pd.DataFrame({"condition": name, "cupro_score": cs}))

allsc = pd.concat(records, ignore_index=True)
base = allsc.loc[allsc.condition == "persister", "cupro_score"]
rows = []
for cond in ["plus_disulfiram", "plus_elesclomol"]:
    tr = allsc.loc[allsc.condition == cond, "cupro_score"]
    t, p = stats.ttest_ind(tr, base, equal_var=False)
    rows.append({"contrast": cond + " vs persister",
                 "delta": tr.mean() - base.mean(), "t": t, "p": p})
out = pd.DataFrame(rows)
out.to_csv(os.path.join(C.RESULTS, "wp8_persister_tradeoff.csv"), index=False)
print(out.to_string(index=False))
