# -*- coding: utf-8 -*-
"""
WP5-4  Generalisability across cell types and diseases
------------------------------------------------------
Test whether the FR-cuproptosis coupling (and the death signatures) is a
microglia-specific phenomenon or a general cellular rule. Scores are computed
with the identical CP10k + log1p + signature-mean recipe, and the FR-cupro
Spearman correlation is estimated WITHIN each cell type (so cell-type
composition cannot create the association), across:

  - mouse GSE162610: all 66,178 cells, 15 types (spinal cord injury)
  - human GSE138852: all 13,214 cells, 8 types (Alzheimer brain)

Outputs:
  data/processed/generalizability_per_cell.csv
  results/generalizability_by_celltype.csv
"""
import os, gc, numpy as np, pandas as pd
from scipy.stats import spearmanr
import config as C

np.random.seed(C.SEED)
PROC, RES = C.DATA_PROC, C.RESULTS


def load_human_geneset(name):
    return [x.strip().upper() for x in open(name) if x.strip()]


def h2m(g, exc={"G6PD": "G6pdx", "FTL": "Ftl1"}):
    g = g.strip().upper()
    if g in exc:
        return exc[g]
    return g[0].upper() + g[1:].lower() if len(g) > 1 else g


# ---------------------------------------------------------------- human
def human_all():
    base = C.GSE138852_DIR
    C.require(C.GSE138852_COUNTS, "GSE138852 counts")
    counts = pd.read_csv(C.GSE138852_COUNTS, index_col=0)
    cov = pd.read_csv(C.GSE138852_COV).set_index("Unnamed: 0")
    lib = counts.sum(axis=0)
    log = np.log1p(counts.div(lib, axis=1) * 1e4)
    sets = {
        "LDAM": load_human_geneset(C.LDAM_GENESET),
        "FR": load_human_geneset(os.path.join(C.DATA_REF, "genesets", "ferroptosis_resistance_geneset.txt")),
        "cupro": load_human_geneset(os.path.join(C.DATA_REF, "genesets", "cuproptosis_geneset.txt")),
        "disulf": load_human_geneset(os.path.join(C.DATA_REF, "genesets", "disulfidptosis_geneset.txt")),
    }
    out = pd.DataFrame(index=counts.columns)
    for k, genes in sets.items():
        g = [x for x in dict.fromkeys(genes) if x in log.index]
        out[k] = log.loc[g].mean(axis=0)
    out["celltype"] = cov["oupSample.cellType"]
    out["condition"] = cov["oupSample.batchCond"]
    return out.reset_index().rename(columns={"index": "barcode"})


# ---------------------------------------------------------------- mouse
def mouse_all():
    base = C.GSE162610_DIR
    meta_file = os.path.join(base, "GSE162610_barcode_metadata.tsv.gz")
    C.require(meta_file, "GSE162610 barcode metadata")
    meta = pd.read_csv(meta_file, sep="\t", index_col=0)
    h_sets = {
        "LDAM": load_human_geneset(C.LDAM_GENESET),
        "FR": load_human_geneset(os.path.join(C.DATA_REF, "genesets", "ferroptosis_resistance_geneset.txt")),
        "cupro": load_human_geneset(os.path.join(C.DATA_REF, "genesets", "cuproptosis_geneset.txt")),
        "disulf": load_human_geneset(os.path.join(C.DATA_REF, "genesets", "disulfidptosis_geneset.txt")),
    }
    m_sets = {k: [h2m(g) for g in genes] for k, genes in h_sets.items()}
    target = sorted(set(g for genes in m_sets.values() for g in genes))
    pieces = []
    for f in sorted(os.listdir(os.path.join(base, "extracted"))):
        sel = []
        for ch in pd.read_csv(os.path.join(base, "extracted", f),
                              index_col=0, chunksize=500, sep="\t"):
            hit = ch.index.intersection(target)
            if len(hit):
                sel.append(ch.loc[hit])
        pieces.append(pd.concat(sel))
        gc.collect()
    counts = pd.concat(pieces, axis=1).fillna(0)
    counts = counts.loc[:, ~counts.columns.duplicated()]
    counts = counts.loc[:, counts.columns.intersection(meta.index)]  # drop QC-excluded cells
    sub = meta.loc[counts.columns]
    lib = sub["nCount_RNA"].to_numpy(float)
    log = pd.DataFrame(np.log1p(np.divide(counts.to_numpy(float), lib,
                                         out=np.zeros_like(counts, dtype=float),
                                         where=lib > 0) * 1e4),
                       index=counts.index, columns=counts.columns)
    out = pd.DataFrame(index=counts.columns)
    for k, genes in m_sets.items():
        g = [x for x in dict.fromkeys(genes) if x in log.index]
        out[k] = log.loc[g].mean(axis=0)
    out["celltype"] = sub["celltype"]
    out["condition"] = sub["time"]
    return out.reset_index().rename(columns={"index": "barcode"})


h = human_all()
h["cohort"] = "human_GSE138852"
m = mouse_all()
m["cohort"] = "mouse_GSE162610"
per = pd.concat([h, m], ignore_index=True)
per.to_csv(os.path.join(PROC, "generalizability_per_cell.csv"), index=False)

# within-cell-type FR-cupro correlation
rows = []
for (cohort, ct), g in per.groupby(["cohort", "celltype"]):
    if len(g) < 30:
        continue
    rho, p = spearmanr(g["FR"], g["cupro"])
    rows.append({"cohort": cohort, "celltype": ct, "n": len(g),
                 "rho_FR_cupro": rho, "p": p,
                 "mean_FR": g.FR.mean(), "mean_cupro": g.cupro.mean(),
                 "mean_LDAM": g.LDAM.mean()})
by = pd.DataFrame(rows).sort_values(["cohort", "n"], ascending=[True, False])
# Benjamini-Hochberg FDR
pvals = by["p"].to_numpy()
n = len(pvals)
order = np.argsort(pvals)
fdr_sorted = pvals[order] * n / (np.arange(n) + 1)
fdr_sorted = np.minimum.accumulate(fdr_sorted[::-1])[::-1]   # monotonic envelope
fdr = np.empty(n)
fdr[order] = np.clip(fdr_sorted, 0, 1)
by["FDR"] = fdr
by.to_csv(os.path.join(RES, "generalizability_by_celltype.csv"), index=False)

# summary
sig_pos = by[(by.FDR < 0.05) & (by.rho_FR_cupro > 0)]
print("=== within-cell-type FR-cupro Spearman ===")
print(by[["cohort", "celltype", "n", "rho_FR_cupro", "p", "FDR"]].to_string(index=False))
print(f"\ncell types tested: {len(by)} | FDR-significant positive: {len(sig_pos)}")
print(f"fraction with positive rho: {(by.rho_FR_cupro > 0).mean():.2f}")
