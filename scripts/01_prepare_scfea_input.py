# -*- coding: utf-8 -*-
"""
01_prepare_scfea_input.py
Build the scFEA input from human AD brain scRNA (GSE138852), microglia only.

Steps
1. Load scFEA human network genes (module_gene_m168.csv).
2. Load GSE138852 counts and covariates; keep microglia (cellType == 'mg').
3. Clean gene symbols (strip version suffix, uppercase) and intersect with scFEA genes.
4. Compute an LDAM score (mean CP10k-normalized expression of LDAM genes) and
   split cells into high/low LDAM strata by the median.
5. Write the scFEA input matrix (gene x cell) and per-cell metadata.

Outputs
data/processed/scfea_input_microglia.csv      scFEA-ready (gene x cell)
data/processed/microglia_metadata.csv         barcode, condition, ldam_score, stratum
"""
from __future__ import annotations
import os
import re
import numpy as np
import pandas as pd

import config as C


def load_scfea_genes() -> set:
    path = os.path.join(C.SCFEA_DATA, C.SCFEA_HUMAN["module_gene"])
    rows = pd.read_csv(path, header=None)
    genes = set()
    for r in rows.itertuples(index=False):
        for g in r[1:]:
            if isinstance(g, str) and g.strip() and g.strip() != "nan":
                genes.add(g.strip().upper())
    return genes


def clean_symbol(g: str) -> str:
    g = g.strip().upper()
    g = re.sub(r"\.\d+$", "", g)      # strip Ensembl/NCBI version suffix
    return g


def main():
    scfea_genes = load_scfea_genes()
    print(f"scFEA human network genes: {len(scfea_genes)}")

    cov = pd.read_csv(C.GSE138852_COV)
    barcode_col = cov.columns[0]
    mg_barcodes = cov.loc[cov["oupSample.cellType"] == "mg", barcode_col].tolist()
    print(f"microglia cells in covariates: {len(mg_barcodes)}")

    counts = pd.read_csv(C.GSE138852_COUNTS)
    gene_col = counts.columns[0]
    available = [b for b in mg_barcodes if b in counts.columns]
    counts = counts[[gene_col] + available].copy()
    print(f"microglia with count data: {len(available)}")

    # clean gene symbols, aggregate duplicates
    counts[gene_col] = counts[gene_col].map(clean_symbol)
    counts = counts.groupby(gene_col, as_index=False).sum()

    mat = counts.set_index(gene_col)
    # restrict to genes the scFEA network can use
    keep_genes = [g for g in mat.index if g in scfea_genes]
    mat = mat.loc[keep_genes]
    print(f"genes mapped into scFEA network: {len(keep_genes)}")

    # CP10k normalization for LDAM scoring
    X = mat.to_numpy(dtype=float)
    lib = X.sum(axis=0)
    cp10k = np.divide(X, lib, out=np.zeros_like(X), where=lib > 0) * 1e4

    ldam_genes = [g.strip().upper() for g in pd.read_csv(C.LDAM_GENESET, header=None)[0]]
    ldam_in = [g for g in ldam_genes if g in mat.index]
    ldam_idx = [mat.index.get_loc(g) for g in ldam_in]
    ldam_score = np.log1p(cp10k[ldam_idx, :]).mean(axis=0)
    print(f"LDAM genes observed in microglia: {len(ldam_in)}")

    cond_map = cov.set_index(barcode_col)["oupSample.batchCond"]
    meta = pd.DataFrame({
        "barcode": available,
        "condition": [cond_map.get(b, "unknown") for b in available],
        "ldam_score": ldam_score,
    })
    median = np.median(ldam_score)
    meta["stratum"] = np.where(ldam_score >= median, "high_LDAM", "low_LDAM")

    # scFEA input: gene x cell; first column is the gene index (blank header)
    scfea_in = mat.copy()
    scfea_in.index.name = ""
    out_input = os.path.join(C.DATA_PROC, "scfea_input_microglia.csv")
    scfea_in.to_csv(out_input)
    out_meta = os.path.join(C.DATA_PROC, "microglia_metadata.csv")
    meta.to_csv(out_meta, index=False)

    print("\nStratum counts:")
    print(meta.groupby(["condition", "stratum"]).size())
    print(f"\nSaved scFEA input -> {out_input} ({scfea_in.shape[0]} genes x {scfea_in.shape[1]} cells)")
    print(f"Saved metadata -> {out_meta}")


if __name__ == "__main__":
    main()
