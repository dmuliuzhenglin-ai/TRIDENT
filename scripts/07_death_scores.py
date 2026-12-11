# -*- coding: utf-8 -*-
"""
07_death_scores.py
Cell-level cuproptosis, disulfidptosis and ferroptosis-resistance (FR) scores
for the 449 human-brain microglia, using the SAME recipe as the LDAM score so
all four axes are directly comparable.

Recipe: CP10k normalisation -> log1p -> mean over the genes of each signature
that are actually observed in the full counts (full counts, not the 366-gene
scFEA subset, because most death regulators are outside the scFEA network).

Outputs
-------
data/processed/microglia_death_metadata.csv   metadata + three death scores
data/processed/death_signature_genes_used.csv per-signature observed genes
"""
from __future__ import annotations
import os
import re
import numpy as np
import pandas as pd

import config as C

GENESET_DIR = os.path.join(C.DATA_REF, "genesets")
SIGNATURES = {
    "cuproptosis": "cuproptosis_geneset.txt",
    "disulfidptosis": "disulfidptosis_geneset.txt",
    "FR": "ferroptosis_resistance_geneset.txt",
}


def clean_symbol(g: str) -> str:
    return re.sub(r"\.\d+$", "", g.strip().upper())


def load_microglia_logexpr() -> pd.DataFrame:
    meta = pd.read_csv(os.path.join(C.DATA_PROC, "microglia_metadata.csv"))
    barcodes = meta["barcode"].tolist()

    cov = pd.read_csv(C.GSE138852_COV)
    bcol = cov.columns[0]
    mg = cov.loc[cov["oupSample.cellType"] == "mg", bcol]

    counts = pd.read_csv(C.GSE138852_COUNTS)
    gcol = counts.columns[0]
    available = [b for b in barcodes if b in counts.columns]
    counts = counts[[gcol] + available]
    counts[gcol] = counts[gcol].map(clean_symbol)
    counts = counts.groupby(gcol, as_index=False).sum()

    mat = counts.set_index(gcol)[barcodes]
    X = mat.to_numpy(float)
    lib = X.sum(axis=0)
    cp10k = np.divide(X, lib, out=np.zeros_like(X), where=lib > 0) * 1e4
    return pd.DataFrame(np.log1p(cp10k), index=mat.index, columns=barcodes), meta


def main():
    logexpr, meta = load_microglia_logexpr()
    universe = set(logexpr.index)

    used_records, scores = [], {}
    for sig, fname in SIGNATURES.items():
        genes = [clean_symbol(g) for g in
                 open(os.path.join(GENESET_DIR, fname)) if g.strip()]
        observed = [g for g in dict.fromkeys(genes) if g in universe]
        scores[sig + "_score"] = logexpr.loc[observed].mean(axis=0).to_numpy()
        used_records.append({"signature": sig,
                             "n_defined": len(set(genes)),
                             "n_observed": len(observed),
                             "genes_observed": ";".join(observed)})
        print(f"[{sig}] {len(observed)}/{len(set(genes))} genes observed")

    out = meta.copy()
    for col, vals in scores.items():
        out[col] = vals

    out_path = os.path.join(C.DATA_PROC, "microglia_death_metadata.csv")
    out.to_csv(out_path, index=False)
    pd.DataFrame(used_records).to_csv(
        os.path.join(C.DATA_PROC, "death_signature_genes_used.csv"), index=False)

    print("\nScore summary (mean +/- SD):")
    print(out[[c for c in out.columns if c.endswith("_score")]]
          .agg(["mean", "std"]).T.round(3))
    print("\nMean score by condition:")
    print(out.groupby("condition")
          [[c for c in out.columns if c.endswith("_score")]].mean().round(3))
    print(f"\nSaved -> {out_path}")


if __name__ == "__main__":
    main()
