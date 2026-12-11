# -*- coding: utf-8 -*-
"""
15_external_load_scores.py
External validation cohort: GSE162610 (mouse spinal cord injury, 10 samples,
uninjured / 1 / 3 / 7 dpi). Reproduce the LDAM / FR / cuproptosis /
disulfidptosis scores on the 19,818 microglia using the EXACT recipe used for
the human GSE138852 cohort:

    CP10k normalisation (denominator = nCount_RNA, all-gene UMI total)
      -> log1p -> mean over the observed genes of each mapped signature.

Human signatures are mapped to mouse symbols by a capitalise rule with a small
set of documented exceptions; per-signature coverage is recorded so the result
cannot be explained by gene-coverage differences.

Outputs
-------
data/processed/external_microglia_metadata.csv  per-cell metadata + 4 scores
data/processed/external_signature_genes_used.csv mapped / observed genes
"""
from __future__ import annotations
import os
import gc
import numpy as np
import pandas as pd

import config as C

BASE = C.GSE162610_DIR
EX = os.path.join(BASE, "extracted")
META_FILE = os.path.join(BASE, "GSE162610_barcode_metadata.tsv.gz")
C.require(META_FILE, "GSE162610 barcode metadata")

# Documented human -> mouse symbol exceptions (capitalise rule otherwise).
EXCEPTIONS = {
    "G6PD": "G6pdx",   # X-linked glucose-6-phosphate dehydrogenase
    "FTL": "Ftl1",     # ferritin light polypeptide
}


def h2m(g: str) -> str:
    g = g.strip().upper()
    if g in EXCEPTIONS:
        return EXCEPTIONS[g]
    return g[0].upper() + g[1:].lower() if len(g) > 1 else g


SIGNATURES = {
    "LDAM": C.LDAM_GENESET,
    "FR": os.path.join(C.DATA_REF, "genesets", "ferroptosis_resistance_geneset.txt"),
    "cuproptosis": os.path.join(C.DATA_REF, "genesets", "cuproptosis_geneset.txt"),
    "disulfidptosis": os.path.join(C.DATA_REF, "genesets", "disulfidptosis_geneset.txt"),
}


def load_signatures() -> dict:
    out = {}
    for name, path in SIGNATURES.items():
        human = list(dict.fromkeys(x.strip().upper() for x in open(path) if x.strip()))
        out[name] = list(dict.fromkeys(h2m(h) for h in human))
    return out


def main():
    meta = pd.read_csv(META_FILE, sep="\t", index_col=0)   # barcode is the index
    sig = load_signatures()
    target_genes = sorted(set(g for genes in sig.values() for g in genes))
    print(f"microglia in metadata: {(meta['celltype'] == 'Microglia').sum()}")
    print(f"union of target signature genes: {len(target_genes)}")

    mg_barcodes = set(meta.index[meta["celltype"] == "Microglia"])
    pieces, used_records = [], []
    observed_universe = set()

    for f in sorted(os.listdir(EX)):
        path = os.path.join(EX, f)
        header = pd.read_csv(path, sep="\t", nrows=0).columns
        keep = [b for b in header if b in mg_barcodes]
        if not keep:
            continue
        # chunked read: keep memory peak low; retain only target signature genes
        reader = pd.read_csv(path, sep="\t", index_col=0,
                             usecols=lambda c: c in set(keep), chunksize=2000)
        hit_chunks = []
        for chunk in reader:
            hit = chunk.index.intersection(target_genes)
            if len(hit):
                hit_chunks.append(chunk.loc[hit])
        small = pd.concat(hit_chunks).reindex(target_genes, fill_value=0)
        pieces.append(small)
        observed_universe.update(small.index)
        del reader, hit_chunks
        gc.collect()
        print(f"{f[:20]}... microglia={len(keep)}", flush=True)

    counts = pd.concat(pieces, axis=1)
    counts = counts.loc[:, ~counts.columns.duplicated()]
    barcodes = counts.columns
    sub = meta.loc[barcodes]

    # CP10k with the all-gene UMI total (nCount_RNA), then log1p
    lib = sub["nCount_RNA"].to_numpy(float)
    X = counts.to_numpy(float)
    cp10k = np.divide(X, lib, out=np.zeros_like(X), where=lib > 0) * 1e4
    logexpr = pd.DataFrame(np.log1p(cp10k), index=target_genes, columns=barcodes)

    scores = {}
    for name, genes in sig.items():
        observed = [g for g in dict.fromkeys(genes) if g in logexpr.index]
        scores[name + "_score"] = logexpr.loc[observed].mean(axis=0).to_numpy()
        used_records.append({
            "signature": name,
            "n_defined_mouse": len(set(genes)),
            "n_observed": len(observed),
            "genes_observed": ";".join(observed),
        })
        print(f"[{name}] {len(observed)}/{len(set(genes))} mouse genes observed")

    out = pd.DataFrame({
        "barcode": barcodes,
        "sample_id": sub["sample_id"].to_numpy(),
        "time": sub["time"].to_numpy(),
        "nCount_RNA": lib,
    })
    for col, vals in scores.items():
        out[col] = vals
    out["is_injured"] = (out["time"] != "Uninjured").astype(int)

    out_path = os.path.join(C.DATA_PROC, "external_microglia_metadata.csv")
    out.to_csv(out_path, index=False)
    pd.DataFrame(used_records).to_csv(
        os.path.join(C.DATA_PROC, "external_signature_genes_used.csv"), index=False)

    print("\nScore summary (mean +/- SD):")
    print(out[[c for c in out.columns if c.endswith("_score")]]
          .agg(["mean", "std"]).T.round(3))
    print("\nMean scores by time:")
    print(out.groupby("time")[[c for c in out.columns if c.endswith("_score")]]
          .mean().round(3))
    print(f"\nSaved -> {out_path}  ({len(out)} microglia)")


if __name__ == "__main__":
    main()
