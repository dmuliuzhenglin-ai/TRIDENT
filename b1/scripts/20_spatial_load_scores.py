# -*- coding: utf-8 -*-
"""
20_spatial_load_scores.py
WP3 spatial layer. Load the two Visium cohorts from their sparse 10x matrices and
score every in-tissue spot with the same CP10k->log1p->signature-mean recipe:

  - human TLE hippocampus GSE288888 (control A18-43 vs MTLE-HS 276A)
  - rat lithium-pilocarpine SE time series GSE301260 (Stage 5/10/20/40, 2 SE +
    2 CTRL each, 16 sections)

Signatures: LDAM, ferroptosis resistance (FR), cuproptosis, disulfidptosis, plus
a microglia enrichment (AIF1/CX3CR1/P2RY12/TMEM119). Human symbols are used
directly; rat symbols use the capitalise rule with documented exceptions. The
large .pkl caches are deliberately NOT used; everything is read from the 10x
three-piece files, so memory stays sparse and small.

Outputs
-------
data/processed/spatial_per_spot.csv        one row per in-tissue spot + scores
data/processed/spatial_signature_genes_used.csv
"""
from __future__ import annotations
import os, gzip
import numpy as np
import pandas as pd
from scipy.io import mmread

import config as C

HUMAN_DIR = os.path.join(C.DATA_RAW, "GSE288888", "extracted")
RAT_DIR = os.path.join(C.GSE301260_DIR, "extracted")
C.require(HUMAN_DIR, "GSE288888 human Visium extracted matrices")
C.require(RAT_DIR, "GSE301260 rat Visium extracted matrices")

# authoritative sample table read from the GEO series matrix (not inferred)
RAT_SAMPLES = {
    "GSM9078930": ("Stage5", "SE"), "GSM9078932": ("Stage5", "SE"),
    "GSM9078934": ("Stage5", "CTRL"), "GSM9078936": ("Stage5", "CTRL"),
    "GSM9078931": ("Stage10", "SE"), "GSM9078933": ("Stage10", "SE"),
    "GSM9078935": ("Stage10", "CTRL"), "GSM9078937": ("Stage10", "CTRL"),
    "GSM9078941": ("Stage20", "SE"), "GSM9078938": ("Stage20", "SE"),
    "GSM9078945": ("Stage20", "CTRL"), "GSM9078942": ("Stage20", "CTRL"),
    "GSM9078940": ("Stage40", "SE"), "GSM9078939": ("Stage40", "SE"),
    "GSM9078944": ("Stage40", "CTRL"), "GSM9078943": ("Stage40", "CTRL"),
}
HUMAN_SAMPLES = {
    "GSM8778056": ("control", "control"),
    "GSM8778057": ("MTLE-HS", "MTLE-HS"),
}

RAT_EXCEPT = {"G6PD": "G6pdx", "FTL": "Ftl1"}
SIG_FILES = {
    "LDAM": C.LDAM_GENESET,
    "FR": os.path.join(C.DATA_REF, "genesets", "ferroptosis_resistance_geneset.txt"),
    "cuproptosis": os.path.join(C.DATA_REF, "genesets", "cuproptosis_geneset.txt"),
    "disulfidptosis": os.path.join(C.DATA_REF, "genesets", "disulfidptosis_geneset.txt"),
}


def make_mapper(species):
    if species == "human":
        return lambda g: g.strip().upper()
    def to_rat(g):
        g = g.strip().upper()
        if g in RAT_EXCEPT:
            return RAT_EXCEPT[g]
        return g[0].upper() + g[1:].lower() if len(g) > 1 else g
    return to_rat


def signatures(species):
    mp = make_mapper(species)
    out = {}
    for name, path in SIG_FILES.items():
        out[name] = list(dict.fromkeys(mp(x) for x in open(path) if x.strip()))
    mg = ["AIF1", "CX3CR1", "P2RY12", "TMEM119"] if species == "human" \
        else ["Aif1", "Cx3cr1", "P2ry12", "Tmem119"]
    out["microglia"] = mg
    return out


def find_file(d, key, prefix=""):
    cands = [f for f in os.listdir(d) if key in f
             and (not prefix or f.startswith(prefix))]
    return os.path.join(d, cands[0])


def load_positions(d, prefix=""):
    path = find_file(d, "tissue_positions", prefix)
    raw = pd.read_csv(path, header=None)
    # drop a header row if the new-format file (second field == 'in_tissue')
    if str(raw.iloc[0, 1]).strip() == "in_tissue":
        raw = raw.iloc[1:].reset_index(drop=True)
    # legacy 6-col or new 8-col: in_tissue=col1, pxl coords are last two cols
    pos = pd.DataFrame({
        "barcode": raw.iloc[:, 0].astype(str),
        "in_tissue": raw.iloc[:, 1].astype(int),
        "x": raw.iloc[:, -2].astype(float),
        "y": raw.iloc[:, -1].astype(float),
    })
    return pos[pos["in_tissue"] == 1].reset_index(drop=True)


def process_section(d, species, group, treatment, prefix=""):
    barcodes = pd.read_csv(find_file(d, "barcodes", prefix), header=None)[0].astype(str).tolist()
    features = pd.read_csv(find_file(d, "features", prefix), sep="\t", header=None)
    symbols = features.iloc[:, 1].astype(str)

    mat = mmread(find_file(d, "matrix.mtx", prefix)).tocsr()  # genes x barcodes
    total = np.asarray(mat.sum(axis=0)).ravel()

    # aggregate duplicate gene symbols by summing rows
    sym_clean = symbols.str.upper() if species == "human" else symbols
    gene_map = {g: i for i, g in enumerate(sym_clean)}
    sigs = signatures(species)
    target = sorted(set(g for genes in sigs.values() for g in genes))

    rows, row_names = [], []
    for g in target:
        idx = [i for i, s in enumerate(sym_clean) if s == g]
        if idx:
            rows.append(np.asarray(mat[idx, :].sum(axis=0)).ravel())
            row_names.append(g)
    sub = pd.DataFrame(rows, index=row_names, columns=barcodes)
    sub = sub.reindex(target, fill_value=0)

    Xv = sub.to_numpy(dtype=float)
    cp = np.divide(Xv, total, out=np.zeros_like(Xv),
                   where=total > 0) * 1e4
    logex = pd.DataFrame(np.log1p(cp), index=target, columns=barcodes)

    scores = {name: logex.loc[[g for g in genes if g in logex.index]].mean(axis=0)
              for name, genes in sigs.items()}

    pos = load_positions(d, prefix)
    keep = [b for b in pos["barcode"] if b in barcodes]
    out = pd.DataFrame({"barcode": keep, "group": group, "treatment": treatment,
                        "species": species})
    out["x"] = pos.set_index("barcode").loc[keep, "x"].to_numpy()
    out["y"] = pos.set_index("barcode").loc[keep, "y"].to_numpy()
    for name, s in scores.items():
        out[name + "_score"] = s.loc[keep].to_numpy()
    used = {name: len([g for g in genes if g in logex.index])
            for name, genes in sigs.items()}
    defined = {name: len(set(genes)) for name, genes in sigs.items()}
    return out, used, defined


def main():
    frames, used_rows = [], []
    for gsm, (group, tr) in HUMAN_SAMPLES.items():
        o, used, defined = process_section(HUMAN_DIR, "human", group, tr, prefix=gsm)
        o.insert(0, "sample", gsm)
        frames.append(o)
        for n in used:
            used_rows.append({"species": "human", "signature": n,
                              "n_observed": used[n], "n_defined": defined[n]})
        print(f"human {gsm}: {len(o)} spots")

    for gsm, (stage, tr) in RAT_SAMPLES.items():
        d = os.path.join(RAT_DIR, gsm)
        o, used, defined = process_section(d, "rat", stage, tr)
        o.insert(0, "sample", gsm)
        frames.append(o)
        for n in used:
            used_rows.append({"species": "rat", "signature": n,
                              "n_observed": used[n], "n_defined": defined[n]})
        print(f"rat {gsm} {stage} {tr}: {len(o)} spots")

    all_spots = pd.concat(frames, ignore_index=True)
    out_path = os.path.join(C.DATA_PROC, "spatial_per_spot.csv")
    all_spots.to_csv(out_path, index=False)
    pd.DataFrame(used_rows).to_csv(
        os.path.join(C.DATA_PROC, "spatial_signature_genes_used.csv"), index=False)

    print("\nTotal in-tissue spots:", len(all_spots))
    print(all_spots.groupby(["species", "group", "treatment"]).size().to_string())
    print("\nSaved ->", out_path)


if __name__ == "__main__":
    main()
