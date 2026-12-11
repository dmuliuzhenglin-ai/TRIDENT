# -*- coding: utf-8 -*-
import os, gzip
import pandas as pd

BASE = r"C:/Users/19367/Doubao/chats/2026-12-08/new-chat/a2_data/GSE162610"
EX = os.path.join(BASE, "extracted")
meta = pd.read_csv(os.path.join(BASE, "GSE162610_barcode_metadata.tsv.gz"), sep="\t")
print("metadata col[0] name:", meta.columns[0])
print("metadata first 3 index-like values:", meta.iloc[:3, 0].tolist())

f = "GSM4955359_qc_filtered_feature_bc_matrix_uninj_sample1.txt.gz"
with gzip.open(os.path.join(EX, f), "rt") as fh:
    barcodes = [b.strip().strip('"') for b in fh.readline().rstrip("\n").split("\t")]
print("\nmatrix first 3 barcodes:", barcodes[:3])

sub = meta[meta["sample_id"] == "uninj_sample1"]
print("\nmetadata rows for uninj_sample1:", len(sub))
print("their barcodes:", sub.iloc[:3, 0].tolist())
print("microglia in that sample:", (sub["celltype"] == "Microglia").sum())

# direct overlap test
mb = set(meta.loc[meta["celltype"] == "Microglia", meta.columns[0]])
print("\noverlap of matrix barcodes with microglia metadata:", len(set(barcodes) & mb))
print("overlap with ALL metadata barcodes:",
      len(set(barcodes) & set(meta.iloc[:, 0])))
