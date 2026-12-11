# -*- coding: utf-8 -*-
"""Test selective column reading on one GSE162610 matrix to keep memory low."""
import os, gzip
import pandas as pd

BASE = r"C:/Users/19367/Doubao/chats/2026-12-08/new-chat/a2_data/GSE162610"
EX = os.path.join(BASE, "extracted")
meta = pd.read_csv(os.path.join(BASE, "GSE162610_barcode_metadata.tsv.gz"), sep="\t")

f = "GSM4955359_qc_filtered_feature_bc_matrix_uninj_sample1.txt.gz"
with gzip.open(os.path.join(EX, f), "rt") as fh:
    header = fh.readline().rstrip("\n").split("\t")
barcodes = [b.strip('"') for b in header]
mg = set(meta.loc[meta["celltype"] == "Microglia", meta.columns[0]])
keep = [b for b in barcodes if b in mg]
print("barcodes in file:", len(barcodes), "| microglia kept:", len(keep))

# usecols callable: keep wanted barcodes; index column handled by index_col=0
keep_set = set(keep)
m = pd.read_csv(os.path.join(EX, f), sep="\t", index_col=0,
                usecols=lambda c: c in keep_set)
print("selective read shape (genes x microglia):", m.shape)
print("first genes:", m.index[:3].tolist())
print("first cols:", m.columns[:3].tolist())
