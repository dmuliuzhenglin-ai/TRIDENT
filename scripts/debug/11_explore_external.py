"""Explore candidate external validation datasets (GSE159638, GSE162610, GSE210986)."""
import os, gzip
import pandas as pd

BASE = r"C:/Users/19367/Doubao/chats/2026-12-08/new-chat/a2_data"

# ---- GSE159638: what are the 63 genes in the slim matrix ----
d159 = os.path.join(BASE, "GSE159638")
with gzip.open(os.path.join(d159, "GSE159638_raw_gene_counts_matrix.txt.gz"), "rt") as f:
    lines = f.readlines()
genes = [l.split(" ")[0].strip('"') for l in lines[1:]]
need = ["FDX1", "DLAT", "DLST", "GPX4", "SLC7A11", "GCLC", "GSS", "AIF1", "CSF1R"]
print("=== GSE159638 slim matrix: 63 genes ===")
print(genes)
print("needed present:", [g for g in need if g in genes], "\n")

# ---- GSE162610: extracted files ----
d162 = os.path.join(BASE, "GSE162610")
print("=== GSE162610 extracted files ===")
ex = os.path.join(d162, "extracted")
for name in os.listdir(ex):
    p = os.path.join(ex, name)
    print(f"{name}  ({os.path.getsize(p)} bytes)")

# ---- GSE162610: barcode metadata ----
meta = pd.read_csv(os.path.join(d162, "GSE162610_barcode_metadata.tsv.gz"), sep="\t", nrows=5)
print("\n=== GSE162610 barcode metadata columns ===")
print(list(meta.columns))
print(meta.to_string())
