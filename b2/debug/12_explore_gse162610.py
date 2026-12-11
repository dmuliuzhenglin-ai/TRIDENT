"""Detailed look at GSE162610: cell types, microglia counts, per-sample matrix format."""
import os
import pandas as pd

BASE = r"C:/Users/19367/Doubao/chats/2026-12-08/new-chat/a2_data/GSE162610"

# ---- metadata ----
meta = pd.read_csv(os.path.join(BASE, "GSE162610_barcode_metadata.tsv.gz"), sep="\t")
print("metadata shape:", meta.shape)
print("\n=== celltype counts ===")
print(meta["celltype"].value_counts().to_string())

print("\n=== celltype x time ===")
ct = pd.crosstab(meta["celltype"], meta["time"])
order = [c for c in ["uninj", "1dpi", "3dpi", "7dpi"] if c in ct.columns]
print(ct[order].to_string())

# ---- one extracted matrix ----
ex = os.path.join(BASE, "extracted")
f0 = sorted(os.listdir(ex))[0]
m = pd.read_csv(os.path.join(ex, f0), sep="\t", nrows=3)
print("\n=== sample matrix file:", f0, "===")
full = pd.read_csv(os.path.join(ex, f0), sep="\t")
print("shape (genes x cells):", full.shape)
print("first column name:", full.columns[0], "| first 3 gene ids:", full.iloc[:3, 0].tolist())
print("first 3 cell barcodes:", list(full.columns[1:4]))

# gene coverage across whole cohort: read all matrices, union of genes
need = ["Fdx1", "Dlat", "Dlst", "Gpx4", "Slc7a11", "Gclc", "Gss", "Aif1", "Csf1r",
        "Cx3cr1", "P2ry12", "Tmem119", "Lipt1", "Lias", "Dbh", "Atp7a", "Atp7b"]
all_genes = set()
for f in os.listdir(ex):
    mm = pd.read_csv(os.path.join(ex, f), sep="\t", usecols=[0])
    all_genes.update(mm.iloc[:, 0].astype(str))
print("\nunion of genes across 10 matrices:", len(all_genes))
print("needed genes present:", [g for g in need if g in all_genes])
print("missing:", [g for g in need if g not in all_genes])
