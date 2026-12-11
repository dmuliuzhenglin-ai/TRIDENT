"""Check raw structure of GSE162610 matrix and the time field values."""
import os, gzip
import pandas as pd

BASE = r"C:/Users/19367/Doubao/chats/2026-12-08/new-chat/a2_data/GSE162610"

# ---- time field ----
meta = pd.read_csv(os.path.join(BASE, "GSE162610_barcode_metadata.tsv.gz"), sep="\t")
print("=== time values ===")
print(meta["time"].value_counts(dropna=False).to_string())
print("\n=== sample_id values ===")
print(meta["sample_id"].value_counts().to_string())
print("\nMicroglia by sample_id:")
print(meta.loc[meta["celltype"] == "Microglia", "sample_id"].value_counts().to_string())

# ---- raw matrix structure ----
ex = os.path.join(BASE, "extracted")
f0 = sorted(os.listdir(ex))[0]
with gzip.open(os.path.join(ex, f0), "rt") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    r1 = fh.readline().rstrip("\n").split("\t")
print("\n=== raw matrix:", f0, "===")
print("header fields:", len(hdr), "| first 3:", hdr[:3])
print("row1 fields:", len(r1), "| first 3:", r1[:3])

# correct read: index_col=0 aligns row names when header has one fewer field
m = pd.read_csv(os.path.join(ex, f0), sep="\t", index_col=0)
print("\nindex_col=0 read shape (genes x cells):", m.shape)
print("first 3 genes (index):", m.index[:3].tolist())
print("first 3 cell columns:", m.columns[:3].tolist())
need = ["Fdx1", "Dlat", "Dlst", "Gpx4", "Slc7a11", "Gclc", "Gss", "Aif1", "Csf1r",
        "Cx3cr1", "P2ry12", "Tmem119", "Lipt1", "Lias", "Atp7a", "Atp7b"]
print("needed present:", [g for g in need if g in m.index])
