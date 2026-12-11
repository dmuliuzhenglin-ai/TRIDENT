# -*- coding: utf-8 -*-
"""Map GSE301260 sample naming (group/stage) and inspect 10x file formats."""
import os, gzip
import pandas as pd

G = r"C:/Users/19367/Doubao/chats/2026-12-08/new-chat/a1_data/GSE301260"
EX = os.path.join(G, "extracted")

print("=== all GSM sample prefixes (barcodes file) ===")
for gsm in sorted(os.listdir(EX)):
    files = os.listdir(os.path.join(EX, gsm))
    bc = [f for f in files if f.endswith("barcodes.tsv.gz")][0]
    prefix = bc.replace("_barcodes.tsv.gz", "")
    print(f"{gsm}  {prefix}")

# tissue positions (legacy SpaceRanger list format) + features of first sample
gsm0 = sorted(os.listdir(EX))[0]
d0 = os.path.join(EX, gsm0)
tp = [f for f in os.listdir(d0) if "tissue_positions" in f][0]
with gzip.open(os.path.join(d0, tp), "rt") as fh:
    print("\n=== tissue_positions head (", tp, ") ===")
    for i, line in enumerate(fh):
        print(line.rstrip())
        if i >= 2:
            break

ft = [f for f in os.listdir(d0) if f.endswith("features.tsv.gz")][0]
feats = pd.read_csv(os.path.join(d0, ft), sep="\t", header=None, nrows=5)
print("\n=== features columns (", ft, ") shape nrows=5 ===")
print(feats.to_string())

# how many barcodes (spots) in that sample, and in-tissue count
bcf = [f for f in os.listdir(d0) if f.endswith("barcodes.tsv.gz")][0]
with gzip.open(os.path.join(d0, bcf), "rt") as fh:
    n_bc = sum(1 for _ in fh)
print("\nbarcodes in first sample:", n_bc)
with gzip.open(os.path.join(d0, tp), "rt") as fh:
    pos = pd.read_csv(fh, header=None)
print("tissue positions rows:", len(pos), "| in_tissue counts:", pos[1].value_counts().to_dict())
