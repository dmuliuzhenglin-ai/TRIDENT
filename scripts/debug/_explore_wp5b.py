import pandas as pd, os
BASE = r"C:\Users\19367\Doubao\chats\2026-12-08\new-chat"

# PXD064519: find quantitative intensity columns
p1 = pd.read_csv(os.path.join(BASE, r"a1_data\PXD064519\proteinGroups.txt"),
                 sep="\t", nrows=2, low_memory=False)
quant = [c for c in p1.columns if "LFQ" in c or "Intensity" in c]
print("PXD064519 quantitative cols:", quant)

# GSE162610 cell types
m = pd.read_csv(os.path.join(BASE, r"a2_data\GSE162610\GSE162610_barcode_metadata.tsv.gz"),
                sep="\t", usecols=["sample_id","time","celltype"])
print("\nGSE162610 n =", len(m))
print(m["celltype"].value_counts())
print("\nby sample:", m.groupby("sample_id")["celltype"].size().to_dict())

# GSE138852 cell types / condition
cov = pd.read_csv(os.path.join(BASE, r"a2_data\GSE138852\GSE138852_covariates.csv.gz"))
print("\nGSE138852 n =", len(cov))
print(cov["oupSample.cellType"].value_counts())
print("\n", cov["oupSample.batchCond"].value_counts())
