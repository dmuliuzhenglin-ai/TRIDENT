import pandas as pd, os
BASE = r"C:\Users\19367\Doubao\chats\2026-12-08\new-chat"

def head_cols(path, tag, n=3):
    df = pd.read_csv(path, sep="\t", nrows=n, low_memory=False)
    print(f"\n##### {tag} | shape(head)={df.shape}")
    print("ALL COLS:", list(df.columns)[:60])

# proteomics
head_cols(os.path.join(BASE, r"a1_data\PXD064519\proteinGroups.txt"), "PXD064519 proteinGroups")
head_cols(os.path.join(BASE, r"a1_data\PXD068312\20240412_EVO_EVO_MVL_FAIMS_2CV_Endurance15_44min_P0705_DDA_TMTPro_Proteins.txt"), "PXD068312 TMT proteins")

# GSE162610 full-cell metadata
meta = pd.read_csv(os.path.join(BASE, r"a2_data\GSE162610\GSE162610_barcode_metadata.tsv.gz"),
                   sep="\t", nrows=5)
print("\n##### GSE162610 metadata cols:", list(meta.columns))

# GSE138852 covariates cell types
cov = pd.read_csv(os.path.join(BASE, r"a2_data\GSE138852\GSE138852_covariates.csv.gz"))
print("\n##### GSE138852 covariates cols:", list(cov.columns))
for c in cov.columns:
    if cov[c].dtype == object and cov[c].nunique() < 30:
        print(f"\n{c} value counts:\n{cov[c].value_counts()}")
