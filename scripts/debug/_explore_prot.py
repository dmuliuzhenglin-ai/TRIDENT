import pandas as pd, numpy as np, os
BASE = r"C:\Users\19367\Doubao\chats\2026-12-08\new-chat"

p1 = pd.read_csv(os.path.join(BASE, r"a1_data\PXD064519\proteinGroups.txt"),
                 sep="\t", low_memory=False)
print("PXD064519 rows:", len(p1))
genes1 = set()
for g in p1["GENE"].dropna():
    genes1.update(str(g).split(";"))
core = ["FDX1","DLAT","DLST","GPX4","SLC7A11","NFE2L2","FTL","FTH1","GCLC","GCLM",
        "SLC3A2","ACLY","CS","PDHA1","PDHB","LIAS","LIPT1","ACTB","RAC1"]
print("core in PXD064519:", [g for g in core if g in genes1])
print("LFQ cols:", [c for c in p1.columns if c.startswith("LFQ")])

xlsx = os.path.join(BASE, r"a1_data\PXD068312\20240412_EVO_EVO_MVL_FAIMS_2CV_Endurance15_44min_P0705_DDA_TMTPro_Proteins.xlsx")
print("\nPXD068312 xlsx sheets:", pd.ExcelFile(xlsx).sheet_names)
p2 = pd.read_csv(os.path.join(BASE, r"a1_data\PXD068312\20240412_EVO_EVO_MVL_FAIMS_2CV_Endurance15_44min_P0705_DDA_TMTPro_Proteins.txt"),
                  sep="\t", low_memory=False)
print("PXD068312 rows:", len(p2))
genes2 = set(str(g) for g in p2["Gene Symbol"].dropna())
print("core in PXD068312:", [g for g in core if g in genes2])
ann = [c for c in p2.columns if "Abundance" not in c and not c.startswith("#")]
print("\nnon-abundance cols:", ann[:30])
