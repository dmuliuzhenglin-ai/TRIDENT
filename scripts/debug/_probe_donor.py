# -*- coding: utf-8 -*-
import pandas as pd
SRC = r"C:\Users\19367\Doubao\chats\2026-12-08\new-chat\a2_data\GSE138852"
counts = pd.read_csv(SRC + r"\GSE138852_counts.csv.gz", index_col=0).T
cov = pd.read_csv(SRC + r"\GSE138852_covariates.csv.gz").set_index("Unnamed: 0")
mg = cov.index[cov["oupSample.cellType"] == "mg"]
suffix = pd.Series(mg).str.split("_").str[1:].str.join("_")
print("unique barcode-suffix donors:", suffix.nunique())
print(suffix.value_counts().head(20))
