# -*- coding: utf-8 -*-
import pandas as pd
cov = pd.read_csv(r"C:\Users\19367\Doubao\chats\2026-12-08\new-chat\a2_data\GSE138852\GSE138852_covariates.csv.gz")
print(cov.columns.tolist())
print(cov.head(3).to_string())
for c in cov.columns:
    if cov[c].nunique() < 20:
        print(c, "->", cov[c].value_counts().to_dict())
