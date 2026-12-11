# -*- coding: utf-8 -*-
import pandas as pd
SRC = r"C:\Users\19367\Doubao\chats\2026-12-08\new-chat\a2_data\GSE138852"
cov = pd.read_csv(SRC + r"\GSE138852_covariates.csv.gz")
print(cov.columns.tolist())
print(cov.head(3).to_string())
