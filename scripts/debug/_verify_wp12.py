# -*- coding: utf-8 -*-
import os, pandas as pd
R = r"D:\LDAM_Metabolism\results"
pdf = r"D:\LDAM_Metabolism\figures\Figure14_WP12_authenticated_MR.pdf"
# PDF header check
with open(pdf, "rb") as f:
    head = f.read(8)
print("PDF header:", head, "valid:", head.startswith(b"%PDF-"))
# CSVs parse and row counts
for fn in ["wp12_mr_estimates.csv", "wp12_mr_heterogeneity.csv", "wp12_mr_coloc.csv",
           "wp12_mr_leave_one_out.csv", "wp12_mr_instruments.csv",
           "wp12_mr_diagnostics.csv"]:
    df = pd.read_csv(os.path.join(R, fn))
    print(f"{fn:<28} rows={len(df):>4} cols={len(df.columns)}")
# sanity: no NaN beta in primary estimates
est = pd.read_csv(os.path.join(R, "wp12_mr_estimates.csv"))
print("\nany NaN beta in estimates:", est["beta"].isna().any())
print("degenerate Egger count:", est["interpretation"].str.contains("degenerate").sum())
