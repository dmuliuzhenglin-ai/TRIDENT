# -*- coding: utf-8 -*-
import os, pandas as pd
R = r"D:\LDAM_Metabolism\results"
F = r"D:\LDAM_Metabolism\figures"
for pdf in [F + r"\Figure15_WP13_robustness.pdf"]:
    with open(pdf, "rb") as f: h = f.read(8)
    print(os.path.basename(pdf), "valid PDF:", h.startswith(b"%PDF-"))
for fn in ["wp13_steiger.csv", "wp13_reverse_mr.csv", "wp13_power.csv",
           "wp13_meta.csv", "wp13_mvmr.csv", "wp13_radial.csv"]:
    df = pd.read_csv(os.path.join(R, fn))
    print(f"{fn:<24} rows={len(df):>3} cols={len(df.columns)}")
st = pd.read_csv(os.path.join(R, "wp13_steiger.csv"))
print("\nSteiger NaN p remaining:", st["steiger_p"].isna().sum())
print("correct forward count:", int(st["correct_direction"].sum()), "/", len(st))
