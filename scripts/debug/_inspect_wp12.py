# -*- coding: utf-8 -*-
import pandas as pd, numpy as np
R = r"D:\LDAM_Metabolism\results"
est = pd.read_csv(R + r"\wp12_mr_estimates.csv")
het = pd.read_csv(R + r"\wp12_mr_heterogeneity.csv")
coloc = pd.read_csv(R + r"\wp12_mr_coloc.csv")
diag = pd.read_csv(R + r"\wp12_mr_diagnostics.csv")

print("=== IVW / Wald estimates (all) ===")
iv = est[est.method.isin(["IVW", "Wald ratio"])][
    ["exposure", "outcome", "n_snp", "beta", "se", "p", "ci_low", "ci_high"]]
print(iv.to_string(index=False, float_format=lambda x: f"{x:.4g}"))

print("\n=== Egger / WM (n>=3) ===")
print(est[~est.method.isin(["IVW", "Wald ratio"])][
    ["exposure", "outcome", "method", "beta", "se", "p"]].to_string(
        index=False, float_format=lambda x: f"{x:.4g}"))

print("\n=== Heterogeneity (significant only) ===")
print(het[het.p < 0.05].to_string(index=False, float_format=lambda x: f"{x:.4g}"))

print("\n=== Coloc PP.H4 (top 10) ===")
print(coloc.sort_values("PP.H4", ascending=False)[
    ["exposure_id", "outcome_id", "PP.H0", "PP.H3", "PP.H4"]].head(10).to_string(
        index=False, float_format=lambda x: f"{x:.4g}"))

print("\n=== Diagnostics ===")
print(diag.to_string(index=False, float_format=lambda x: f"{x:.3g}"))
