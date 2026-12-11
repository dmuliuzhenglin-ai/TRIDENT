# -*- coding: utf-8 -*-
"""WP12 post-processing: flag degenerate MR-Egger and annotate multiple testing."""
import pandas as pd, numpy as np, os
# Portable repo root (this script lives in <ROOT>/scripts).
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = os.path.join(ROOT, "results")
est = pd.read_csv(os.path.join(R, "wp12_mr_estimates.csv"))
diag = pd.read_csv(os.path.join(R, "wp12_mr_diagnostics.csv"))

# number of primary causal tests (IVW / Wald), for family-wise threshold
n_tests = est.method.isin(["IVW", "Wald ratio"]).sum()
bonf = 0.05 / n_tests

def flag(row):
    m = row["method"]
    if m in ("MR-Egger slope", "MR-Egger intercept"):
        # numerical collapse: implausible z from near-zero residual at tiny n
        if abs(row["beta"] / row["se"]) > 8:
            return "degenerate Egger (residual ~0 at small n); do not interpret"
        if row["n_snp"] < 10:
            return "exploratory Egger (low power at n<10)"
    if m in ("IVW", "Wald ratio"):
        if row["p"] < bonf:
            return "survives Bonferroni"
        if row["p"] < 0.05:
            return "nominal only (does not survive Bonferroni)"
        return "null"
    return "ok"

est["interpretation"] = est.apply(flag, axis=1)
est["bonferroni_threshold"] = bonf
est.to_csv(os.path.join(R, "wp12_mr_estimates.csv"), index=False)

# annotate the dropped UKB iron and small-n design in diagnostics
diag["note"] = diag.apply(
    lambda r: "server has no tophits for this dataset (raw & clumped empty)"
    if r["exposure_id"] == "ukb-b-20447" else r["note"], axis=1)
diag.to_csv(os.path.join(R, "wp12_mr_diagnostics.csv"), index=False)

print("n primary tests:", n_tests, " Bonferroni alpha:", round(bonf, 5))
print("\nDegenerate Egger rows:")
print(est[est.interpretation.str.contains("degenerate")][
    ["exposure", "outcome", "method", "p"]].to_string(index=False))
print("\nNominal IVW/Wald (none survive Bonferroni):")
print(est[(est.method.isin(["IVW", "Wald ratio"])) & (est.p < 0.05)][
    ["exposure", "outcome", "n_snp", "beta", "p"]].to_string(index=False))
