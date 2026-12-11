# -*- coding: utf-8 -*-
"""
09_tradeoff.py
Core WP2 test: does ferroptosis resistance (FR) push cells into the
cuproptosis / disulfidptosis susceptibility region?

Four complementary, pre-specified analyses per alternative death mode:
  1. marginal Spearman correlation with FR;
  2. partial Spearman controlling for condition (and separately condition+LDAM);
  3. standardised multiple regression  death ~ FR + condition + LDAM (OLS, p);
  4. median-split 2x2 enrichment (odds ratio, Fisher exact).
All numbers are computed from the data; the script does not pre-judge the result.

Outputs
-------
results/WP2_tradeoff_summary.csv   one row per death mode x analysis
"""
from __future__ import annotations
import os
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, pearsonr, t as tdist, fisher_exact

import config as C

DEATH = ["cuproptosis_score", "disulfidptosis_score"]


def partial_spearman(x: pd.Series, y: pd.Series, controls: list[pd.Series]) -> float:
    rx = x.rank().to_numpy(float)
    ry = y.rank().to_numpy(float)
    A = np.column_stack([np.ones(len(rx))] + [z.to_numpy(float) for z in controls])
    bx, *_ = np.linalg.lstsq(A, rx, rcond=None)
    by, *_ = np.linalg.lstsq(A, ry, rcond=None)
    return float(pearsonr(rx - A @ bx, ry - A @ by)[0])


def ols_std(y: pd.Series, fr: pd.Series, is_ad: pd.Series, ldam: pd.Series):
    z = lambda s: (s - s.mean()) / s.std(ddof=1)
    X = np.column_stack([np.ones(len(y)), z(fr).to_numpy(),
                         is_ad.to_numpy(float), z(ldam).to_numpy()])
    Y = z(y).to_numpy()
    beta, *_ = np.linalg.lstsq(X, Y, rcond=None)
    n, k = X.shape
    resid = Y - X @ beta
    cov = (resid @ resid / (n - k)) * np.linalg.inv(X.T @ X)
    se = np.sqrt(np.diag(cov))
    tstat = beta / se
    p = 2 * tdist.sf(abs(tstat), df=n - k)
    return float(beta[1]), float(p[1])     # FR standardised coefficient


def main():
    m = pd.read_csv(os.path.join(C.DATA_PROC, "microglia_death_metadata.csv"))
    m["is_ad"] = (m["condition"] == "AD").astype(int)
    fr = m["FR_score"]

    rows = []
    for death in DEATH:
        y = m[death]
        rho, rho_p = spearmanr(fr, y)
        p_cond = partial_spearman(fr, y, [m["is_ad"]])
        p_both = partial_spearman(fr, y, [m["is_ad"], m["ldam_score"]])
        beta, beta_p = ols_std(y, fr, m["is_ad"], m["ldam_score"])

        fr_hi = fr >= fr.median()
        t_hi = y >= y.median()
        table = [[int((fr_hi & t_hi).sum()), int((fr_hi & ~t_hi).sum())],
                 [int((~fr_hi & t_hi).sum()), int((~fr_hi & ~t_hi).sum())]]
        OR, fisher_p = fisher_exact(table)
        p_hi = t_hi[fr_hi].mean()
        p_lo = t_hi[~fr_hi].mean()

        label = death.replace("_score", "")
        rows += [
            {"death_mode": label, "analysis": "marginal Spearman", "statistic": rho, "p": rho_p},
            {"death_mode": label, "analysis": "partial Spearman (condition)", "statistic": p_cond, "p": np.nan},
            {"death_mode": label, "analysis": "partial Spearman (condition+LDAM)", "statistic": p_both, "p": np.nan},
            {"death_mode": label, "analysis": "standardised regression FR coefficient", "statistic": beta, "p": beta_p},
            {"death_mode": label, "analysis": "median-split odds ratio", "statistic": OR, "p": fisher_p},
        ]
        print(f"===== {label} =====")
        print(f"  Spearman rho={rho:.3f} (p={rho_p:.4f}) | partial(cond)={p_cond:.3f} "
              f"| partial(cond+LDAM)={p_both:.3f}")
        print(f"  std beta(FR)={beta:.3f} (p={beta_p:.4f}) | OR={OR:.3f} (Fisher p={fisher_p:.4f})")
        print(f"  P(high death | high FR)={p_hi:.3f} vs P(high death | low FR)={p_lo:.3f}\n")

    out = pd.DataFrame(rows)
    out_path = os.path.join(C.RESULTS, "WP2_tradeoff_summary.csv")
    out.to_csv(out_path, index=False)
    print("Saved ->", out_path)


if __name__ == "__main__":
    main()
