# -*- coding: utf-8 -*-
"""
16_external_tradeoff.py
Re-run the WP2 trade-off on the independent mouse cohort (GSE162610), using the
same four pre-specified analyses as the human cohort, plus two robustness
checks that address the specific weaknesses of a 19k-cell external dataset:

  1. marginal Spearman (FR vs each alternative death score);
  2. partial Spearman controlling for injury (and injury + LDAM);
  3. standardised OLS  death ~ FR + is_injured + LDAM;
  4. median-split 2x2 odds ratio (Fisher exact);
  --- robustness ---
  5. Spearman within Uninjured and within Injured cells (rules out injury
     composition driving the sign);
  6. sample-level Spearman across the 10 animals (median score per sample),
     which avoids cell-level pseudoreplication.

Outputs
-------
results/external_tradeoff_summary.csv
"""
from __future__ import annotations
import os
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, pearsonr, t as tdist, fisher_exact

import config as C

DEATH = ["cuproptosis_score", "disulfidptosis_score"]


def partial_spearman(x, y, controls):
    rx = x.rank().to_numpy(float)
    ry = y.rank().to_numpy(float)
    A = np.column_stack([np.ones(len(rx))] + [z.to_numpy(float) for z in controls])
    bx, *_ = np.linalg.lstsq(A, rx, rcond=None)
    by, *_ = np.linalg.lstsq(A, ry, rcond=None)
    return float(pearsonr(rx - A @ bx, ry - A @ by)[0])


def ols_std(y, fr, is_inj, ldam):
    z = lambda s: (s - s.mean()) / s.std(ddof=1)
    X = np.column_stack([np.ones(len(y)), z(fr).to_numpy(),
                         is_inj.to_numpy(float), z(ldam).to_numpy()])
    Y = z(y).to_numpy()
    beta, *_ = np.linalg.lstsq(X, Y, rcond=None)
    n, k = X.shape
    resid = Y - X @ beta
    cov = (resid @ resid / (n - k)) * np.linalg.inv(X.T @ X)
    se = np.sqrt(np.diag(cov))
    p = 2 * tdist.sf(np.abs(beta / se), df=n - k)
    return float(beta[1]), float(p[1])


def main():
    m = pd.read_csv(os.path.join(C.DATA_PROC, "external_microglia_metadata.csv"))
    fr = m["FR_score"]
    rows = []

    for death in DEATH:
        y = m[death]
        label = death.replace("_score", "")

        rho, rho_p = spearmanr(fr, y)
        p_cond = partial_spearman(fr, y, [m["is_injured"]])
        p_both = partial_spearman(fr, y, [m["is_injured"], m["LDAM_score"]])
        beta, beta_p = ols_std(y, fr, m["is_injured"], m["LDAM_score"])

        fr_hi, t_hi = fr >= fr.median(), y >= y.median()
        table = [[int((fr_hi & t_hi).sum()), int((fr_hi & ~t_hi).sum())],
                 [int((~fr_hi & t_hi).sum()), int((~fr_hi & ~t_hi).sum())]]
        OR, fisher_p = fisher_exact(table)
        p_hi, p_lo = t_hi[fr_hi].mean(), t_hi[~fr_hi].mean()

        for analysis, stat, p in [
            ("marginal Spearman", rho, rho_p),
            ("partial Spearman (injury)", p_cond, np.nan),
            ("partial Spearman (injury+LDAM)", p_both, np.nan),
            ("standardised regression FR coefficient", beta, beta_p),
            ("median-split odds ratio", OR, fisher_p),
        ]:
            rows.append({"death_mode": label, "analysis": analysis,
                         "statistic": stat, "p": p})

        # robustness 5: within-stratum Spearman
        for sname, sub in [("Uninjured", m[m["is_injured"] == 0]),
                           ("Injured", m[m["is_injured"] == 1])]:
            r, pp = spearmanr(sub["FR_score"], sub[death])
            rows.append({"death_mode": label,
                         "analysis": f"Spearman within {sname}",
                         "statistic": r, "p": pp})

        print(f"===== {label} (n={len(m)}) =====")
        print(f"  Spearman rho={rho:.3f} (p={rho_p:.2e}) | partial(inj)={p_cond:.3f} "
              f"| partial(inj+LDAM)={p_both:.3f}")
        print(f"  std beta(FR)={beta:.3f} (p={beta_p:.2e}) | OR={OR:.3f} "
              f"(Fisher p={fisher_p:.2e})")
        print(f"  P(high death|high FR)={p_hi:.3f} vs low FR={p_lo:.3f}")
        for sname, sub in [("Uninjured", m[m["is_injured"] == 0]),
                           ("Injured", m[m["is_injured"] == 1])]:
            r, pp = spearmanr(sub["FR_score"], sub[death])
            print(f"  within {sname}: rho={r:.3f} (p={pp:.2e})")
        print()

    # robustness 6: sample-level (10 animals), median per sample
    per_sample = m.groupby("sample_id")[["FR_score"] + DEATH].median()
    print("===== sample-level medians (n=10) =====")
    print(per_sample.round(3).to_string())
    for death in DEATH:
        label = death.replace("_score", "")
        r, pp = spearmanr(per_sample["FR_score"], per_sample[death])
        rows.append({"death_mode": label, "analysis": "sample-level Spearman (n=10)",
                     "statistic": r, "p": pp})
        print(f"  {label}: sample-level rho={r:.3f} (p={pp:.3f})")

    out = pd.DataFrame(rows)
    out_path = os.path.join(C.RESULTS, "external_tradeoff_summary.csv")
    out.to_csv(out_path, index=False)
    print("\nSaved ->", out_path)


if __name__ == "__main__":
    main()
