# -*- coding: utf-8 -*-
"""
Conditional, covariate-shift and adaptive conformal coverage on sharp boxes.
============================================================================
M5/T3 supplies marginal (and group) coverage. This module closes the gap to
deployment where the marginal guarantee is not enough:

  * ``mondrian_conformal`` - separate calibration within every subpopulation so
    each group attains 1-alpha coverage rather than only on average;
  * ``weighted_conformal`` - distribution-free coverage under covariate shift,
    using likelihood-ratio weights (Barber-Candes-Ramdas-Tibshirani). The ratio
    is estimated with a classifier when not supplied;
  * ``adaptive_conformal`` - the Adaptive Conformal Inference update
    (Gibbs-Candes) that tracks a moving target over a time-ordered sequence.

All routines operate on the structural sharp box from ``ipfa.py`` and use the
one-hot-truth distance 1 - sharp_hi_y as the nonconformity score. They require
labels; no unlabelled coverage claim is made.
"""
from __future__ import annotations
import numpy as np
import pandas as pd

from .model import DEATH_MODES


# ------------------------------------------------------------ shared utilities
def _hi_matrix(sharp, K):
    return sharp[[f"sharp_hi_{m}" for m in DEATH_MODES[:K]]].to_numpy(float)


def _conformal_scores(sharp, y):
    y = np.asarray(y, int)
    K = sum(1 for c in sharp.columns if c.startswith("sharp_hi_"))
    hi = _hi_matrix(sharp, K)
    return 1.0 - hi[np.arange(len(y)), y]


def _weighted_quantile(values, weights, target):
    """Smallest value whose cumulative normalised weight reaches target."""
    order = np.argsort(values)
    v = np.asarray(values)[order]
    w = np.asarray(weights)[order]
    cum = np.cumsum(w) / w.sum()
    hits = np.where(cum >= target - 1e-12)[0]
    return float(v[hits[0]])


def _finite_target(n, alpha):
    # finite-sample (n+1) target level used by split conformal
    return min(1.0, np.ceil((n + 1) * (1 - alpha)) / n)


# ------------------------------------------------------------ (1) Mondrian
def mondrian_conformal(sharp, y, groups, alpha=0.1):
    """
    Per-group calibrated quantiles and empirical coverage on sharp boxes.

    Returns a DataFrame with one row per group: calibration size, the group
    quantile, the group's empirical coverage and the marginal coverage for
    comparison.
    """
    scores = _conformal_scores(sharp, y)
    groups = np.asarray(groups)
    y = np.asarray(y, int)
    rows = []
    for g in np.unique(groups):
        idx = np.where(groups == g)[0]
        s = scores[idx]
        target = _finite_target(len(idx), alpha)
        q = _weighted_quantile(s, np.ones(len(s)), target)
        covered = s <= q + 1e-9
        rows.append({"group": g, "n": len(idx), "quantile": q,
                     "empirical_coverage": float(covered.mean()),
                     "target_coverage": 1 - alpha})
    out = pd.DataFrame(rows)
    out.attrs = {"marginal_coverage": float(np.mean([
        r["empirical_coverage"] for r in rows]))}
    return out


# ------------------------------------------------------------ (2) weighted / shift
def estimate_density_ratio(X_cal, X_test):
    """
    Estimate w(x) = p_test(x)/p_cal(x) for calibration points via a probabilistic
    classifier (test=1, cal=0); the odds p/(1-p) estimate the ratio.
    """
    from sklearn.linear_model import LogisticRegression
    X_cal = np.asarray(X_cal, float)
    X_test = np.asarray(X_test, float)
    X = np.vstack([X_cal, X_test])
    z = np.concatenate([np.zeros(len(X_cal)), np.ones(len(X_test))])
    clf = LogisticRegression(max_iter=1000).fit(X, z)
    p = clf.predict_proba(X_cal)[:, 1]
    p = np.clip(p, 1e-6, 1 - 1e-6)
    return p / (1.0 - p)


def weighted_conformal(sharp, y, X_cal, X_test=None, alpha=0.1, ratios=None):
    """
    Covariate-shift conformal quantile on the sharp box.

    ``ratios`` are importance weights for the calibration points (test/cal
    density ratio). They are estimated from ``X_cal``/``X_test`` when omitted.
    Returns the weighted quantile, the weights and the (calibration) coverage.
    """
    scores = _conformal_scores(sharp, y)
    if ratios is None:
        if X_test is None:
            raise ValueError("provide ratios or X_test to estimate them")
        ratios = estimate_density_ratio(X_cal, X_test)
    ratios = np.asarray(ratios, float)
    ratios = np.clip(ratios, 1e-6, None)
    target = _finite_target(len(scores), alpha)
    q = _weighted_quantile(scores, ratios, target)
    return {"quantile": q, "weights": ratios,
            "calibration_coverage": float(np.mean(scores <= q + 1e-9)),
            "target_coverage": 1 - alpha}


# ------------------------------------------------------------ (3) ACI
def aci_step(alpha_t, covered, target, gamma):
    """One Adaptive Conformal Inference update (Gibbs-Candes)."""
    error = 0.0 if covered else 1.0
    return alpha_t + gamma * (error - target)


def adaptive_conformal(sharp_list, y_list, target=0.1, gamma=0.05,
                       alpha_0=None):
    """
    Run ACI over a time-ordered sequence of (sharp box, label) pairs.

    At each step the miscoverage level alpha_t is updated from whether the
    previous box covered the truth, and the corresponding quantile is recomputed.
    Returns a DataFrame of per-step alpha, quantile, coverage and width.
    """
    if alpha_0 is None:
        alpha_0 = target
    alpha_t = alpha_0
    rows = []
    past_scores = []
    for t, (sharp, y) in enumerate(zip(sharp_list, y_list)):
        s = float(_conformal_scores(sharp, np.asarray([y]))[0])
        past_scores.append(s)
        lvl = 1 - alpha_t
        q = float(np.quantile(past_scores, min(1.0, lvl), method="higher"))
        covered = s <= q + 1e-9
        rows.append({"step": t, "alpha_t": alpha_t, "quantile": q,
                     "covered": bool(covered)})
        alpha_t = aci_step(alpha_t, covered, target, gamma)
    out = pd.DataFrame(rows)
    out.attrs = {"mean_coverage": float(out["covered"].mean()),
                 "target_coverage": 1 - target}
    return out
