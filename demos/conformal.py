# -*- coding: utf-8 -*-
"""
Conformal uncertainty quantification for death-mode decisions (WP6, contribution C).
=====================================================================================
Split-conformal prediction turns the point choice probabilities into prediction
*sets* with a distribution-free, finite-sample coverage guarantee:

    P( y in C(X) ) >= 1 - alpha,

without any assumption on the underlying classifier beyond exchangeability.
Because cells are clustered within biological samples, the calibration / test
split is performed on whole sample groups (GroupKFold-style) so the guarantee is
not broken by intra-sample dependence.

Two nonconformity rules are provided:
  * "naive" : score 1 - p_y, threshold the class probabilities;
  * "aps"   : Adaptive Prediction Sets (Romano et al., 2020), rank-based sets
              with a randomised boundary that give class-conditional coverage
              and ordered, coherent sets while retaining the guarantee.
"""
from __future__ import annotations
import numpy as np
import pandas as pd


def group_split(groups, calib_frac=0.5, seed=0):
    """Return (calib_idx, test_idx) split on whole groups, never on cells."""
    rng = np.random.default_rng(seed)
    groups = np.asarray(groups)
    uniq = np.unique(groups)
    rng.shuffle(uniq)
    n_cal = max(1, int(round(len(uniq) * calib_frac)))
    cal_groups = set(uniq[:n_cal])
    calib = np.array([g in cal_groups for g in groups])
    return np.where(calib)[0], np.where(~calib)[0]


def _finite_quantile(scores, alpha):
    """Conformal (n+1) corrected quantile of the nonconformity scores."""
    n = len(scores)
    qlevel = min(1.0, np.ceil((n + 1) * (1 - alpha)) / n)
    return float(np.quantile(scores, qlevel, method="higher"))


# ------------------------------------------------------------- naive
def _naive_scores(P, y):
    return 1.0 - P[np.arange(len(y)), y]


def _naive_sets(P, q):
    sets = (1.0 - P) <= q
    # guarantee a coherent, non-empty set: always include the top-1 class
    empty = ~sets.any(axis=1)
    if empty.any():
        sets[np.where(empty)[0], P[empty].argmax(1)] = True
    return sets


# ------------------------------------------------------------- APS
def _aps_calibration_scores(P, y, rng):
    """Randomised cumulative-rank nonconformity score for each calibration point."""
    order = np.argsort(-P, axis=1)
    sorted_p = np.take_along_axis(P, order, axis=1)
    cumsum = np.cumsum(sorted_p, axis=1)
    ranks = np.empty_like(order)
    ranks[np.arange(len(P))[:, None], order] = np.arange(P.shape[1])
    r = ranks[np.arange(len(y)), y]
    cum_before = cumsum[np.arange(len(y)), r] - P[np.arange(len(y)), y]
    u = rng.random(len(y))
    return cum_before + u * P[np.arange(len(y)), y]


def _aps_sets(P, q, rng):
    """Build rank-based prediction sets with a randomised boundary."""
    order = np.argsort(-P, axis=1)
    sorted_p = np.take_along_axis(P, order, axis=1)
    cumsum = np.cumsum(sorted_p, axis=1)
    u = rng.random(len(P))
    sets = np.zeros_like(P, dtype=bool)
    for i in range(len(P)):
        # include classes whose cumulative mass (with randomised edge) is <= q
        for r in range(P.shape[1]):
            j = order[i, r]
            edge = cumsum[i, r] - sorted_p[i, r] + u[i] * sorted_p[i, r]
            if edge <= q:
                sets[i, j] = True
            else:
                break
        if not sets[i].any():
            sets[i, order[i, 0]] = True
    return sets


def conformal_predict(P, y, groups, alpha=0.1, method="naive",
                      calib_frac=0.5, seed=0):
    """
    Fit the conformal threshold on a group-held calibration set and evaluate it.

    Returns
    -------
    DataFrame of per-test-cell set sizes and a coverage summary in ``attrs``.
    """
    P = np.asarray(P, float)
    y = np.asarray(y, int)
    cal_idx, test_idx = group_split(groups, calib_frac, seed)
    rng = np.random.default_rng(seed)

    if method == "aps":
        scores = _aps_calibration_scores(P[cal_idx], y[cal_idx], rng)
        q = _finite_quantile(scores, alpha)
        sets = _aps_sets(P[test_idx], q, rng)
    else:
        scores = _naive_scores(P[cal_idx], y[cal_idx])
        q = _finite_quantile(scores, alpha)
        sets = _naive_sets(P[test_idx], q)

    yt = y[test_idx]
    covered = sets[np.arange(len(yt)), yt]
    out = pd.DataFrame({"test_index": test_idx, "true_class": yt,
                        "set_size": sets.sum(1), "covered": covered})
    per_class = {}
    for c in range(P.shape[1]):
        m = yt == c
        per_class[c] = float(covered[m].mean()) if m.any() else np.nan
    out.attrs = {
        "method": method, "alpha": alpha, "threshold": q,
        "n_calibration": len(cal_idx), "n_test": len(test_idx),
        "empirical_coverage": float(covered.mean()),
        "mean_set_size": float(sets.sum(1).mean()),
        "per_class_coverage": per_class,
    }
    return out


def coverage_curve(P, y, groups, alphas=(0.2, 0.1, 0.05), methods=("naive", "aps"),
                   calib_frac=0.5, seed=0):
    """Tabulate coverage and set size across miscoverage levels and methods."""
    rows = []
    for method in methods:
        for alpha in alphas:
            r = conformal_predict(P, y, groups, alpha, method, calib_frac, seed)
            a = r.attrs
            rows.append({"method": method, "target_coverage": 1 - alpha,
                         "empirical_coverage": a["empirical_coverage"],
                         "mean_set_size": a["mean_set_size"],
                         "n_test": a["n_test"]})
    return pd.DataFrame(rows)
