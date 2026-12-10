# -*- coding: utf-8 -*-
"""
Invariant causal prediction and structural counterfactuals (WP6, contribution B).
=================================================================================
Invariant Causal Prediction (after Peters, Buehlmann & Meinshausen, 2016)
estimates the causal parents of a target Y by exploiting *multiple environments*.
A candidate predictor set S is accepted only when the conditional distribution
of Y given X_S is invariant across environments, here tested for a linear
structural equation by
  (1) a Chow / joint-F test for equal regression coefficients across envs, and
  (2) a Levene test for equal residual variance across envs.

The full ICP intersects every accepted subset. Because 2**p subset enumeration
is intractable for large p, this implementation provides the exact treatment of
the empty set and all singletons, plus a forward-selection maximal accepted set.
The assumptions (linear additive SEM, environment coverage, no unmeasured
confounding) and the observational limitation on edge *direction* are stated
explicitly. Counterfactuals are then computed on the fitted structural equation
by do-intervention, replacing the hand-set execution coefficients.
"""
from __future__ import annotations
import itertools
import numpy as np
import pandas as pd
from scipy.stats import f as f_dist, levene


def _design(X):
    X = np.asarray(X, float)
    if X.ndim == 1:
        X = X[:, None]
    return np.column_stack([np.ones(len(X)), X])


def _ols(X1, y):
    beta, *_ = np.linalg.lstsq(X1, y, rcond=None)
    resid = y - X1 @ beta
    return beta, resid, float(resid @ resid)


def chow_test(X, y, env):
    """Joint-F test: pooled coefficients vs one coefficient set per environment."""
    X1 = _design(X)
    n, k = X1.shape
    _, _, rss_pool = _ols(X1, y)
    rss_un, df_un = 0.0, 0
    for e in np.unique(env):
        m = env == e
        Xe = _design(X[m])
        if Xe.shape[0] > Xe.shape[1]:
            _, _, rss_e = _ols(Xe, y[m])
            rss_un += rss_e
            df_un += Xe.shape[0] - Xe.shape[1]
    df_diff = max(n - k - df_un, 1)
    if rss_un <= 0 or df_un <= 0:
        return np.nan, np.nan
    F = ((rss_pool - rss_un) / df_diff) / (rss_un / df_un)
    return float(F), float(1 - f_dist.cdf(max(F, 0), df_diff, df_un))


def variance_test(X, y, env):
    """Levene test for homoscedastic residuals across environments."""
    X1 = _design(X)
    groups = []
    for e in np.unique(env):
        m = env == e
        if m.sum() > X1.shape[1] + 1:
            beta, *_ = _ols(X1[m], y[m])
            groups.append(y[m] - X1[m] @ beta)
    if len(groups) < 2:
        return np.nan, np.nan
    W, p = levene(*groups, center="median")
    return float(W), float(p)


def invariance_test(X, y, env, cols, alpha=0.05, test_variance=True):
    """Return (accepted, detail) for the predictor column subset ``cols``.

    With ``test_variance`` False the residual-variance (Levene) requirement is
    dropped, giving a heteroskedastic-robust *coefficient-stability* criterion.
    """
    Xs = X[:, list(cols)] if len(cols) else np.ones((len(y), 1))
    Fc, pc = chow_test(Xs, y, env)
    Fv, pv = variance_test(Xs, y, env)
    accepted = np.isnan(pc) or pc > alpha
    if test_variance:
        accepted = accepted and (np.isnan(pv) or pv > alpha)
    return bool(accepted), {"n_predictors": len(cols),
                            "chow_p": pc, "variance_p": pv}


def icp(X, y, env, feature_names, alpha=0.05, exact=True, max_exact_p=11,
        test_variance=True):
    """
    Run ICP and return a per-feature audit table and the estimated parent set.

    When ``exact`` is True and the number of subsets is tractable, every subset
    is tested and the parent set is the intersection of all accepted sets (the
    classical finite-sample conservative ICP estimator); the largest accepted
    subset is also reported. Otherwise a forward selection intersected with the
    accepted singletons is used. ``test_variance=False`` selects the
    heteroskedastic-robust coefficient-stability criterion.

    Returns
    -------
    table : DataFrame with the singleton invariance p-values / acceptance.
    parents : list of feature names in the estimated causal parent set.
    """
    X = np.asarray(X, float)
    y = np.asarray(y, float)
    env = np.asarray(env)
    p = X.shape[1]

    empty_ok, _ = invariance_test(X, y, env, [], alpha, test_variance)
    rows, singleton_keep = [], set()
    for j in range(p):
        ok, det = invariance_test(X, y, env, [j], alpha, test_variance)
        if ok:
            singleton_keep.add(feature_names[j])
        rows.append({"feature": feature_names[j], "chow_p": det["chow_p"],
                     "variance_p": det["variance_p"], "singleton_invariant": ok})
    table = pd.DataFrame(rows)

    method = "exact-intersection"
    maximal = []
    if exact and p <= max_exact_p:
        accepted_sets = []
        for r in range(0, p + 1):
            for subset in itertools.combinations(range(p), r):
                ok, _ = invariance_test(X, y, env, list(subset), alpha,
                                        test_variance)
                if ok:
                    accepted_sets.append(set(subset))
        if accepted_sets:
            inter = set.intersection(*accepted_sets)
            parents = sorted(feature_names[j] for j in inter)
            biggest = max(accepted_sets, key=len)
            maximal = sorted(feature_names[j] for j in biggest)
        else:
            parents, maximal = [], []
    else:
        method = "forward-approximation"
        selected, current = [], []
        order = sorted(range(p), key=lambda j: (
            1.0 if np.isnan(rows[j]["chow_p"]) else rows[j]["chow_p"]), reverse=True)
        for j in order:
            cand = current + [j]
            ok, _ = invariance_test(X, y, env, cand, alpha, test_variance)
            if ok:
                current, selected = cand, cand
        parents = sorted({feature_names[j] for j in selected} & singleton_keep)
        maximal = sorted(feature_names[j] for j in selected)

    table.attrs["method"] = method
    table.attrs["criterion"] = "strict" if test_variance else "coefficient-stability"
    table.attrs["empty_set_accepted"] = bool(empty_ok)
    table.attrs["parent_set"] = parents
    table.attrs["maximal_accepted_set"] = maximal
    return table, parents


def structural_counterfactual(X, y, feature_names, parents, do_var, do_grid):
    """
    Fit the structural equation on the parent set and compute do-intervention ACE.

    Parameters
    ----------
    do_var : feature name whose value is set by the intervention.
    do_grid : iterable of intervention values (in the same units as the column).

    Returns
    -------
    DataFrame with the mean observed prediction and the do-intervention mean /
    average causal effect at each intervention value.
    """
    X = np.asarray(X, float)
    y = np.asarray(y, float)
    pidx = [feature_names.index(v) for v in parents] if parents else []
    Xb = X[:, pidx] if pidx else np.ones((len(y), 1))
    X1 = _design(Xb)
    beta, *_ = np.linalg.lstsq(X1, y, rcond=None)
    base_mean = float((X1 @ beta).mean())

    if do_var not in feature_names or do_var not in parents:
        # not an identified parent: the do-effect cannot be estimated
        return pd.DataFrame([{"do_value": v, "mean_y_do": np.nan,
                              "ace": np.nan, "identified": False} for v in do_grid])
    k = pidx.index(feature_names.index(do_var))
    rows = []
    for v in do_grid:
        Xi = Xb.copy()
        Xi[:, k] = v
        mean_do = float((_design(Xi) @ beta).mean())
        rows.append({"do_value": float(v), "mean_y_do": mean_do,
                     "ace": mean_do - base_mean, "identified": True})
    return pd.DataFrame(rows)
