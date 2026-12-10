# -*- coding: utf-8 -*-
"""
Structural trade-off parameter estimator (WP10, contribution 2).
================================================================
A single mechanistic parameter governs the FR -> cuproptosis conversion:

    L_cupro = alpha + theta * FR + e.

Three estimators are provided and honestly labelled:

  * ``tradeoff_ols``  - point estimate under conditional mean independence
    E[e|FR]=0 (the adjusted slope), with its standard error;
  * ``tradeoff_kink`` - regression-kink design using the estimated gate
    threshold tau: the slope of L_cupro against the gating variable is allowed
    to change at tau. An F-test asks whether the kink is real; if the gate
    threshold is exogenous it supplies an additional identifying restriction;
  * ``tradeoff_bounds`` - partial-identification (sensitivity) bounds when
    exogeneity is not credible. If the conditional mean of the residual is
    bounded in [-c, c], the slope is bounded by +/- c / range(FR).

The structural / discrete-choice identification machinery is borrowed from
econometrics (threshold-crossing and kink models); its novelty is the first
structural formalisation of the metabolic death-mode switch and an explicit
map from assumptions to point- vs set-identification.
"""
from __future__ import annotations
import numpy as np
import pandas as pd


def _ols_slope(x, y):
    x = np.asarray(x, float); y = np.asarray(y, float)
    n = len(x)
    xc, yc = x - x.mean(), y - y.mean()
    theta = np.dot(xc, yc) / np.dot(xc, xc)
    resid = yc - theta * xc
    sxx = np.dot(xc, xc)
    se = np.sqrt(np.sum(resid ** 2) / (n - 2) / sxx)
    return theta, se, resid


def tradeoff_ols(FR, L_cupro):
    """Point estimate of theta under conditional mean independence."""
    theta, se, _ = _ols_slope(FR, L_cupro)
    return {"theta": theta, "se": se,
            "ci_low": theta - 1.96 * se, "ci_high": theta + 1.96 * se,
            "identified": "point (under E[e|FR]=0)"}


def tradeoff_kink(g, L_cupro, tau):
    """
    Regression-kink estimate: separate slopes on either side of tau, with a
    continuous join. Returns the two slopes, their change and an F-test versus
    a single linear fit.
    """
    g = np.asarray(g, float); y = np.asarray(L_cupro, float)
    lo = g < tau; hi = ~lo
    if lo.sum() < 3 or hi.sum() < 3:
        return {"slope_below": np.nan, "slope_above": np.nan,
                "slope_change": np.nan, "f_stat": np.nan, "kink_real": False}

    def seg_slope(m):
        return _ols_slope(g[m], y[m])[0]

    s_lo, s_hi = seg_slope(lo), seg_slope(hi)
    # piecewise continuous fitted values (intercept chosen per segment)
    yhat = np.zeros_like(y)
    for m, s in ((lo, s_lo), (hi, s_hi)):
        a = y[m].mean() - s * g[m].mean()
        yhat[m] = a + s * g[m]
    rss_kink = np.sum((y - yhat) ** 2)
    _, _, r_single = _ols_slope(g, y)
    rss_single = np.sum(r_single ** 2)
    df2 = len(y) - 3
    f = ((rss_single - rss_kink) / 1) / (rss_kink / df2)
    return {"slope_below": s_lo, "slope_above": s_hi,
            "slope_change": s_hi - s_lo, "f_stat": f,
            "kink_real": bool(f > 3.0)}


def tradeoff_bounds(FR, L_cupro, c=None):
    """
    Partial-identification bounds on theta.

    c : bound on the conditional mean of the structural residual. Defaults to
        the largest absolute observed residual. The slope contribution of a
        residual mean bounded in [-c, c] is at most c / range(FR).
    """
    theta, _, resid = _ols_slope(FR, L_cupro)
    if c is None:
        c = np.max(np.abs(resid))
    span = np.asarray(FR).max() - np.asarray(FR).min()
    delta = c / span
    return {"theta_point": theta, "theta_low": theta - delta,
            "theta_high": theta + delta, "residual_bound_c": c,
            "identified": "set (partial identification)"}


def structural_table(FR, L_cupro, g=None, tau=None):
    """Audit table combining the point, kink and partial-ID estimators."""
    rows = []
    o = tradeoff_ols(FR, L_cupro)
    rows.append({"estimator": "OLS point", "estimate": o["theta"],
                 "low": o["ci_low"], "high": o["ci_high"],
                 "status": o["identified"]})
    b = tradeoff_bounds(FR, L_cupro)
    rows.append({"estimator": "partial-ID bounds", "estimate": b["theta_point"],
                 "low": b["theta_low"], "high": b["theta_high"],
                 "status": b["identified"]})
    if g is not None and tau is not None:
        k = tradeoff_kink(g, L_cupro, tau)
        rows.append({"estimator": "kink slope change",
                     "estimate": k["slope_change"], "low": np.nan,
                     "high": np.nan,
                     "status": f"F={k['f_stat']:.2f}; "
                               f"{'kink detected' if k['kink_real'] else 'no kink'}"})
    return pd.DataFrame(rows)
