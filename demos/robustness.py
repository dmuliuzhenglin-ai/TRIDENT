# -*- coding: utf-8 -*-
"""
Hierarchical and robustness inference for DeMoS (WP7).
======================================================
Cell-level associations are vulnerable to pseudoreplication: cells are clustered
within biological samples. This module provides the correct population-level and
sensitivity machinery:

  * mixed_effects_model  : random-intercept LMM (correct within-group inference),
                           with fixed-effect CI and the intra-class correlation;
  * sample_level_inference: aggregate to one record per sample, then Spearman
                           association with permutation p and bootstrap CI;
  * lagged_time_analysis  : cross-lag association over ordered time points;
  * iv_2sls               : two-stage least squares with first-stage diagnostics;
  * permutation_null      : within-group label-shuffled null distribution;
  * sensitivity_grid      : association recomputed across analysis settings.

The IV exclusion restriction and the cross-sectional (non-traced) nature of the
time analysis are assumptions made explicit by the caller; nothing here turns
observational data into a randomised intervention.
"""
from __future__ import annotations
import numpy as np
import pandas as pd


def _z(x):
    x = np.asarray(x, float)
    sd = x.std(ddof=0)
    return (x - x.mean()) / (sd if sd > 0 else 1.0)


def mixed_effects_model(df: pd.DataFrame, outcome: str, predictor: str,
                        group: str, covariates=None) -> dict:
    """Random-intercept linear mixed model on standardised variables (REML)."""
    import statsmodels.formula.api as smf
    d = df.copy()
    d["_y"] = _z(d[outcome])
    d["_x"] = _z(d[predictor])
    # unconditional (null) model for the standard intra-class correlation
    null = smf.mixedlm("_y ~ 1", d, groups=d[group]).fit(reml=True)
    nvg = float(null.cov_re.iloc[0, 0])
    icc_null = nvg / (nvg + float(null.scale))
    rhs = "_x"
    if covariates:
        for c in covariates:
            d["_" + c] = _z(d[c])
            rhs += " + _" + c
    md = smf.mixedlm("_y ~ " + rhs, d, groups=d[group])
    try:
        fit = md.fit(reml=True)
    except Exception:
        fit = md.fit(method="lbfgs", reml=True)
    var_g = float(fit.cov_re.iloc[0, 0])
    var_e = float(fit.scale)
    ci = fit.conf_int().loc["_x"]
    return {
        "outcome": outcome, "predictor": predictor, "group": group,
        "n_cells": len(d), "n_groups": d[group].nunique(),
        "beta": float(fit.fe_params["_x"]),
        "se": float(fit.bse["_x"]),
        "ci_low": float(ci[0]), "ci_high": float(ci[1]),
        "p": float(fit.pvalues["_x"]),
        "icc_conditional": var_g / (var_g + var_e),
        "icc_unconditional": icc_null,
        "var_random_intercept": var_g, "var_residual": var_e,
        "converged": bool(fit.converged),
    }


def sample_level_inference(df: pd.DataFrame, outcome: str, predictor: str,
                           group: str, n_perm=5000, n_boot=2000, seed=0) -> dict:
    """Aggregate per sample, then Spearman with permutation p and bootstrap CI."""
    agg = df.groupby(group)[[outcome, predictor]].mean()
    rho = float(agg[outcome].corr(agg[predictor], method="spearman"))
    rng = np.random.default_rng(seed)
    x = agg[predictor].to_numpy()
    y = agg[outcome].to_numpy()
    perm = np.array([
        pd.Series(y[rng.permutation(len(y))]).corr(pd.Series(x), method="spearman")
        for _ in range(n_perm)])
    p_perm = float((np.abs(perm) >= abs(rho)).mean())
    boots = np.array([
        pd.Series(y[ix]).corr(pd.Series(x[ix]), method="spearman")
        for ix in (rng.integers(0, len(y), len(y)) for _ in range(n_boot))])
    return {
        "n_samples": len(agg), "spearman": rho,
        "perm_p": p_perm, "boot_ci_low": float(np.quantile(boots, 0.025)),
        "boot_ci_high": float(np.quantile(boots, 0.975)),
        "null_sd": float(perm.std()),
    }


def lagged_time_analysis(df: pd.DataFrame, outcome: str, predictor: str,
                         time_col: str, time_order: dict) -> pd.DataFrame:
    """Contemporaneous and one-step cross-lag means over ordered time points."""
    order = sorted(time_order, key=lambda k: time_order[k])
    means = pd.DataFrame({
        "time": order,
        "t_index": [time_order[k] for k in order],
        predictor: [df.loc[df[time_col] == k, predictor].mean() for k in order],
        outcome: [df.loc[df[time_col] == k, outcome].mean() for k in order],
    })
    rows = [{"contrast": "contemporaneous",
             "value": means[predictor].corr(means[outcome])}]
    if len(means) >= 3:
        rows.append({
            "contrast": "cross-lag: predictor(t) vs outcome(t+1)",
            "value": means[predictor].iloc[:-1].corr(means[outcome].iloc[1:])})
        rows.append({
            "contrast": "reverse: outcome(t) vs predictor(t+1)",
            "value": means[outcome].iloc[:-1].corr(means[predictor].iloc[1:])})
    return pd.DataFrame(rows)


def iv_2sls(df: pd.DataFrame, outcome: str, treatment: str, instrument: str,
            covariates=None) -> dict:
    """Two-stage least squares with a first-stage weak-instrument F."""
    from statsmodels.sandbox.regression.gmm import IV2SLS
    d = df.copy()
    y = _z(d[outcome])
    t = _z(d[treatment])
    z = _z(d[instrument])
    n = len(y)
    exog = np.column_stack([np.ones(n), t])
    instr = np.column_stack([np.ones(n), z])
    if covariates:
        for c in covariates:
            exog = np.column_stack([exog, _z(d[c])])
            instr = np.column_stack([instr, _z(d[c])])
    res = IV2SLS(y, exog, instr).fit()
    # first stage: treatment on instruments
    fs = np.linalg.lstsq(instr, t, rcond=None)
    pred = instr @ fs[0]
    ss_res = float(((t - pred) ** 2).sum())
    ss_tot = float(((t - t.mean()) ** 2).sum())
    r2 = 1 - ss_res / ss_tot
    f_first = (r2 / (instr.shape[1] - 1)) / ((1 - r2) / (n - instr.shape[1]))
    return {
        "outcome": outcome, "treatment": treatment, "instrument": instrument,
        "iv_beta": float(res.params[1]), "iv_se": float(res.bse[1]),
        "iv_p": float(res.pvalues[1]), "ols_beta": float(
            np.linalg.lstsq(exog, y, rcond=None)[0][1]),
        "first_stage_F": float(f_first), "n": n,
    }


def permutation_null(df: pd.DataFrame, outcome: str, predictor: str,
                     group: str, n_perm=2000, seed=0) -> dict:
    """Within-group shuffled null for the cell-level Spearman association."""
    rng = np.random.default_rng(seed)
    obs = df[outcome].corr(df[predictor], method="spearman")
    d = df.copy()
    null = []
    for _ in range(n_perm):
        d["_s"] = d.groupby(group)[predictor].transform(
            lambda v: v.iloc[rng.permutation(len(v))].to_numpy())
        null.append(d[outcome].corr(d["_s"], method="spearman"))
    null = np.array(null)
    return {"observed": float(obs), "perm_p": float(
        (np.abs(null) >= abs(obs)).mean()), "null_sd": float(null.std()),
        "null_values": null}


def sensitivity_grid(df: pd.DataFrame, outcome: str, predictor: str,
                     settings: dict) -> pd.DataFrame:
    """Recompute Spearman under each named setting (subset / transform)."""
    rows = []
    for name, rule in settings.items():
        sub = rule(df)
        rows.append({"setting": name, "n_cells": len(sub),
                     "spearman": sub[outcome].corr(
                         sub[predictor], method="spearman")})
    return pd.DataFrame(rows)
