# -*- coding: utf-8 -*-
"""
Falsification and specification testing for the IPFA structural assumptions.
============================================================================
The sharp identified set is only as credible as the structural assumptions that
define it (M3): the L1 anchor budget, the ordering/monotonicity restrictions and
the global-share constraints. Treating those as untestable is the natural
reviewer objection. This module does not assume they hold; it exposes tools to
criticise them:

  * ``permutation_structure_test`` - a finite-sample test that the fate structure
    in the data is stronger than expected when gene labels carry no information
    (within-library gene permutation preserving every margin);
  * ``constraint_diagnostics`` - LP failures, infeasible/degenerate boxes and
    anchor-nesting violations summarised per constraint family;
  * ``falsification_frontier`` - the smallest relaxation of the budget under
    which the model is no longer refuted at a target confidence (a Masten-Poirier
    style frontier), together with the budget-coverage curve;
  * ``sensitivity_surface`` - mean width and identified fraction over a grid of
    budget x ordering-margin values.

The exact sharp set is still produced by the HiGHS LP in ``ipfa.py``; this module
only calibrates and criticises the assumptions, it never replaces that inference.
"""
from __future__ import annotations
import numpy as np
import pandas as pd

from .model import DEATH_MODES
from .ipfa import structural_sharp_set, _identified_fraction


# ------------------------------------------------------------ internal helpers
def _anchor_liabilities(counts, signatures):
    from .signatures import score_signatures, cp10k_log1p
    from .model import DeathDecision
    log_expr = cp10k_log1p(counts)
    scored = score_signatures(log_expr, signatures).rename(columns={
        "cupro_score": "cuproptosis_score",
        "disulf_score": "disulfidptosis_score"})
    scored["LDAM_score"] = 0.0
    model = DeathDecision()
    model.fit(scored)
    return model.liabilities()


def _decisiveness(L):
    """Mean confidence of the anchor: average (max_k p_k - 1/K)."""
    p = _softmax(L)
    n, K = p.shape
    return float((p.max(axis=1) - 1.0 / K).mean())


def _softmax(L):
    from .model import softmax
    return softmax(np.asarray(L, float))


# ------------------------------------------------------------ (1) permutation test
def permutation_structure_test(counts: pd.DataFrame, signatures=None,
                               n_perm: int = 200, seed: int = 0):
    """
    Finite-sample test that the fate structure is non-random.

    The test statistic is the mean anchor decisiveness (max anchor probability
    minus the uniform level 1/K). Under the null, gene labels carry no fate
    information: within each cell the gene counts are permuted (library size and
    every gene's marginal count are preserved) and the anchor is refit. The
    returned p-value is the fraction of null replicates at least as decisive as
    the observed data.

    Returns
    -------
    dict with observed statistic, null mean, one-sided permutation p-value and
    the null distribution.
    """
    from .signatures import DEFAULT_SIGNATURES
    signatures = signatures or DEFAULT_SIGNATURES
    rng = np.random.default_rng(seed)
    X = counts.to_numpy(float)
    n, G = X.shape

    L_obs = _anchor_liabilities(counts, signatures)
    s_obs = _decisiveness(L_obs)

    null_stats = np.zeros(n_perm)
    for b in range(n_perm):
        perm = np.empty_like(X)
        for i in range(n):
            perm[i] = X[i, rng.permutation(G)]
        pdf = pd.DataFrame(perm, index=counts.index, columns=counts.columns)
        null_stats[b] = _decisiveness(_anchor_liabilities(pdf, signatures))

    p_value = float((1.0 + np.sum(null_stats >= s_obs)) / (n_perm + 1.0))
    return {
        "statistic": "mean anchor decisiveness",
        "observed": s_obs,
        "null_mean": float(null_stats.mean()),
        "p_value": p_value,
        "n_perm": n_perm,
        "null_distribution": null_stats,
        "interpretation": "small p: fate structure is stronger than random "
                          "gene-label permutation",
    }


# ------------------------------------------------------------ (2) constraint diagnostics
def constraint_diagnostics(L, rho: float = 0.30, order_margin: float = 0.5):
    """Aggregate per-constraint-family health indicators for one sharp fit."""
    sharp = structural_sharp_set(np.asarray(L, float), rho=rho,
                                order_margin=order_margin)
    n, K = np.asarray(L).shape
    lo = sharp[[f"sharp_lo_{m}" for m in DEATH_MODES[:K]]].to_numpy(float)
    hi = sharp[[f"sharp_hi_{m}" for m in DEATH_MODES[:K]]].to_numpy(float)
    width = hi - lo

    return {
        "n_cells": int(n),
        "n_fates": int(K),
        "n_lp_failures": int(sharp.attrs["n_lp_failures"]),
        "anchor_nested": bool(sharp.attrs["anchor_nested"]),
        "mean_sharp_width": float(width.mean()),
        "fraction_degenerate_point": float(np.mean(width <= 1e-8)),
        "fraction_full_width": float(np.mean(width >= 1.0 - 1e-8)),
        "identified_fraction": _identified_fraction(lo, hi),
        "simplex_respected": bool(np.all(lo >= -1e-8) and np.all(hi <= 1 + 1e-8)),
    }


# ------------------------------------------------------------ (3) falsification frontier
def falsification_frontier(L, L_boot=None, rho_grid=None,
                           confidence: float = 0.9):
    """
    Smallest budget under which the anchor is no longer refuted.

    For each candidate budget on ``rho_grid`` the fraction of bootstrap anchor
    replicates that lie inside the L1 ball (coverage) is measured. The frontier
    is the first budget attaining ``confidence``; below it the model is refuted
    by the measured anchor uncertainty. When ``L_boot`` is None a deterministic
    single-budget summary is returned without resampling.
    """
    L = np.asarray(L, float)
    if rho_grid is None:
        rho_grid = np.round(np.linspace(0.0, 1.0, 21), 3)

    if L_boot is None:
        return {"rho_star": None, "frontier": pd.DataFrame({"rho": rho_grid}),
                "note": "pass bootstrap liabilities L_boot to locate rho_star"}

    from .model import softmax
    L_boot = np.asarray(L_boot, float)
    p_hat = softmax(L)
    p_boot = softmax(L_boot.reshape(-1, L.shape[1])).reshape(
        L_boot.shape[0], L.shape[0], L.shape[1])
    l1 = np.abs(p_boot - p_hat[None]).sum(axis=2)          # (B, n)
    pooled = l1.reshape(-1)

    rows = []
    rho_star = None
    for rho in rho_grid:
        coverage = float(np.mean(pooled <= rho + 1e-9))
        rows.append({"rho": float(rho), "anchor_coverage": coverage})
        if rho_star is None and coverage >= confidence:
            rho_star = float(rho)
    frontier = pd.DataFrame(rows)
    return {"rho_star": rho_star, "confidence": confidence,
            "frontier": frontier}


# ------------------------------------------------------------ (4) sensitivity surface
def sensitivity_surface(L, rho_grid=None, margin_grid=None):
    """Mean width and identified fraction across a budget x margin grid."""
    L = np.asarray(L, float)
    if rho_grid is None:
        rho_grid = (0.1, 0.2, 0.3, 0.5, 0.7)
    if margin_grid is None:
        margin_grid = (0.25, 0.5, 1.0)

    rows = []
    for rho in rho_grid:
        for margin in margin_grid:
            d = constraint_diagnostics(L, rho=rho, order_margin=margin)
            rows.append({"rho": rho, "order_margin": margin,
                         "mean_sharp_width": d["mean_sharp_width"],
                         "identified_fraction": d["identified_fraction"]})
    return pd.DataFrame(rows)


# ------------------------------------------------------------ one-call report
def specification_report(counts: pd.DataFrame, signatures=None,
                         n_perm: int = 200, rho: float = 0.30,
                         order_margin: float = 0.5, seed: int = 0):
    """Run the full model-criticism workflow and return a compact summary."""
    from .signatures import DEFAULT_SIGNATURES
    signatures = signatures or DEFAULT_SIGNATURES
    L = _anchor_liabilities(counts, signatures)
    perm = permutation_structure_test(counts, signatures, n_perm=n_perm,
                                     seed=seed)
    diag = constraint_diagnostics(L, rho=rho, order_margin=order_margin)
    return {
        "permutation_p_value": perm["p_value"],
        "structure_observed": perm["observed"],
        "structure_null_mean": perm["null_mean"],
        "constraint_diagnostics": diag,
        "verdict": ("structure supported, check diagnostics"
                    if perm["p_value"] < 0.05 else
                    "fate structure not distinguishable from permutation null"),
    }
