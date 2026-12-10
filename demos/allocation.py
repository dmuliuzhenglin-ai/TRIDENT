# -*- coding: utf-8 -*-
"""
Constrained death-mode allocation (WP6, contribution A).
=========================================================
The baseline model converts liabilities to a choice distribution with an
*unconstrained* softmax. This module turns the mechanistic biochemical
conditions into explicit feasibility constraints and solves a formal, convex
maximum-entropy allocation problem:

    minimise_p   - sum_j p_j L_j  +  sum_j p_j log p_j        (free energy)
    subject to   sum_j p_j = 1,  p_j >= 0,
                 p_j = 0  for every biochemically infeasible mode j.

The KKT solution is a feasibility-masked softmax. A numerical SLSQP solve is
provided and checked against the analytic solution, so the optimisation
formulation is verified rather than asserted. A continuous soft-gating variant
(feasibility weights) is also supplied.
"""
from __future__ import annotations
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from .model import DEATH_MODES, sigmoid, softmax


# ------------------------------------------------------------ gates
def biochemical_gates(Z: dict, hard_quantile: float = 0.25) -> np.ndarray:
    """
    Derive a per-cell hard feasibility mask (n_cells x 3).

    Parameters
    ----------
    Z : dict of standardised mechanistic axes (each an n-vector). Recognised
        keys: tca, lipoyl, gsh, ppp, cupro_g, disulf_g, FR, ldam. Flux axes may
        be absent (score-only / mouse cohort); the function degrades gracefully.
    hard_quantile : an axis below this empirical quantile is treated as
        "insufficient" for the mechanisms that require it.

    Returns
    -------
    boolean array, columns ordered cupro / disulf / ferro.
    """
    n = len(next(iter(Z.values())))

    def has(k):
        return k in Z and np.asarray(Z[k]).size == n

    def thr(k):
        return np.nanquantile(np.asarray(Z[k], float), hard_quantile)

    # cuproptosis needs an active TCA / lipoylation machinery
    if has("tca") and has("lipoyl"):
        g_cupro = (Z["tca"] >= thr("tca")) | (Z["lipoyl"] >= thr("lipoyl"))
    else:
        g_cupro = Z["cupro_g"] >= thr("cupro_g") if has("cupro_g") else np.ones(n, bool)

    # disulfidptosis needs the disulf programme with inadequate PPP/Glucose buffer
    if has("ppp") and has("disulf_g"):
        g_disulf = (Z["disulf_g"] >= thr("disulf_g")) & (Z["ppp"] < thr("ppp"))
    else:
        g_disulf = Z["disulf_g"] >= thr("disulf_g") if has("disulf_g") else np.ones(n, bool)

    # ferroptosis execution requires weak defence (low FR / low GSH)
    if has("gsh") and has("FR"):
        g_ferro = (Z["FR"] < thr("FR")) | (Z["gsh"] < thr("gsh"))
    elif has("FR"):
        g_ferro = Z["FR"] < thr("FR")
    else:
        g_ferro = np.ones(n, bool)

    G = np.column_stack([np.asarray(g_cupro, bool),
                         np.asarray(g_disulf, bool),
                         np.asarray(g_ferro, bool)])
    # the feasible set must never be empty: keep the most feasible mode
    empty = ~G.any(axis=1)
    if empty.any():
        for i in np.where(empty)[0]:
            G[i, 0] = True
    return G


def soft_feasibility(Z: dict) -> np.ndarray:
    """Continuous feasibility weights in [0,1] (n_cells x 3)."""
    n = len(next(iter(Z.values())))

    def get(k, default=0.0):
        return np.asarray(Z[k], float) if k in Z else np.full(n, default)

    cupro_part = 0.5 * (sigmoid(get("tca")) + sigmoid(get("lipoyl", get("cupro_g"))))
    w_cupro = np.clip(cupro_part, 0, 1)
    w_disulf = np.clip(sigmoid(get("disulf_g")) * (1.0 - 0.5 * sigmoid(get("ppp"))), 0, 1)
    w_ferro = np.clip((1.0 - sigmoid(get("FR"))) * (1.0 - 0.5 * sigmoid(get("gsh"))), 0, 1)
    W = np.column_stack([w_cupro, w_disulf, w_ferro])
    return np.maximum(W, 1e-6)


# ------------------------------------------------------------ solvers
def _free_energy(p, L):
    p = np.clip(p, 1e-12, 1.0)
    return -np.dot(p, L) + np.dot(p, np.log(p))


def masked_softmax(L: np.ndarray, G: np.ndarray) -> np.ndarray:
    """Analytic KKT solution: softmax restricted to the feasible set."""
    Lm = np.where(G, np.asarray(L, float), -np.inf)
    e = np.exp(Lm - np.nanmax(Lm, axis=1, keepdims=True))
    e = np.where(G, e, 0.0)
    return e / e.sum(axis=1, keepdims=True)


def _slsqp_cell(L, G):
    """Numerical convex solve for one cell (used to verify the analytic KKT)."""
    feasible = np.where(G)[0]
    Lf, k = L[feasible], len(feasible)
    p0 = np.full(k, 1.0 / k)
    cons = ({"type": "eq", "fun": lambda p: np.sum(p) - 1.0},)
    bnds = [(0.0, 1.0)] * k
    r = minimize(_free_energy, p0, args=(Lf,), method="SLSQP",
                 bounds=bnds, constraints=cons,
                 options={"ftol": 1e-10, "maxiter": 200})
    p = np.zeros(len(L))
    p[feasible] = np.clip(r.x, 0, 1)
    return p / p.sum()


def constrained_allocation(L: np.ndarray, Z: dict,
                           hard_quantile: float = 0.25,
                           verify: bool = True) -> pd.DataFrame:
    """
    Solve the constrained maximum-entropy allocation for every cell.

    Returns
    -------
    DataFrame with constrained probabilities P_const_*, the dominant mode,
    feasibility flags and, when ``verify`` is True, the maximum analytic-vs-SLSQP
    absolute discrepancy.
    """
    L = np.asarray(L, float)
    G = biochemical_gates(Z, hard_quantile)
    P = masked_softmax(L, G)

    max_err = 0.0
    if verify:
        idx = np.linspace(0, len(L) - 1, num=min(40, len(L)), dtype=int)
        for i in idx:
            Pn = _slsqp_cell(L[i], G[i])
            max_err = max(max_err, np.max(np.abs(Pn - P[i])))

    out = pd.DataFrame()
    for j, d in enumerate(DEATH_MODES):
        out[f"P_const_{d}"] = P[:, j]
        out[f"feasible_{d}"] = G[:, j]
    out["dominant_const"] = [DEATH_MODES[i] for i in P.argmax(1)]
    out["n_feasible"] = G.sum(1)
    out.attrs["max_slsqp_discrepancy"] = float(max_err)
    return out


def soft_allocation(L: np.ndarray, Z: dict) -> np.ndarray:
    """Continuous soft-gated allocation: p_j proportional to exp(L_j) * weight_j."""
    W = soft_feasibility(Z)
    logits = np.asarray(L, float) + np.log(W)
    return softmax(logits)


def compare_with_unconstrained(L: np.ndarray, Z: dict) -> pd.DataFrame:
    """Audit table: constrained vs unconstrained softmax (KL, gate exclusions)."""
    G = biochemical_gates(Z)
    Pc, Pu = masked_softmax(L, G), softmax(L)
    kl = np.sum(Pc * np.log(np.clip(Pc, 1e-12, 1) / np.clip(Pu, 1e-12, 1)), axis=1)
    rows = []
    for j, d in enumerate(DEATH_MODES):
        rows.append({
            "death_mode": d,
            "pct_gated_infeasible": 100 * (1 - G[:, j]).mean(),
            "mean_P_unconstrained": Pu[:, j].mean(),
            "mean_P_constrained": Pc[:, j].mean(),
            "pct_dominant_unconstrained": 100 * (Pu.argmax(1) == j).mean(),
            "pct_dominant_constrained": 100 * (Pc.argmax(1) == j).mean(),
        })
    out = pd.DataFrame(rows)
    out.attrs["mean_kl_divergence"] = float(kl.mean())
    out.attrs["max_slsqp_discrepancy"] = constrained_allocation(L, Z).attrs[
        "max_slsqp_discrepancy"]
    return out
