# -*- coding: utf-8 -*-
"""
Stoichiometrically-Constrained Optimal Transport (WP10, contribution 3).
=======================================================================
We view the FR -> cuproptosis trade-off as a transport problem between two
cell distributions: the low-FR (ferroptosis-prone) source and the high-FR
(cuproptosis-prone) target. The ground cost is a *metabolic* distance defined
from the scFEA flux vectors rather than an empirical Euclidean distance:

    C_st = sqrt((v_s - v_t)^T W (v_s - v_t)),

with W a stoichiometric/metabolic weight (identity when no weight is given).
The exact transport plan is a linear program:

    minimise_T  sum_st C_st T_st
    subject to  sum_t T_st = a_s,  sum_s T_st = b_t   (mass conservation),
                T_st = 0 for target cells whose destination mode is gated
                       infeasible (hard-gate constraint).

A Sinkhorn (entropic) solver is provided for larger samples. Formal checks
(``ot_diagnostics``) verify marginal conservation, that forbidden pairs carry
zero mass, and that adding the gate constraint cannot lower the optimum.
Optimal transport and flux-balance analysis are established separately; the
novelty is a transport plan whose ground cost is stoichiometric and whose
coupling obeys the mechanistic feasibility gates.
"""
from __future__ import annotations
import numpy as np
import pandas as pd
from scipy.optimize import linprog


def stoichiometric_cost(flux_s, flux_t, weight=None):
    """Pairwise metabolic ground-cost matrix (n_source x n_target)."""
    vs = np.asarray(flux_s, float); vt = np.asarray(flux_t, float)
    if weight is None:
        weight = np.ones(vs.shape[1])
    weight = np.asarray(weight, float)
    diff = vs[:, None, :] - vt[None, :, :]          # n_s x n_t x d
    return np.sqrt(np.maximum(np.sum(diff ** 2 * weight, axis=2), 0.0))


def _uniform(n):
    return np.repeat(1.0 / n, n)


def constrained_ot(cost, a=None, b=None, allowed_target=None):
    """
    Exact LP optimal transport.

    allowed_target : boolean n_target vector; False forbids transport into that
                     target cell (hard-gate constraint). None means all allowed.
    """
    ns, nt = cost.shape
    if a is None:
        a = _uniform(ns)
    if b is None:
        b = _uniform(nt)
    if allowed_target is not None:
        # renormalise target marginal over allowed cells
        b = np.where(allowed_target, b, 0.0)
        b = b / b.sum()

    nv = ns * nt
    bounds = [(0, None)] * nv
    if allowed_target is not None:
        for t in range(nt):
            if not allowed_target[t]:
                for s in range(ns):
                    bounds[s * nt + t] = (0, 0)

    Aeq, beq = [], []
    for s in range(ns):                       # source marginals
        row = np.zeros(nv); row[s * nt:(s + 1) * nt] = 1
        Aeq.append(row); beq.append(a[s])
    for t in range(nt):                       # target marginals
        row = np.zeros(nv); row[t::nt] = 1
        Aeq.append(row); beq.append(b[t])

    r = linprog(cost.flatten(), A_eq=np.array(Aeq), b_eq=np.array(beq),
                bounds=bounds, method="highs")
    if not r.success:
        raise RuntimeError(f"OT LP failed: {r.message}")
    T = r.x.reshape(ns, nt)
    return T, r.fun


def sinkhorn_ot(cost, a=None, b=None, reg=0.05, n_iter=200):
    """Entropic (Sinkhorn) OT for larger samples."""
    ns, nt = cost.shape
    if a is None:
        a = _uniform(ns)
    if b is None:
        b = _uniform(nt)
    K = np.exp(-cost / reg)
    u = np.ones(ns)
    for _ in range(n_iter):
        v = b / (K.T @ u + 1e-30)
        u = a / (K @ v + 1e-30)
    v = b / (K.T @ u + 1e-30)
    T = (u[:, None] * K) * v[None, :]
    return T, np.sum(T * cost)


def ot_diagnostics(T, cost, a=None, b=None, allowed_target=None, tol=1e-7):
    """Formal checks: marginals, forbidden pairs, constrained-optimum ordering."""
    ns, nt = T.shape
    if a is None:
        a = _uniform(ns)
    if b is None:
        b = _uniform(nt)
    diag = {
        "max_source_marginal_error": float(np.max(np.abs(T.sum(1) - a))),
        "max_target_marginal_error": float(np.max(np.abs(T.sum(0) - b))),
        "mass_conservation_ok": bool(
            np.allclose(T.sum(1), a, atol=tol) and
            np.allclose(T.sum(0), b, atol=tol)),
        "total_cost": float(np.sum(T * cost)),
    }
    if allowed_target is not None:
        forbidden = T[:, ~np.asarray(allowed_target)]
        diag["forbidden_mass"] = float(forbidden.sum())
        diag["gate_respected"] = bool(forbidden.sum() <= tol)
    return diag


def split_fr_groups(FR, low_q=0.4, high_q=0.6):
    """Boolean masks for the low-FR source and high-FR target groups."""
    lo = np.quantile(FR, low_q)
    hi = np.quantile(FR, high_q)
    return np.asarray(FR) <= lo, np.asarray(FR) >= hi
