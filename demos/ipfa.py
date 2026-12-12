# -*- coding: utf-8 -*-
"""
IPFA - Identifiability-aware Partial Fate Allocation.
=====================================================
A disease-agnostic per-cell multi-fate allocator that, unlike a forced point
classifier, (1) builds the **structural sharp identified set** of each fate
probability with a linear program under explicit structural constraints, and
(2) **conformalizes the partial-identification box end-to-end** so it carries a
distribution-free, finite-sample coverage guarantee.

Notation (per cell i, K fates)
------------------------------
* L            : n x K latent liabilities (point anchor).
* p_hat        : n x K anchor probabilities = softmax(L).
* rho          : L1 mass budget by which p may deviate from p_hat; the size of
                 structural ambiguity (larger rho -> wider identified set).
* sharp box    : [lo_k, hi_k] = exact LP extrema of p_k over the feasible
                 structural polytope (the *sharp* bounds for that constraint set).

M5 conformal
------------
* labelled mode (gold-standard / known perturbation labels y): the nonconformity
  score is the distance of the one-hot truth to the sharp box, s = 1 - hi_y.
  A split-conformal quantile Q expands the box so that
      P( one-hot(y) in box ) >= 1 - alpha
  under exchangeability (group split for clustered cells).
* unlabelled mode: a width-calibrated consistency expansion is returned; it is
  explicitly *not* a truth-coverage guarantee (no labels exist).
"""
from __future__ import annotations
import numpy as np
import pandas as pd
from scipy.optimize import linprog

from .model import DEATH_MODES, softmax
from .conformal import group_split, _finite_quantile
from .intervene import DEFAULT_EXECUTION


# ============================================================ M3
def _cell_polytope(p_hat, rho, order_pairs, A_ub_extra=None, b_ub_extra=None):
    """Build the LP matrices for one cell over x = [p (K), u (K)]."""
    K = len(p_hat)
    A_eq = [[1.0] * K + [0.0] * K]
    b_eq = [1.0]
    A_ub, b_ub = [], []

    # L1 anchoring: |p_k - p_hat_k| <= u_k
    for k in range(K):
        row_lo = [0.0] * (2 * K)
        row_lo[k] = 1.0
        row_lo[K + k] = -1.0
        A_ub.append(row_lo)
        b_ub.append(float(p_hat[k]))

        row_hi = [0.0] * (2 * K)
        row_hi[k] = -1.0
        row_hi[K + k] = -1.0
        A_ub.append(row_hi)
        b_ub.append(float(-p_hat[k]))

    # total deviation budget: sum_k u_k <= rho
    row_budget = [0.0] * K + [1.0] * K
    A_ub.append(row_budget)
    b_ub.append(float(rho))

    # structural ordering: p_a >= p_b  ->  p_b - p_a <= 0
    for a, b in order_pairs:
        row = [0.0] * (2 * K)
        row[b] = 1.0
        row[a] = -1.0
        A_ub.append(row)
        b_ub.append(0.0)

    # extra structural constraints acting on p
    if A_ub_extra is not None:
        for row, rhs in zip(A_ub_extra, b_ub_extra):
            A_ub.append(list(row) + [0.0] * K)
            b_ub.append(float(rhs))

    bounds = [(0.0, 1.0)] * K + [(0.0, None)] * K
    return A_ub, b_ub, A_eq, b_eq, bounds


def _order_pairs(L_row, order_margin):
    """Return fate pairs (a, b) whose liability gap is statistically decisive."""
    pairs = []
    K = len(L_row)
    for a in range(K):
        for b in range(K):
            if a != b and L_row[a] - L_row[b] > order_margin:
                pairs.append((a, b))
    return pairs


def structural_sharp_set(L, rho=0.30, order_margin=0.5, enforce_order=True,
                         A_ub_extra=None, b_ub_extra=None):
    """
    M3: exact LP extrema of every fate probability over the structural polytope.

    Returns
    -------
    DataFrame with sharp_lo_/sharp_hi_/sharp_width_ and anchor P_ columns;
    diagnostics (feasibility, mean width, budget) are carried in ``attrs``.
    """
    L = np.asarray(L, float)
    n, K = L.shape
    P_hat = softmax(L)
    lo = np.zeros((n, K))
    hi = np.zeros((n, K))
    n_fail = 0

    for i in range(n):
        pairs = _order_pairs(L[i], order_margin) if enforce_order else []
        A_ub, b_ub, A_eq, b_eq, bounds = _cell_polytope(
            P_hat[i], rho, pairs, A_ub_extra, b_ub_extra)

        for k in range(K):
            c = [0.0] * (2 * K)
            c[k] = 1.0
            r_min = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq,
                            bounds=bounds, method="highs")
            c[k] = -1.0
            r_max = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq,
                            bounds=bounds, method="highs")
            if not (r_min.success and r_max.success):
                n_fail += 1
                lo[i, k] = max(0.0, P_hat[i, k] - rho)
                hi[i, k] = min(1.0, P_hat[i, k] + rho)
            else:
                lo[i, k] = r_min.x[k]
                hi[i, k] = r_max.x[k]

    lo = np.clip(lo, 0.0, 1.0)
    hi = np.clip(hi, 0.0, 1.0)

    out = pd.DataFrame()
    for j, m in enumerate(DEATH_MODES[:K]):
        out[f"P_{m}"] = P_hat[:, j]
        out[f"sharp_lo_{m}"] = lo[:, j]
        out[f"sharp_hi_{m}"] = hi[:, j]
        out[f"sharp_width_{m}"] = hi[:, j] - lo[:, j]

    out.attrs = {
        "rho": float(rho),
        "order_margin": float(order_margin),
        "n_lp_failures": int(n_fail),
        "mean_sharp_width": float((hi - lo).mean()),
        "max_sharp_width": float((hi - lo).max()),
        "anchor_nested": bool(np.all(lo <= P_hat + 1e-8) and
                              np.all(P_hat <= hi + 1e-8)),
    }
    return out


# ============================================================ M5
def conformalize_sharp(sharp, y=None, groups=None, alpha=0.1, calib_frac=0.5,
                       seed=0):
    """
    M5: end-to-end conformal calibration of the partial-identification box.

    With labels ``y`` it delivers a finite-sample truth-coverage guarantee.
    Without labels it returns a width-calibrated consistency expansion (no
    truth-coverage claim).
    """
    K = sum(1 for c in sharp.columns if c.startswith("sharp_lo_"))
    modes = list(DEATH_MODES[:K])
    lo = sharp[[f"sharp_lo_{m}" for m in modes]].to_numpy(float)
    hi = sharp[[f"sharp_hi_{m}" for m in modes]].to_numpy(float)
    n = len(sharp)

    if groups is None:
        groups = np.arange(n)
    cal_idx, test_idx = group_split(groups, calib_frac, seed)

    if y is not None:
        y = np.asarray(y, int)
        # nonconformity: distance of one-hot truth to the sharp box (= 1 - hi_y)
        s_cal = 1.0 - hi[cal_idx, y[cal_idx]]
        Q = _finite_quantile(s_cal, alpha)

        lo_e = np.clip(lo - Q, 0.0, 1.0)
        hi_e = np.clip(hi + Q, 0.0, 1.0)

        covered = np.zeros(len(test_idx), bool)
        for t, i in enumerate(test_idx):
            yi = y[i]
            in_box = hi_e[i, yi] >= 1.0 - 1e-9
            for k in range(K):
                if k != yi and lo_e[i, k] > 1e-9:
                    in_box = False
            covered[t] = in_box

        out = pd.DataFrame({"test_index": test_idx, "true_class": y[test_idx],
                            "conformal_Q": Q, "covered": covered,
                            "expanded_width": (hi_e[test_idx] -
                                               lo_e[test_idx]).max(axis=1)})
        out.attrs = {
            "mode": "labelled", "alpha": alpha, "target_coverage": 1 - alpha,
            "Q": float(Q), "n_calibration": len(cal_idx),
            "n_test": len(test_idx),
            "empirical_coverage": float(covered.mean()),
            "mean_expanded_width": float(
                (hi_e[test_idx] - lo_e[test_idx]).mean()),
        }
        return out, lo_e, hi_e

    # unlabelled: calibrate a consistent width expansion on box widths
    w_cal = (hi[cal_idx] - lo[cal_idx]).max(axis=1)
    Q = _finite_quantile(w_cal, alpha)
    lo_e = np.clip(lo - Q, 0.0, 1.0)
    hi_e = np.clip(hi + Q, 0.0, 1.0)
    out = pd.DataFrame({"test_index": test_idx, "conformal_Q": Q,
                        "expanded_width": (hi_e[test_idx] -
                                           lo_e[test_idx]).max(axis=1)})
    out.attrs = {
        "mode": "unlabelled", "alpha": alpha,
        "Q": float(Q), "n_calibration": len(cal_idx),
        "n_test": len(test_idx),
        "note": "width-calibrated consistency expansion; no truth-coverage "
                "guarantee without labels",
    }
    return out, lo_e, hi_e


# ============================================================ high-level
def ipfa_fit(L, y=None, groups=None, rho=0.30, alpha=0.1, order_margin=0.5,
             calib_frac=0.5, seed=0):
    """Run M2 anchor -> M3 sharp identified set -> M5 conformal calibration."""
    sharp = structural_sharp_set(L, rho=rho, order_margin=order_margin)
    conf, lo_e, hi_e = conformalize_sharp(
        sharp, y=y, groups=groups, alpha=alpha, calib_frac=calib_frac, seed=seed)
    return {"sharp": sharp, "conformal": conf,
            "lo_expanded": lo_e, "hi_expanded": hi_e}


# ============================================================ M4
def global_consistent_allocation(sharp, global_pi=None, tol=0.02):
    """
    M4: reconcile the per-cell sharp boxes into a globally mass-consistent
    allocation. Each cell stays a distribution inside its own sharp box while
    the population share of every fate is anchored to ``global_pi`` (default:
    the anchor mean); the LP minimises the total L1 adjustment from the anchor.

    Returns
    -------
    (P_global n x K, diagnostics dict).
    """
    K = sum(1 for c in sharp.columns if c.startswith("sharp_lo_"))
    modes = list(DEATH_MODES[:K])
    P_hat = sharp[[f"P_{m}" for m in modes]].to_numpy(float)
    lo = sharp[[f"sharp_lo_{m}" for m in modes]].to_numpy(float)
    hi = sharp[[f"sharp_hi_{m}" for m in modes]].to_numpy(float)
    n = len(sharp)
    if global_pi is None:
        global_pi = P_hat.mean(axis=0)
    global_pi = np.asarray(global_pi, float)

    nk = n * K
    # x = [p (nk, row-major i,k), u (nk)]
    A_eq, b_eq = [], []
    for i in range(n):
        row = np.zeros(2 * nk)
        for k in range(K):
            row[i * K + k] = 1.0
        A_eq.append(row)
        b_eq.append(1.0)

    A_ub, b_ub = [], []
    # L1 anchoring |p - p_hat| <= u
    for i in range(n):
        for k in range(K):
            p_idx, u_idx = i * K + k, nk + i * K + k
            r1 = np.zeros(2 * nk); r1[p_idx] = 1.0; r1[u_idx] = -1.0
            A_ub.append(r1); b_ub.append(float(P_hat[i, k]))
            r2 = np.zeros(2 * nk); r2[p_idx] = -1.0; r2[u_idx] = -1.0
            A_ub.append(r2); b_ub.append(float(-P_hat[i, k]))

    # global share consistency |mean_i p_ik - pi_k| <= tol
    for k in range(K):
        r_hi = np.zeros(2 * nk)
        r_lo = np.zeros(2 * nk)
        for i in range(n):
            r_hi[i * K + k] = 1.0 / n
            r_lo[i * K + k] = -1.0 / n
        A_ub.append(r_hi); b_ub.append(float(global_pi[k] + tol))
        A_ub.append(r_lo); b_ub.append(float(-global_pi[k] + tol))

    bounds = []
    for i in range(n):
        for k in range(K):
            bounds.append((float(lo[i, k]), float(hi[i, k])))
    for _ in range(nk):
        bounds.append((0.0, None))

    c = np.zeros(2 * nk)
    c[nk:] = 1.0
    r = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub),
                A_eq=np.array(A_eq), b_eq=np.array(b_eq),
                bounds=bounds, method="highs")
    if not r.success:
        raise RuntimeError(f"M4 global LP failed: {r.message}")

    P_global = r.x[:nk].reshape(n, K)
    diag = {
        "simplex_max_error": float(np.max(np.abs(P_global.sum(1) - 1.0))),
        "inside_box": bool(np.all(P_global >= lo - 1e-8) and
                           np.all(P_global <= hi + 1e-8)),
        "global_share_error": float(np.max(
            np.abs(P_global.mean(0) - global_pi))),
        "total_l1_adjustment": float(np.abs(P_global - P_hat).sum()),
        "mean_l1_adjustment_per_cell": float(np.abs(P_global - P_hat).sum(1).mean()),
    }
    return P_global, diag


# ============================================================ M6
def _identified_fraction(lo, hi):
    """Fraction of cells whose dominant fate is uniquely determined within the
    sharp box: the top fate's lower bound exceeds every other fate's upper bound."""
    n, K = lo.shape
    top = hi.argmax(axis=1)
    decisive = np.zeros(n, bool)
    for i in range(n):
        t = top[i]
        others = [hi[i, k] for k in range(K) if k != t]
        decisive[i] = lo[i, t] > max(others)
    return float(decisive.mean())


def minimal_identifying_experiment(L, execution_table=None, costs=None,
                                   rho=0.30, order_margin=0.5):
    """
    M6: value-of-information over candidate perturbations. For each intervention
    it recomputes the post-intervention sharp set and records the interval width,
    the fraction of cells whose fate becomes uniquely identified, and the cost.

    Returns
    -------
    (ranked DataFrame, recommendation dict).
    """
    L = np.asarray(L, float)
    n, K = L.shape
    if execution_table is None:
        execution_table = {"baseline": {d: 1.0 for d in DEATH_MODES[:K]}}
        execution_table.update(DEFAULT_EXECUTION)
    if costs is None:
        costs = {name: 1.0 for name in execution_table}

    rows = []
    for name, exec_ in execution_table.items():
        coef = np.array([float(exec_[d]) for d in DEATH_MODES[:K]])
        L_a = L * coef
        sharp_a = structural_sharp_set(L_a, rho=rho, order_margin=order_margin)
        lo_a = sharp_a[[f"sharp_lo_{m}" for m in DEATH_MODES[:K]]].to_numpy(float)
        hi_a = sharp_a[[f"sharp_hi_{m}" for m in DEATH_MODES[:K]]].to_numpy(float)
        width = float((hi_a - lo_a).mean())
        ident = _identified_fraction(lo_a, hi_a)
        cost = float(costs.get(name, 1.0))
        rows.append({"intervention": name, "mean_sharp_width": width,
                     "identified_fraction": ident, "cost": cost})

    tab = pd.DataFrame(rows)
    base = tab[tab["intervention"] == "baseline"]
    base_ident = float(base["identified_fraction"].iloc[0]) if len(base) else 0.0
    tab["identification_gain"] = tab["identified_fraction"] - base_ident
    tab["gain_per_cost"] = tab["identification_gain"] / tab["cost"].clip(lower=1e-9)
    tab = tab.sort_values("identified_fraction", ascending=False).reset_index(drop=True)

    # cheapest intervention attaining the highest achievable identification
    best_ident = tab["identified_fraction"].max()
    candidates = tab[tab["identified_fraction"] >= best_ident - 1e-9]
    rec_row = candidates.sort_values("cost").iloc[0]
    recommendation = {
        "intervention": rec_row["intervention"],
        "identified_fraction": float(rec_row["identified_fraction"]),
        "cost": float(rec_row["cost"]),
        "best_gain_per_cost": tab.sort_values("gain_per_cost",
                                              ascending=False).iloc[0]["intervention"],
    }
    return tab, recommendation
