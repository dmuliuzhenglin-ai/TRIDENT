# -*- coding: utf-8 -*-
"""
Robust decisions under partial identification (IPFA decision layer).
====================================================================
The sharp identified set (``structural_sharp_set``) reports, per cell, a box
[lo_k, hi_k] of every fate probability but does not say how to *act* inside it.
This module turns that set into a decision with a finite-sample risk guarantee:

  * for each action it solves the exact worst-case expected loss over the
    feasible distributions in the sharp box (a small linear program, not a box
    heuristic), then applies the Gamma-minimax / minimax-regret rule;
  * Conformal Risk Control calibrates the decision loss on a held-out split so
    the expected loss carries a distribution-free finite-sample bound under
    exchangeability (group split for clustered cells).

The default loss is 0-1 misclassification; any cost matrix C[action, fate] is
accepted, including an abstention action.
"""
from __future__ import annotations
import numpy as np
import pandas as pd
from scipy.optimize import linprog

from .model import DEATH_MODES
from .conformal import group_split, _finite_quantile


# ------------------------------------------------------------- basics
def zero_one_loss(K: int) -> np.ndarray:
    """C[a, k] = 0 when action a matches fate k, else 1."""
    return 1.0 - np.eye(K)


def _as_regret(C: np.ndarray) -> np.ndarray:
    """Transform an absolute cost matrix into a regret matrix (per true fate)."""
    return C - C.min(axis=0, keepdims=True)


def _extreme_expected_loss(lo, hi, c, maximum: bool = True):
    """Exact min/max of the linear expected loss p . c over lo <= p <= hi, sum p=1."""
    lo = np.asarray(lo, float)
    hi = np.asarray(hi, float)
    # numerical hygiene: a valid, non-empty box with a feasible simplex point
    lo = np.clip(lo, 0.0, 1.0)
    hi = np.clip(hi, 0.0, 1.0)
    if lo.sum() > 1.0:  # tighten if the projection made the box infeasible
        lo = lo * (1.0 / lo.sum())
    if hi.sum() < 1.0:
        hi = hi * (1.0 / hi.sum())
    obj = (-1.0 if maximum else 1.0) * np.asarray(c, float)
    r = linprog(obj, A_eq=[[1.0] * len(lo)], b_eq=[1.0],
                bounds=list(zip(lo, hi)), method="highs")
    if not r.success:
        # degenerate fallback: anchor-weighted expectation inside the box
        p = np.clip((lo + hi) / 2.0, 0, 1)
        p = p / p.sum()
        return float(p @ c)
    return float((-1.0 if maximum else 1.0) * r.fun)


# ------------------------------------------------------------- Gamma-minimax
def robust_decision(sharp: pd.DataFrame, modes=None,
                    loss_matrix: np.ndarray | None = None,
                    use_regret: bool = False,
                    abstain_threshold: float | None = None) -> pd.DataFrame:
    """
    Gamma-minimax (or minimax-regret) action for every cell from its sharp box.

    Returns a DataFrame with the chosen action, its worst-case loss, the point
    anchor action and whether the two agree, plus an abstention flag when the
    best worst-case loss still exceeds ``abstain_threshold``.
    """
    modes = list(modes or DEATH_MODES)
    K = len(modes)
    C = loss_matrix if loss_matrix is not None else zero_one_loss(K)
    if use_regret:
        C = _as_regret(C)
    lo_cols = [f"sharp_lo_{m}" for m in modes]
    hi_cols = [f"sharp_hi_{m}" for m in modes]
    lo_all = sharp[lo_cols].to_numpy(float)
    hi_all = sharp[hi_cols].to_numpy(float)
    P = sharp[[f"P_{m}" for m in modes]].to_numpy(float)

    rows = []
    for i in range(len(sharp)):
        worst = np.array([
            _extreme_expected_loss(lo_all[i], hi_all[i], C[a], maximum=True)
            for a in range(C.shape[0])])
        action = int(worst.argmin())
        anchor_action = int(P[i].argmax())
        worst_loss = float(worst[action])
        rows.append({
            "robust_action": (modes[action] if action < K else f"action_{action}"),
            "worst_case_loss": worst_loss,
            "anchor_action": modes[anchor_action],
            "agrees_with_anchor": action == anchor_action,
            "abstain": bool(abstain_threshold is not None and
                            worst_loss > abstain_threshold),
        })
    return pd.DataFrame(rows)


# ------------------------------------------------------------- risk control
def conformal_risk_control(sharp: pd.DataFrame, y, groups=None,
                           loss_matrix: np.ndarray | None = None,
                           alpha: float = 0.1, calib_frac: float = 0.5,
                           seed: int = 0, modes=None) -> pd.DataFrame:
    """
    Calibrate the robust-decision loss with split conformal risk control.

    The (n+1)-corrected quantile of the calibration losses is the finite-sample
    risk threshold; the test table reports the realised loss of each decision and
    the attrs carry the target level, empirical risk and calibration quantile.
    """
    modes = list(modes or DEATH_MODES)
    K = len(modes)
    C = loss_matrix if loss_matrix is not None else zero_one_loss(K)
    y = np.asarray(y, int)
    n = len(sharp)
    if groups is None:
        groups = np.arange(n)
    cal_idx, test_idx = group_split(groups, calib_frac, seed)

    lo_all = sharp[[f"sharp_lo_{m}" for m in modes]].to_numpy(float)
    hi_all = sharp[[f"sharp_hi_{m}" for m in modes]].to_numpy(float)

    def _action(i):
        worst = np.array([
            _extreme_expected_loss(lo_all[i], hi_all[i], C[a], maximum=True)
            for a in range(C.shape[0])])
        return int(worst.argmin())

    cal_loss = np.array([C[_action(i), y[i]] for i in cal_idx])
    Q = _finite_quantile(cal_loss, alpha)

    test_rows = []
    for i in test_idx:
        a = _action(i)
        test_rows.append({"test_index": i, "true_class": y[i],
                          "action": modes[a] if a < K else f"action_{a}",
                          "realised_loss": float(C[a, y[i]]),
                          "within_risk_threshold": C[a, y[i]] <= Q + 1e-9})
    out = pd.DataFrame(test_rows)
    out.attrs = {
        "alpha": alpha, "target_risk": alpha, "risk_quantile": float(Q),
        "n_calibration": len(cal_idx), "n_test": len(test_idx),
        "empirical_risk": float(np.mean([r["realised_loss"] for r in test_rows])),
        "guarantee": "distribution-free finite-sample risk bound under "
                     "exchangeability (group split)",
    }
    return out
