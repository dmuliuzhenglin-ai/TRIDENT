# -*- coding: utf-8 -*-
"""
Random-Set Partial-Identification Allocation (WP10, contribution 1).
====================================================================
The WP6 hard gate treats each cell's feasible set as a *known, deterministic*
subset of death modes. The gate threshold is itself estimated from noisy
metabolic axes, so the feasible set is better treated as a **random set**.

For Monte Carlo draw d we draw a feasible set F_i^d from the per-mode inclusion
probabilities and compute a feasibility-masked softmax allocation p_i^d over
F_i^d. Averaging over draws gives the pignistic (point) probability; the support
of the draw distribution gives partial-identification bounds:

    bel_j   = min_d p_i^d_j                   (support lower / belief)
    plaus_j = max_d p_i^d_j                   (support upper / plausibility)
    pign_j  = mean_d p_i^d_j                  (point, sums to 1)
    incl_j  = P_d(j in F_i^d)                 (support inclusion probability)

Support (min/max) bounds are used rather than central quantiles so that the
pignistic point is always nested and the bounds describe which values are
possible, the defining meaning of partial identification; the bounds are Monte
Carlo estimates of the analytic support.

Formal properties (checked by ``random_set_diagnostics``):
  (P1) nesting: bel <= pign <= plaus, and the hard-gate plug-in estimate lies
       inside the interval;
  (P2) collapse: when inclusion probabilities are 0/1 (certain gate) the
       interval width is 0 and pignistic equals the masked softmax;
  (P3) coherence: pignistic rows sum to 1 and every realised feasible set is
       non-empty.
The underlying random-set / belief-function theory goes back to Dempster (1967)
and the imprecise-probability literature; the novel estimator here is the
mechanistic-gate-driven random feasible set propagated through the constrained
death-mode allocation, not a new theory of probability.
"""
from __future__ import annotations
import numpy as np
import pandas as pd
from .model import DEATH_MODES
from .allocation import masked_softmax


def _draw_feasible(inclusion, rng):
    """Independently draw inclusion per mode; guarantee a non-empty set."""
    G = (rng.random(inclusion.shape) < inclusion)
    empty = ~G.any(axis=1)
    if empty.any():
        # keep the mode with the largest inclusion probability
        G[empty, inclusion[empty].argmax(axis=1)] = True
    return G


def random_set_allocation(L, inclusion, n_draw=500, alpha=0.05, seed=0,
                          plug_in=None):
    """
    Parameters
    ----------
    L : n_cells x 3 liabilities.
    inclusion : n_cells x 3 array, probability that each mode is feasible.
    n_draw : Monte Carlo draws of the feasible set.
    alpha : two-sided tail probability for the partial-ID interval.
    plug_in : optional hard-gate point allocation (n x 3) for the nesting check.

    Returns
    -------
    DataFrame with bel/plaus/pign/incl/width columns per mode; ``attrs`` carries
    the full Monte Carlo tensor and the formal-property diagnostics.
    """
    L = np.asarray(L, float)
    inclusion = np.clip(np.asarray(inclusion, float), 1e-6, 1 - 1e-6)
    n, k = L.shape
    rng = np.random.default_rng(seed)
    draws = np.zeros((n_draw, n, k))
    for d in range(n_draw):
        G = _draw_feasible(inclusion, rng)
        draws[d] = masked_softmax(L, G)

    lo = draws.min(axis=0)
    hi = draws.max(axis=0)
    pign = draws.mean(axis=0)
    width = hi - lo

    out = pd.DataFrame()
    for j, m in enumerate(DEATH_MODES):
        out[f"bel_{m}"] = lo[:, j]
        out[f"plaus_{m}"] = hi[:, j]
        out[f"pign_{m}"] = pign[:, j]
        out[f"incl_{m}"] = inclusion[:, j]
        out[f"width_{m}"] = width[:, j]
    out.attrs["draws"] = draws
    out.attrs["diagnostics"] = random_set_diagnostics(
        draws, lo, hi, pign, inclusion, plug_in)
    return out


def random_set_diagnostics(draws, lo, hi, pign, inclusion, plug_in=None,
                           tol=1e-8):
    """Return formal-property checks (P1 nesting, P2/P3 coherence) plus
    practical gate-sharpness and 90% Monte Carlo band summaries."""
    diag = {}
    # P1a support nesting bel <= pign <= plaus (always true for min/mean/max)
    diag["nesting_ok"] = bool(np.all(lo - tol <= pign) and
                              np.all(pign <= hi + tol))
    # P1b hard-gate plug-in point lies inside the support (when supplied)
    if plug_in is not None:
        diag["plugin_inside"] = bool(np.all(plug_in >= lo - 1e-3) and
                                     np.all(plug_in <= hi + 1e-3))
    # P3a pignistic rows sum to 1
    diag["pignistic_sums_to_one"] = bool(
        np.allclose(pign.sum(1), 1.0, atol=1e-8))
    # P3b every draw is a valid distribution (non-negative, sums to 1)
    diag["draws_valid"] = bool(np.all(draws >= -tol) and
                               np.allclose(draws.sum(2), 1.0, atol=1e-8))
    # support (partial-ID) width: deliberately pessimistic
    diag["mean_support_width"] = float((hi - lo).mean())
    # practical 90% Monte Carlo band (sampling band, not the support)
    band = (np.quantile(draws, 0.95, axis=0) -
            np.quantile(draws, 0.05, axis=0))
    diag["mean_90pct_band_width"] = float(band.mean())
    # fraction of (cell, mode) gates that are decisive rather than boundary
    sharp = (inclusion <= 0.05) | (inclusion >= 0.95)
    diag["pct_sharp_gate"] = float(100 * sharp.mean())
    return diag


def collapse_check(L, certain_gate):
    """P2: with a certain (0/1) gate the interval collapses to the point."""
    inclusion = np.where(certain_gate, 1.0, 0.0)
    res = random_set_allocation(L, inclusion, n_draw=100, seed=1)
    point = masked_softmax(L, certain_gate)
    return {
        "max_interval_width": float(
            np.max([res[f"width_{m}"] for m in DEATH_MODES])),
        "matches_masked_softmax": bool(
            np.allclose(point,
                        np.column_stack([res[f"pign_{m}"]
                                        for m in DEATH_MODES]), atol=1e-8)),
    }


def gate_inclusion_disulf(g, tau, scale):
    """Soft logistic inclusion probability for the disulfidptosis mode."""
    eta = np.clip((np.asarray(g, float) - tau) / scale, -30, 30)
    return np.clip(1.0 / (1.0 + np.exp(-eta)), 0.01, 0.99)


def _sig(x):
    return 1.0 / (1.0 + np.exp(-np.clip(x, -30, 30)))


def smooth_gate_inclusion(Z, hard_quantile=0.25, bandwidth=0.35):
    """
    Smooth counterpart of ``allocation.biochemical_gates``.

    Each hard threshold test is replaced by a logistic *centered at the same
    quantile threshold*, so cells far from the threshold get inclusion near
    0/1 (sharp) and only boundary cells stay near 0.5 (genuinely uncertain).
    Returns n x 3 inclusion probabilities (cupro/disulf/ferro).
    """
    n = len(next(iter(Z.values())))

    def has(k):
        return k in Z and np.asarray(Z[k]).size == n

    def thr(k):
        return np.nanquantile(np.asarray(Z[k], float), hard_quantile)

    if has("tca") and has("lipoyl"):
        q_cupro = np.maximum(_sig((Z["tca"] - thr("tca")) / bandwidth),
                             _sig((Z["lipoyl"] - thr("lipoyl")) / bandwidth))
    elif has("cupro_g"):
        q_cupro = _sig((Z["cupro_g"] - thr("cupro_g")) / bandwidth)
    else:
        q_cupro = np.ones(n)

    if has("ppp") and has("disulf_g"):
        q_disulf = (_sig((Z["disulf_g"] - thr("disulf_g")) / bandwidth) *
                    _sig((thr("ppp") - Z["ppp"]) / bandwidth))
    elif has("disulf_g"):
        q_disulf = _sig((Z["disulf_g"] - thr("disulf_g")) / bandwidth)
    else:
        q_disulf = np.ones(n)

    if has("gsh") and has("FR"):
        q_ferro = np.maximum(_sig((thr("FR") - Z["FR"]) / bandwidth),
                             _sig((thr("gsh") - Z["gsh"]) / bandwidth))
    elif has("FR"):
        q_ferro = _sig((thr("FR") - Z["FR"]) / bandwidth)
    else:
        q_ferro = np.ones(n)

    Q = np.column_stack([q_cupro, q_disulf, q_ferro])
    return np.clip(Q, 0.01, 0.99)
