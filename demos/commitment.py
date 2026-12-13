# -*- coding: utf-8 -*-
"""
Fate-commitment time under partial identification (IPFA trajectory layer).
==========================================================================
Existing trajectory methods (Palantir, scVelo, PBA) return a *point* estimate
of when a cell irreversibly commits to a fate. IPFA instead returns an
**identified interval** [t_lo, t_hi]. For every bootstrap replicate the anchor
is refit and the sharp box recomputed along a fixed pseudotime axis; the
commitment point is the first position at which one fate's lower bound strictly
exceeds every other fate's upper bound (the same irreversibility test used in
M6). The spread of that point across anchor uncertainty is the partial-ID
commitment interval. A lightweight PCA pseudotime is included so the module
needs no scanpy; an external pseudotime vector can be supplied.
"""
from __future__ import annotations
import numpy as np
import pandas as pd

from .model import DEATH_MODES
from .ipfa import structural_sharp_set


# ------------------------------------------------------------- pseudotime
def infer_pseudotime(L, root: str = "min") -> np.ndarray:
    """One-dimensional PCA pseudotime scaled to [0, 1]; no scanpy required."""
    L = np.asarray(L, float)
    Z = L - L.mean(0)
    U, S, _ = np.linalg.svd(Z, full_matrices=False)
    pc1 = U[:, 0] * S[0]
    if root == "max":
        pc1 = -pc1
    t = pc1 - pc1.min()
    if t.max() > 0:
        t = t / t.max()
    return t


# ------------------------------------------------------------- commitment test
def _commitment_times(sharp: pd.DataFrame, order, modes) -> dict:
    """First pseudotime position where each fate is strictly dominant in its box."""
    lo = sharp[[f"sharp_lo_{m}" for m in modes]].to_numpy(float)[order]
    hi = sharp[[f"sharp_hi_{m}" for m in modes]].to_numpy(float)[order]
    K = len(modes)
    out = {}
    for k in range(K):
        others = [hi[:, j] for j in range(K) if j != k]
        committed = lo[:, k] > np.max(np.stack(others, axis=1), axis=1)
        idx = np.argmax(committed) if committed.any() else None
        out[modes[k]] = idx
    return out


def commitment_interval(sharp: pd.DataFrame, pseudotime,
                        sharp_boot=None, confidence: float = 0.9,
                        modes=None) -> pd.DataFrame:
    """
    Point and partial-ID interval of each fate's commitment time.

    Parameters
    ----------
    sharp       : reference sharp identified set.
    pseudotime  : n-vector of pseudotime values (same axis for every bootstrap).
    sharp_boot  : optional list of bootstrap sharp DataFrames.
    confidence  : quantile level defining [t_lo, t_hi] over the bootstrap times.
    """
    modes = list(modes or DEATH_MODES)
    pseudotime = np.asarray(pseudotime, float)
    order = np.argsort(pseudotime)
    t_sorted = pseudotime[order]

    base = _commitment_times(sharp, order, modes)

    rows = []
    for k, m in enumerate(modes):
        b_times = []
        if sharp_boot:
            for sb in sharp_boot:
                idx = _commitment_times(sb, order, modes)[m]
                if idx is not None:
                    b_times.append(t_sorted[idx])
        b_times = np.asarray(b_times, float)
        point = t_sorted[base[m]] if base[m] is not None else np.nan
        if len(b_times):
            t_lo = float(np.quantile(b_times, 1 - confidence))
            t_hi = float(np.quantile(b_times, confidence))
        else:
            t_lo = t_hi = point
        rows.append({"fate": m, "commitment_point": point,
                     "commitment_t_lo": t_lo, "commitment_t_hi": t_hi,
                     "interval_width": t_hi - t_lo,
                     "committed": not np.isnan(point)})
    return pd.DataFrame(rows)


# ------------------------------------------------------------- full bootstrap
def bootstrap_commitment(counts: pd.DataFrame, pseudotime=None,
                         n_boot: int = 50, confidence: float = 0.9,
                         rho: float = 0.30, seed: int = 0) -> pd.DataFrame:
    """Refit the anchor on multinomial bootstrap counts and return the
    partial-ID commitment intervals along a fixed pseudotime axis."""
    from .signatures import DEFAULT_SIGNATURES, score_signatures, cp10k_log1p
    from .model import DeathDecision

    def _liabilities(cdf):
        log_expr = cp10k_log1p(cdf)
        scored = score_signatures(log_expr, DEFAULT_SIGNATURES).rename(columns={
            "cupro_score": "cuproptosis_score",
            "disulf_score": "disulfidptosis_score"})
        scored["LDAM_score"] = 0.0
        model = DeathDecision()
        model.fit(scored)
        return model.liabilities()

    L_ref = _liabilities(counts)
    if pseudotime is None:
        pseudotime = infer_pseudotime(L_ref)

    sharp_ref = structural_sharp_set(L_ref, rho=rho)
    X = counts.to_numpy(float)
    lib = X.sum(1)
    rng = np.random.default_rng(seed)

    sharp_boot = []
    for _ in range(n_boot):
        Xb = np.zeros_like(X)
        for i in range(X.shape[0]):
            Xb[i] = rng.multinomial(int(lib[i]), X[i] / X[i].sum())
        cdf = pd.DataFrame(Xb, index=counts.index, columns=counts.columns)
        Lb = _liabilities(cdf)
        sharp_boot.append(structural_sharp_set(Lb, rho=rho))

    return commitment_interval(sharp_ref, pseudotime, sharp_boot, confidence)
