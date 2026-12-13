# -*- coding: utf-8 -*-
"""
Data-driven ambiguity sets for IPFA (M2 calibration).
======================================================
The structural sharp set is parameterised by an L1 mass budget ``rho`` that
limits how far a fate distribution may move from its point anchor. Choosing rho
by hand is the most common reviewer objection. This module estimates rho from
the data instead:

  * sequencing noise is simulated by multinomial resampling of each cell's
    library (a standard bootstrap for count data), the full anchor pipeline is
    rerun on every replicate, and the empirical L1 fluctuation of the anchor
    distribution is measured;
  * ``rho_from_bootstrap_anchors`` turns any collection of bootstrap anchors
    into a defensible budget -- the high quantile of the anchor L1 error -- so
    the identified set is sized by measured anchor uncertainty rather than
    judgement. Total variation equals half the reported L1 budget.
"""
from __future__ import annotations
import numpy as np
import pandas as pd

from .model import DEATH_MODES, softmax


# ------------------------------------------------------------- core statistics
def rho_from_bootstrap_anchors(L_boot, L_ref=None, confidence: float = 0.9,
                               modes=None):
    """
    Estimate the L1 ambiguity budget from bootstrap anchor liabilities.

    Parameters
    ----------
    L_boot : (B, n, K) liabilities rerun on B bootstrap replicates.
    L_ref  : (n, K) reference (full-sample) liabilities; defaults to the mean.
    confidence : probability mass of the anchor L1 error covered by the budget.

    Returns
    -------
    (global_rho, per-cell table). The global budget is the ``confidence``
    quantile of the pooled anchor L1 error and is directly usable as ``rho``.
    """
    L_boot = np.asarray(L_boot, float)
    B, n, K = L_boot.shape
    if L_ref is None:
        L_ref = L_boot.mean(axis=0)
    L_ref = np.asarray(L_ref, float)

    P_boot = softmax(L_boot.reshape(-1, K)).reshape(B, n, K)
    P_ref = softmax(L_ref)
    dev = np.abs(P_boot - P_ref[None, :, :]).sum(axis=2)  # (B, n) L1 error

    qname = f"q{int(round(confidence * 100))}_l1"
    table = pd.DataFrame({
        "cell": np.arange(n),
        "mean_l1_anchor_error": dev.mean(axis=0),
        qname: np.quantile(dev, confidence, axis=0),
        "max_l1_observed": dev.max(axis=0),
    })
    global_rho = float(np.quantile(dev, confidence))
    table.attrs = {
        "confidence": confidence,
        "global_rho": global_rho,
        "global_tv_budget": global_rho / 2.0,
        "n_bootstrap": B,
        "interpretation": "L1 budget covering the measured anchor sampling "
                          "error at the stated confidence",
    }
    return global_rho, table


# ------------------------------------------------------------- count bootstrap
def bootstrap_counts_rho(counts: pd.DataFrame, signatures=None,
                         n_boot: int = 100, confidence: float = 0.9,
                         seed: int = 0):
    """
    Full data-driven rho pipeline from raw counts.

    Each cell's library is multinomial-resampled (sequencing-noise bootstrap),
    the CP10k/signature/DeathDecision anchor is refit on every replicate, and
    the resulting anchor fluctuations are converted to an L1 budget.
    """
    from .signatures import DEFAULT_SIGNATURES, score_signatures, cp10k_log1p
    from .model import DeathDecision

    signatures = signatures if signatures is not None else DEFAULT_SIGNATURES
    X = counts.to_numpy(float)
    n, G = X.shape
    rng = np.random.default_rng(seed)
    lib = X.sum(axis=1)

    # reference anchor on the observed counts
    ref_log = cp10k_log1p(counts)
    ref_scored = score_signatures(ref_log, signatures).rename(columns={
        "cupro_score": "cuproptosis_score",
        "disulf_score": "disulfidptosis_score"})
    ref_scored["LDAM_score"] = 0.0
    ref_model = DeathDecision()
    ref_model.fit(ref_scored)
    L_ref = ref_model.liabilities()

    L_boot = []
    for _ in range(n_boot):
        resampled = np.zeros_like(X)
        for i in range(n):
            total = X[i].sum()
            if total <= 0:
                continue
            resampled[i] = rng.multinomial(int(lib[i]), X[i] / total)
        bdf = pd.DataFrame(resampled, index=counts.index, columns=counts.columns)
        log_expr = cp10k_log1p(bdf)
        scored = score_signatures(log_expr, signatures).rename(columns={
            "cupro_score": "cuproptosis_score",
            "disulf_score": "disulfidptosis_score"})
        scored["LDAM_score"] = 0.0
        model = DeathDecision()
        model.fit(scored)
        L_boot.append(model.liabilities())

    return rho_from_bootstrap_anchors(np.stack(L_boot), L_ref=L_ref,
                                      confidence=confidence)
