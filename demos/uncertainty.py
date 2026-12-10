# -*- coding: utf-8 -*-
"""
End-to-end uncertainty propagation (WP9).
========================================
Monte Carlo propagation through the whole decision stack:

  * score/evidence noise (aleatoric: resampling of signature genes -> score SE),
  * parameter uncertainty (epistemic: bootstrap distribution of the learned
    class centroids and gate location/scale).

Each Monte Carlo draw perturbs the inputs and parameters and recomputes the
allocation, yielding per-cell credible intervals for every death probability,
the posterior probability of each dominant mode and a decision-flip rate.
"""
from __future__ import annotations
import numpy as np
import pandas as pd


def _score_se(expr, gene_lists):
    ses = []
    for genes in gene_lists.values():
        vals = expr[list(genes)].to_numpy()
        ses.append(vals.std(axis=1, ddof=1) / np.sqrt(len(genes)))
    return np.column_stack(ses)


def monte_carlo_uncertainty(model, X, g, expr, gene_lists, n_mc=500, seed=0):
    rng = np.random.default_rng(seed)
    X = np.asarray(X, float)
    g = np.asarray(g, float)
    n, k = X.shape
    se = _score_se(expr, gene_lists)

    if hasattr(model, "boot_"):
        psd = model.boot_.drop(columns="boot").std().to_dict()
    else:
        psd = {f"W{j}{j}": 0.05 for j in range(k)} | {
            "tau": 0.05, "gate_scale": 0.05}

    point_dom = model.p_.argmax(1)
    samples = np.zeros((n_mc, n, k))
    for d in range(n_mc):
        Xd = X + rng.normal(0, se)                     # aleatoric
        mu, var, pi, tau, scale = model.theta          # epistemic
        mu = mu.copy()
        for j in range(k):
            mu[j, j] += rng.normal(0, psd[f"W{j}{j}"]) * var[j]
        tau = tau + rng.normal(0, psd["tau"])
        scale = max(1e-6, scale + rng.normal(0, psd["gate_scale"]))
        samples[d] = model._proba(Xd, g, (mu, var, pi, tau, scale))

    lo = np.quantile(samples, .025, axis=0)
    hi = np.quantile(samples, .975, axis=0)
    dom_counts = np.zeros((n, k))
    for d in range(n_mc):
        dom_counts[np.arange(n), samples[d].argmax(1)] += 1
    flip = 1 - dom_counts[np.arange(n), point_dom] / n_mc

    frames = [pd.DataFrame({"mode": j, "p_mean": samples[..., j].mean(0),
                            "ci_low": lo[:, j], "ci_high": hi[:, j]})
              for j in range(k)]
    summary = pd.concat(frames, ignore_index=True)
    summary.attrs["flip_rate"] = flip
    summary.attrs["samples"] = samples
    return summary


def posterior_true_mode_score(samples, true_labels):
    """Mean posterior probability assigned to the ground-truth mode (proper score)."""
    true_labels = np.asarray(true_labels)
    # samples shape (n_mc, n, k); mean probability on the true mode, then over MC
    cell = np.arange(samples.shape[1])
    return float(samples[:, cell, true_labels].mean())
