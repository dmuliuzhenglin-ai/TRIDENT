# -*- coding: utf-8 -*-
"""
Simulation gold-standard benchmark (WP9).
========================================
A lightweight Splatter-like generator producing synthetic single-cell
counts with a *known* death-mode label and realistic noise:

  * latent mode-specific signature activation,
  * log-normal library-size variation,
  * negative-binomial sampling (gene-specific dispersion),
  * zero-inflation / dropout.

Methods are scored against the ground truth on accuracy, macro-F1, one-vs-rest
ROC-AUC, Brier score and expected calibration error, across a grid of
separation / dropout / imbalance scenarios.
"""
from __future__ import annotations
import numpy as np
import pandas as pd
from .model import softmax
from .learnable import LearnableDecisionModel
from sklearn.metrics import (accuracy_score, f1_score, roc_auc_score,
                             brier_score_loss)


def simulate_scrna(n_cells=900, sig_size=12, n_bg=300, separation=1.0,
                   dropout=0.15, lib_mean=5000, imbalance=(1, 1, 1),
                   dispersion=0.5, seed=0):
    rng = np.random.default_rng(seed)
    modes = ["cupro", "disulf", "ferro"]
    probs = np.array(imbalance, float)
    probs /= probs.sum()
    labels = rng.choice(3, size=n_cells, p=probs)

    gene_lists = {m: [f"{m}_{i}" for i in range(sig_size)] for m in modes}
    bg = [f"bg_{i}" for i in range(n_bg)]
    all_genes = bg + [g for m in modes for g in gene_lists[m]]
    sig_index = {g: j for j, m in enumerate(modes) for g in gene_lists[m]}

    # latent log-expression: baseline + signature boost for the true mode
    logmu = np.zeros((n_cells, len(all_genes)))
    for gi, gname in enumerate(all_genes):
        logmu[:, gi] = rng.normal(0, 0.3, n_cells)
        if gname in sig_index:
            own = labels == sig_index[gname]
            logmu[own, gi] += separation
    lib = lib_mean * rng.lognormal(0, 0.35, n_cells)
    mu = lib[:, None] * np.exp(logmu) / np.exp(logmu).sum(axis=1, keepdims=True)

    # negative binomial via gamma-Poisson mixture
    rate = rng.gamma(1.0 / dispersion, dispersion, size=mu.shape)
    counts = rng.poisson(mu * rate)
    # zero-inflation / dropout
    drop = rng.random(counts.shape) < dropout
    counts[drop] = 0
    return (pd.DataFrame(counts, columns=all_genes), labels, gene_lists)


def _normalize(counts):
    lib = counts.sum(axis=1).replace(0, 1)
    return np.log1p(counts.div(lib, axis=0) * 1e4)


def _expected_calibration(y, p, bins=10):
    p = np.asarray(p)
    edges = np.linspace(0, 1, bins + 1)
    ece = 0.0
    for i in range(bins):
        m = (p >= edges[i]) & (p < edges[i + 1])
        if m.sum():
            ece += m.mean() * abs(y[m].mean() - p[m].mean())
    return float(ece)


def benchmark_one(counts, labels, gene_lists, seed=0):
    expr = _normalize(counts)
    modes = list(gene_lists)
    scores = np.column_stack([expr[gene_lists[m]].mean(axis=1) for m in modes])
    z = (scores - scores.mean(0)) / scores.std(0)

    # unconstrained softmax
    uncon = softmax(z)
    # constrained: gate disulf on its own signature low tail
    gate = scores[:, 1] > np.quantile(scores[:, 1], 0.25)
    cons_z = z.copy()
    cons_z[~gate, 1] = -1e3
    cons = softmax(cons_z)
    # learnable model
    gvar = scores[:, 1]
    fit = LearnableDecisionModel(seed=seed).fit(z, gvar)
    learned = fit.p_

    rows = []
    for name, P in [("unconstrained_softmax", uncon),
                    ("demos_constrained", cons),
                    ("learnable_model", learned)]:
        pred = P.argmax(1)
        rows.append({
            "method": name,
            "accuracy": accuracy_score(labels, pred),
            "macro_f1": f1_score(labels, pred, average="macro"),
            "ovr_auc": roc_auc_score(labels, P, multi_class="ovr"),
            "brier": np.mean([brier_score_loss((labels == j), P[:, j])
                              for j in range(3)]),
            "ece": np.mean([_expected_calibration((labels == j), P[:, j])
                            for j in range(3)]),
        })
    return pd.DataFrame(rows)


def scenario_grid(seed=0):
    settings = [
        dict(separation=0.6, dropout=0.15),
        dict(separation=1.0, dropout=0.15),
        dict(separation=1.4, dropout=0.15),
        dict(separation=1.0, dropout=0.30),
        dict(separation=1.0, dropout=0.15, imbalance=(2, 1, 1)),
    ]
    out = []
    for i, kw in enumerate(settings):
        kw.setdefault("imbalance", (1, 1, 1))
        counts, labels, gl = simulate_scrna(seed=seed + i, **kw)
        tab = benchmark_one(counts, labels, gl, seed=seed + i)
        tab["scenario"] = f"sep{kw['separation']}_drop{kw['dropout']}_imb{kw['imbalance']}"
        out.append(tab)
    return pd.concat(out, ignore_index=True)
