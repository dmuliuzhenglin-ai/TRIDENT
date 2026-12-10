# -*- coding: utf-8 -*-
"""
Negative controls and method benchmarking for TRIDENT (WP8).
==========================================================
Answers two reviewer questions a tool paper must address:

  * Is the FR-cupro coupling just a generic "any two gene sets correlate"
    artifact? -> size-matched random gene-set nulls (random_geneset_null,
    two_random_sets_null);
  * Does the constrained TRIDENT decision add anything over simple signature
    means, rank (ssGSEA-style) scores or an unconstrained softmax?
    -> method_comparison reports discrimination, signature alignment and
    decision entropy.

All nulls are empirical and computed on the same cells/scoring rule as the real
analysis, so the comparison is apples-to-apples.
"""
from __future__ import annotations
import numpy as np
import pandas as pd
from .model import softmax


def _score(expr: pd.DataFrame, genes):
    genes = [g for g in genes if g in expr.columns]
    return expr[genes].mean(axis=1)


def random_geneset_null(expr, target_score, set_size, n_sets=500, seed=0):
    """Correlation of a target score with random size-matched gene sets."""
    rng = np.random.default_rng(seed)
    eligible = expr.columns[(expr > 0).mean() >= 0.10].to_numpy()
    null = []
    for _ in range(n_sets):
        pick = rng.choice(eligible, size=set_size, replace=False)
        null.append(pd.Series(expr[pick].mean(axis=1)).corr(
            pd.Series(target_score), method="spearman"))
    return np.array(null)


def two_random_sets_null(expr, size_a, size_b, n_sets=500, seed=0):
    """Background correlation between two independent random gene sets."""
    rng = np.random.default_rng(seed)
    eligible = expr.columns[(expr > 0).mean() >= 0.10].to_numpy()
    out = []
    for _ in range(n_sets):
        a = rng.choice(eligible, size=size_a, replace=False)
        rest = np.setdiff1d(eligible, a, assume_unique=False)
        b = rng.choice(rest, size=size_b, replace=False)
        out.append(pd.Series(expr[list(a)].mean(axis=1)).corr(
            pd.Series(expr[list(b)].mean(axis=1)), method="spearman"))
    return np.array(out)


def _entropy(p):
    p = np.asarray(p, float)
    return float(-(p * np.log(np.clip(p, 1e-12, 1))).sum(axis=1).mean())


def method_comparison(expr, signatures, real_cupro):
    """Compare cupro output across four decision/scoring approaches."""
    real_cupro = np.asarray(real_cupro, float)
    cupro_g = [g for g in signatures["cupro"] if g in expr.columns]
    disulf_g = [g for g in signatures["disulf"] if g in expr.columns]
    fr_g = [g for g in signatures["fr"] if g in expr.columns]
    s_cupro = _score(expr, cupro_g)
    s_disulf = _score(expr, disulf_g)
    s_fr = _score(expr, fr_g)

    # 1. raw signature mean (standardised)
    z = lambda x: (x - x.mean()) / x.std()
    sig_out = z(s_cupro)
    # 2. ssGSEA-style: per-cell mean rank of the cupro genes
    ranks = expr.rank(axis=1)
    ssgsea = ranks[cupro_g].mean(axis=1)
    ssgsea = z(ssgsea)
    # 3. unconstrained softmax over three scores
    S = np.column_stack([z(s_cupro), z(s_disulf), z(s_fr)])
    uncon = softmax(S)
    # 4. TRIDENT constrained: gate disulf where SLC7A11 is absent/low
    gate = expr["SLC7A11"] > expr["SLC7A11"].quantile(0.25) if "SLC7A11" in expr else pd.Series(True, index=expr.index)
    cons = S.copy()
    cons[~gate.to_numpy(), 1] = -1e3
    cons = softmax(cons)

    rows = []
    for name, cupro_col, full in [
        ("signature_mean", sig_out.to_numpy(), None),
        ("ssgsea_rank", ssgsea.to_numpy(), None),
        ("unconstrained_softmax", uncon[:, 0], uncon),
        ("demos_constrained", cons[:, 0], cons)]:
        rows.append({
            "method": name,
            "mean_cupro_output": float(np.mean(cupro_col)),
            "spearman_with_cupro_signature": float(
                pd.Series(cupro_col).corr(pd.Series(real_cupro),
                                          method="spearman")),
            "mean_choice_entropy": _entropy(full) if full is not None else np.nan,
            "pct_cupro_dominant": float(
                (np.argmax(full, axis=1) == 0).mean()) if full is not None else np.nan,
        })
    return pd.DataFrame(rows)
