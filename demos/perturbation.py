# -*- coding: utf-8 -*-
"""
Public perturbation validation for TRIDENT (WP8).
==============================================
Tests the *directional* predictions of the death-mode decision model on
independent perturbation experiments (e.g. FDX1 knockdown). The model is
fitted on one system; here we only ask whether an independent experiment moves
the predicted liability in the predicted direction.
"""
from __future__ import annotations
import numpy as np
import pandas as pd
from scipy import stats


def log2_normalize(fpkm: pd.DataFrame) -> pd.DataFrame:
    return np.log2(fpkm.astype(float) + 1.0)


def sample_scores(expr: pd.DataFrame, genesets: dict) -> pd.DataFrame:
    """Mean log expression of each gene set per sample (genes x samples)."""
    out = {}
    for name, genes in genesets.items():
        g = [x for x in genes if x in expr.index]
        out[name] = expr.loc[g].mean(axis=0)
    return pd.DataFrame(out)


def perturbation_test(scores: pd.DataFrame, groups,
                      control: str, treatment: str) -> pd.DataFrame:
    """Welch t-test and mean shift for every score between two groups."""
    groups = np.asarray(groups)
    rows = []
    for col in scores.columns:
        a = scores.loc[groups == treatment, col].to_numpy(float)
        b = scores.loc[groups == control, col].to_numpy(float)
        t, p = stats.ttest_ind(a, b, equal_var=False)
        rows.append({
            "score": col, "control_mean": float(b.mean()),
            "treatment_mean": float(a.mean()),
            "delta": float(a.mean() - b.mean()),
            "t": float(t), "p": float(p),
        })
    return pd.DataFrame(rows)


def validate_predictions(test: pd.DataFrame, expected: dict) -> pd.DataFrame:
    """
    expected: {score: expected sign of delta, -1 / +1}.
    Adds the a priori prediction and whether it was confirmed.
    """
    out = test.copy()
    out["expected_sign"] = out["score"].map(expected)
    out["observed_sign"] = np.sign(out["delta"])
    out["direction_confirmed"] = out["observed_sign"] == out["expected_sign"]
    out["sig_and_confirmed"] = out["direction_confirmed"] & (out["p"] < 0.05)
    return out
