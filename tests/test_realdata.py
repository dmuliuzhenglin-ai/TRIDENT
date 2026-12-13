# -*- coding: utf-8 -*-
"""Tests for real-data structural certification (demos.realdata)."""
import os
import sys

import numpy as np
import pandas as pd
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

from demos.realdata import (
    load_gene_by_cell_csv, align_labels, anchor_logits,
    anchor_logits_from_scores, certify_logits, real_certification,
    condition_consistency, cross_cohort_anchor)
from demos.signatures import DEFAULT_SIGNATURES


@pytest.fixture
def synth_counts():
    """Small cell x gene raw-count frame covering every signature gene."""
    rng = np.random.default_rng(0)
    genes = sorted({g for genes in DEFAULT_SIGNATURES.values() for g in genes})
    genes = genes + ["EXTRA1", "EXTRA2"]
    n = 40
    counts = pd.DataFrame(
        rng.integers(0, 20, size=(n, len(genes))),
        index=[f"cell_{i}" for i in range(n)],
        columns=genes)
    counts.index.name = "barcode"
    return counts


def test_load_gene_by_cell_csv_roundtrip(tmp_path):
    genes = ["G1", "G2", "G3"]
    cells = ["c1", "c2"]
    gene_by_cell = pd.DataFrame(
        [[1, 2], [3, 4], [5, 6]], index=genes, columns=cells)
    p = tmp_path / "gbc.csv"
    gene_by_cell.to_csv(p)
    out = load_gene_by_cell_csv(p)
    assert out.shape == (2, 3)          # cells x genes
    assert list(out.index) == cells
    assert list(out.columns) == genes
    assert out.loc["c1", "G1"] == 1


def test_align_labels(synth_counts):
    meta = pd.DataFrame({
        "barcode": list(synth_counts.index[:30]) + ["unmatched"],
        "condition": ["AD"] * 15 + ["ct"] * 15 + ["AD"]})
    common, labels = align_labels(synth_counts, meta,
                                  label_cols=["condition"])
    assert len(common) == 30
    assert len(labels) == 30
    assert list(labels.columns) == ["condition"]


def test_anchor_logits_shape(synth_counts):
    L = anchor_logits(synth_counts)
    assert L.shape == (len(synth_counts), 3)
    assert np.isfinite(L).all()


def test_anchor_logits_from_scores():
    rng = np.random.default_rng(1)
    n = 25
    scores = pd.DataFrame({
        "cuproptosis_score": rng.normal(size=n),
        "disulfidptosis_score": rng.normal(size=n),
        "FR_score": rng.normal(size=n),
        "LDAM_score": rng.normal(size=n)})
    L = anchor_logits_from_scores(scores)
    assert L.shape == (n, 3)
    assert np.isfinite(L).all()


def test_certify_logits_monotone(synth_counts):
    L = anchor_logits(synth_counts)
    res = certify_logits(L, rho_grid=(0.3, 0.5, 0.7, 0.9))
    cert = res["per_rho"]["certified_fraction"].to_numpy()
    width = res["per_rho"]["mean_sharp_width"].to_numpy()
    # certification cannot increase as the budget grows; width cannot shrink
    assert np.all(np.diff(cert) <= 1e-9)
    assert np.all(np.diff(width) >= -1e-9)
    assert set(res["boxes"].keys()) == {0.3, 0.5, 0.7, 0.9}


def test_real_certification_end_to_end(synth_counts):
    res = real_certification(synth_counts, rho_grid=(0.3, 0.9))
    assert res["n"] == len(synth_counts)
    assert res["K"] == 3
    assert len(res["per_rho"]) == 2


def test_condition_consistency(synth_counts):
    res = real_certification(synth_counts, rho_grid=(0.3,))
    labels = np.array(["AD"] * 20 + ["ct"] * 20)
    out = condition_consistency(res["boxes"], 0.3, labels, "condition")
    assert list(out["condition"]) == ["AD", "ct"]
    assert out["n"].sum() == 40
    assert ((out["certified_fraction"] >= 0) &
            (out["certified_fraction"] <= 1)).all()


def test_cross_cohort_anchor():
    ref = pd.DataFrame({"rho": [0.3, 0.5, 0.7, 0.9]})
    out = cross_cohort_anchor(ref, 0.507, "mouse_Uninjured")
    assert out["external_nonidentified_fraction"] == 0.507
    assert out["recommended_budget_floor"] == [0.507, 0.507, 0.7, 0.9]
    assert len(out["recommended_budget_floor"]) == 4
