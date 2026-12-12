# -*- coding: utf-8 -*-
"""Tests for the basic numerical / preprocessing utilities."""
import numpy as np
import pandas as pd

import demos
from demos.model import DEATH_MODES, sigmoid, softmax
from demos.signatures import DEFAULT_SIGNATURES


def test_softmax_rows_sum_to_one(synth_L):
    P = softmax(synth_L)
    assert P.shape == synth_L.shape
    assert np.allclose(P.sum(axis=1), 1.0)
    assert (P >= 0).all() and (P <= 1).all()


def test_softmax_uniform_input():
    L = np.zeros((5, 3))
    P = softmax(L)
    assert np.allclose(P, np.full((5, 3), 1.0 / 3.0))


def test_softmax_preserves_ordering():
    L = np.array([[2.0, 0.5, -1.0]])
    P = softmax(L)
    assert P[0, 0] > P[0, 1] > P[0, 2]


def test_sigmoid_bounds_and_monotone():
    x = np.linspace(-10, 10, 50)
    s = sigmoid(x)
    assert np.all((s > 0) & (s < 1))
    assert np.all(np.diff(s) > 0)
    assert np.isclose(sigmoid(0.0), 0.5)


def test_cp10k_log1p_shape_and_nonnegative(sample_csv):
    counts = pd.read_csv(sample_csv, index_col=0)
    out = demos.cp10k_log1p(counts)
    assert out.shape == counts.shape
    assert (out.to_numpy() >= 0).all()


def test_cp10k_log1p_zero_stays_zero():
    counts = pd.DataFrame([[0, 10], [0, 0]], columns=["g1", "g2"])
    out = demos.cp10k_log1p(counts)
    assert np.isclose(out.iloc[0, 0], 0.0)
    assert np.isclose(out.iloc[1, 0], 0.0)
    assert np.isclose(out.iloc[1, 1], 0.0)


def test_score_signatures_columns(sample_csv):
    counts = pd.read_csv(sample_csv, index_col=0)
    log_expr = demos.cp10k_log1p(counts)
    scored = demos.score_signatures(log_expr, DEFAULT_SIGNATURES)
    for col in ("FR_score", "cupro_score", "disulf_score"):
        assert col in scored.columns
    assert len(scored) == len(counts)


def test_death_modes_contract():
    assert DEATH_MODES == ("cupro", "disulf", "ferro")
