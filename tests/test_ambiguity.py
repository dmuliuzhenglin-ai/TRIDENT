# -*- coding: utf-8 -*-
"""Tests for data-driven ambiguity (rho) estimation."""
import numpy as np

from demos import (rho_from_bootstrap_anchors, bootstrap_counts_rho)


def test_zero_noise_gives_zero_rho(real_L):
    L_boot = np.repeat(real_L[None, :, :], 10, axis=0)
    rho, table = rho_from_bootstrap_anchors(L_boot, L_ref=real_L, confidence=0.9)
    assert rho < 1e-9
    assert table.attrs["global_tv_budget"] < 1e-9


def test_rho_grows_with_noise(real_L):
    rng = np.random.default_rng(0)
    small = real_L[None] + rng.normal(scale=0.02, size=(20, *real_L.shape))
    large = real_L[None] + rng.normal(scale=0.20, size=(20, *real_L.shape))
    rho_s, _ = rho_from_bootstrap_anchors(small, L_ref=real_L)
    rho_l, _ = rho_from_bootstrap_anchors(large, L_ref=real_L)
    assert rho_l > rho_s


def test_tv_is_half_rho(real_L):
    rng = np.random.default_rng(1)
    L_boot = real_L[None] + rng.normal(scale=0.1, size=(20, *real_L.shape))
    rho, table = rho_from_bootstrap_anchors(L_boot, L_ref=real_L)
    assert np.isclose(table.attrs["global_tv_budget"], rho / 2.0)
    assert table.attrs["n_bootstrap"] == 20


def test_table_columns(real_L):
    rng = np.random.default_rng(2)
    L_boot = real_L[None] + rng.normal(scale=0.1, size=(15, *real_L.shape))
    _, table = rho_from_bootstrap_anchors(L_boot, L_ref=real_L)
    for col in ("cell", "mean_l1_anchor_error", "q90_l1", "max_l1_observed"):
        assert col in table.columns
    assert len(table) == len(real_L)


def test_bootstrap_counts_end_to_end(sample_csv):
    import pandas as pd
    counts = pd.read_csv(sample_csv, index_col=0)
    rho, table = bootstrap_counts_rho(counts, n_boot=8, confidence=0.9, seed=0)
    assert rho >= 0
    assert len(table) == counts.shape[0]
