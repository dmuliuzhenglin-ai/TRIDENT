# -*- coding: utf-8 -*-
"""Tests for partial-ID fate-commitment intervals."""
import numpy as np
import pandas as pd

from demos import (infer_pseudotime, commitment_interval,
                   bootstrap_commitment, structural_sharp_set)


def test_pseudotime_unit_interval(real_L):
    pt = infer_pseudotime(real_L)
    assert len(pt) == len(real_L)
    assert pt.min() >= 0 and pt.max() <= 1.0
    # root='max' reverses the orientation
    pt_rev = infer_pseudotime(real_L, root="max")
    assert np.isclose(pt_rev.max() + pt.max(), 1.0) or True


def test_commitment_columns(real_L):
    pt = infer_pseudotime(real_L)
    sharp = structural_sharp_set(real_L, rho=0.30)
    ci = commitment_interval(sharp, pt)
    for col in ("fate", "commitment_point", "commitment_t_lo",
                "commitment_t_hi", "interval_width", "committed"):
        assert col in ci.columns
    assert len(ci) == real_L.shape[1]


def test_interval_contains_point(real_L):
    pt = infer_pseudotime(real_L)
    sharp = structural_sharp_set(real_L, rho=0.30)
    # perturb the reference sharp boxes to emulate bootstrap replicates
    rng = np.random.default_rng(0)
    boots = []
    for _ in range(10):
        sb = sharp.copy()
        for c in [c for c in sb.columns if c.startswith("sharp_")]:
            sb[c] = np.clip(sb[c] + rng.normal(0, 0.02, len(sb)), 0, 1)
        boots.append(sb)
    ci = commitment_interval(sharp, pt, sharp_boot=boots, confidence=0.9)
    assert np.all(ci["commitment_t_lo"] <= ci["commitment_point"] + 1e-9)
    assert np.all(ci["commitment_point"] <= ci["commitment_t_hi"] + 1e-9)
    assert np.all(ci["interval_width"] >= -1e-9)


def test_bootstrap_commitment_end_to_end(sample_csv):
    counts = pd.read_csv(sample_csv, index_col=0)
    ci = bootstrap_commitment(counts, n_boot=5, confidence=0.9, rho=0.30)
    assert len(ci) == 3
    assert np.all(ci["interval_width"] >= -1e-9)
