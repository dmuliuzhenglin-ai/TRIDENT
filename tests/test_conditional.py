# -*- coding: utf-8 -*-
import numpy as np

from demos import (mondrian_conformal, weighted_conformal,
                   adaptive_conformal, estimate_density_ratio)


def _labels(n=12):
    return np.random.default_rng(0).integers(0, 3, size=n)


def test_mondrian_conformal(sharp):
    y = _labels()
    groups = np.array(["a"] * 6 + ["b"] * 6)
    out = mondrian_conformal(sharp, y, groups, alpha=0.1)
    assert len(out) == 2
    assert set(out.columns) >= {"group", "n", "quantile",
                                "empirical_coverage"}
    assert np.all(out["quantile"] >= 0.0)


def test_estimate_density_ratio():
    rng = np.random.default_rng(1)
    X_cal = rng.normal(size=(30, 4))
    X_test = rng.normal(loc=1.0, size=(20, 4))
    ratios = estimate_density_ratio(X_cal, X_test)
    assert len(ratios) == 30
    assert np.all(ratios > 0)


def test_weighted_conformal(sharp):
    y = _labels()
    ratios = np.linspace(0.5, 1.5, len(y))
    out = weighted_conformal(sharp, y, X_cal=None, ratios=ratios, alpha=0.1)
    assert out["quantile"] >= 0.0
    assert 0.0 <= out["calibration_coverage"] <= 1.0


def test_adaptive_conformal(sharp):
    y = _labels()
    boxes = [sharp.iloc[[i]] for i in range(6)]
    labels = list(y[:6])
    out = adaptive_conformal(boxes, labels, target=0.1, gamma=0.05)
    assert len(out) == 6
    assert set(out.columns) >= {"step", "alpha_t", "quantile", "covered"}
    assert np.all(out["alpha_t"] >= 0.0)
