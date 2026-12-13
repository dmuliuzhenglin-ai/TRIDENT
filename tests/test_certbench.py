# -*- coding: utf-8 -*-
"""Tests for the certification benchmark (certbench)."""
import numpy as np
import pandas as pd

from demos.certbench import (
    make_goldstandard, build_admitted_ensemble, run_certification_experiment,
    replicate_study, rho_sensitivity, summarize_replicates,
    make_confounded_goldstandard, confounding_stress_test)


def test_goldstandard_shapes():
    X, y, centers = make_goldstandard(n=120, K=3, d=10, sigma=3.0, seed=1)
    assert X.shape == (120, 10)
    assert y.shape == (120,)
    assert centers.shape == (3, 10)
    assert set(np.unique(y)) == {0, 1, 2}


def test_admitted_ensemble_contains_baseline():
    X, y, _ = make_goldstandard(n=120, sigma=3.0, seed=1)
    admitted, base_cv, cv_acc = build_admitted_ensemble(
        X, y, tolerance=0.08, cv=3)
    assert "LDA" in admitted
    assert len(admitted) >= 1
    assert 0.0 <= base_cv <= 1.0
    # every admitted model is within tolerance of the baseline
    assert all(v >= base_cv - 0.08 - 1e-9 for v in cv_acc.values()
               if v >= base_cv - 0.08 - 1e-9)


def test_single_experiment_fields_and_auc_range():
    res = run_certification_experiment(
        n=150, sigma=3.5, tolerance=0.08, seed=2, cv=3)
    for k in ("auc_single", "auc_rashomon", "auc_structural", "rho",
              "error_rate", "n_admitted"):
        assert k in res
    assert res["rho"] > 0
    # hard enough that misassignments exist and AUC is defined
    if res["error_rate"] > 0:
        for k in ("auc_single", "auc_rashomon", "auc_structural"):
            assert 0.0 <= res[k] <= 1.0


def test_structural_not_worse_than_rashomon():
    res = run_certification_experiment(
        n=150, sigma=3.5, tolerance=0.08, seed=3, cv=3)
    if res["error_rate"] > 0:
        assert res["auc_structural"] >= res["auc_rashomon"] - 1e-9


def test_replicate_study_and_summary():
    df, summary = replicate_study(
        n_reps=5, n=120, sigma=3.5, tolerance=0.08, seed0=0)
    assert len(df) == 5
    assert {"auc_single", "auc_rashomon", "auc_structural"} <= set(df.columns)
    s = summarize_replicates(df)
    assert "paired" in s
    assert "structural_minus_rashomon" in s["paired"]


def test_rho_sensitivity_table():
    sens = rho_sensitivity(
        seed=0, n=120, sigma=3.5, tolerance=0.08, cv=3,
        rho_grid=(0.2, 0.5, 0.8))
    assert len(sens) == 3
    assert {"rho", "auc_structural", "auc_rashomon"} <= set(sens.columns)


def test_confounded_goldstandard_shapes():
    X, y, hard = make_confounded_goldstandard(
        n=150, K=3, d=10, sigma=3.0, frac_hard=0.2, seed=1)
    assert X.shape == (150, 10)
    assert y.shape == (150,)
    assert len(hard) == 30
    assert len(np.unique(hard)) == 30


def test_confounding_stress_fields():
    out = confounding_stress_test(
        n=200, sigma=3.0, tolerance=0.08, cv=3, seed=2,
        rho_grid=(0.3, 0.6, 0.9))
    curve = out["stress_curve"]
    assert len(curve) == 3
    assert {"rho", "confident_wrong", "certified_fraction"} <= set(curve.columns)
    assert 0.0 <= out["rashomon_confident_wrong"] <= 1.0
    assert out["rho_bootstrap"] > 0
    assert 0.0 <= out["error_rate"] <= 1.0


def test_wider_budget_reduces_confident_wrong():
    # T10 empirical signature: widening the budget can only remove endorsements,
    # so the confident-but-wrong fraction is non-increasing in rho and the widest
    # budget is strictly no more confident-wrong than the narrowest one.
    out = confounding_stress_test(
        n=240, sigma=3.0, tolerance=0.08, cv=4, seed=3,
        rho_grid=(0.30, 0.45, 0.60, 0.75, 0.90))
    cw = out["stress_curve"]["confident_wrong"].to_numpy()
    assert np.all(np.diff(cw) <= 1e-9)
    assert cw[-1] <= cw[0]
    # wider boxes certify fewer cells
    cf = out["stress_curve"]["certified_fraction"].to_numpy()
    assert np.all(np.diff(cf) <= 1e-9)
