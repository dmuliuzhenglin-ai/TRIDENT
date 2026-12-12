# -*- coding: utf-8 -*-
"""Tests for the IPFA structural / conformal / global / VoI guarantees."""
import numpy as np
import pandas as pd

from demos.model import DEATH_MODES, softmax
from demos import (
    structural_sharp_set,
    conformalize_sharp,
    global_consistent_allocation,
    minimal_identifying_experiment,
    ipfa_fit,
)

MODES = list(DEATH_MODES)


# ------------------------------------------------------------ M3 sharp set
def test_sharp_columns_and_dims(sharp, real_L):
    for m in MODES:
        for pref in ("P_", "sharp_lo_", "sharp_hi_", "sharp_width_"):
            assert f"{pref}{m}" in sharp.columns
    assert len(sharp) == real_L.shape[0]


def test_anchor_nested_in_sharp_box(sharp):
    assert sharp.attrs["anchor_nested"] is True
    for m in MODES:
        lo = sharp[f"sharp_lo_{m}"].to_numpy()
        hi = sharp[f"sharp_hi_{m}"].to_numpy()
        p = sharp[f"P_{m}"].to_numpy()
        assert np.all(lo <= p + 1e-8)
        assert np.all(p <= hi + 1e-8)


def test_sharp_bounds_unit_interval_and_ordered(sharp):
    for m in MODES:
        lo = sharp[f"sharp_lo_{m}"].to_numpy()
        hi = sharp[f"sharp_hi_{m}"].to_numpy()
        assert np.all((lo >= 0) & (lo <= 1))
        assert np.all((hi >= 0) & (hi <= 1))
        assert np.all(lo <= hi + 1e-9)
        assert np.all(sharp[f"sharp_width_{m}"].to_numpy() >= -1e-9)


def test_no_lp_failures_on_real_data(sharp):
    assert sharp.attrs["n_lp_failures"] == 0


def test_rho_zero_collapses_to_anchor(synth_L):
    s = structural_sharp_set(synth_L, rho=0.0, enforce_order=False)
    for m in MODES:
        assert np.all(s[f"sharp_width_{m}"].to_numpy() < 1e-7)
        assert np.allclose(s[f"sharp_lo_{m}"], s[f"P_{m}"], atol=1e-8)


def test_sharp_box_monotone_in_rho(synth_L):
    small = structural_sharp_set(synth_L, rho=0.10, enforce_order=False)
    large = structural_sharp_set(synth_L, rho=0.40, enforce_order=False)
    for m in MODES:
        # widening the ambiguity budget can only lower lo and raise hi
        assert np.all(large[f"sharp_lo_{m}"] <= small[f"sharp_lo_{m}"] + 1e-9)
        assert np.all(large[f"sharp_hi_{m}"] >= small[f"sharp_hi_{m}"] - 1e-9)
    assert large.attrs["mean_sharp_width"] >= small.attrs["mean_sharp_width"] - 1e-12


# ------------------------------------------------------------ M5 conformal
def test_conformal_labelled_three_tuple(synth_L):
    y = softmax(synth_L).argmax(axis=1)
    sharp_s = structural_sharp_set(synth_L, enforce_order=False)
    out, lo_e, hi_e = conformalize_sharp(sharp_s, y=y, alpha=0.1)
    assert out.attrs["mode"] == "labelled"
    assert lo_e.shape == hi_e.shape == synth_L.shape
    assert 0.0 <= out.attrs["empirical_coverage"] <= 1.0


def test_conformal_expansion_contains_original_box(synth_L):
    y = softmax(synth_L).argmax(axis=1)
    sharp_s = structural_sharp_set(synth_L, enforce_order=False)
    _, lo_e, hi_e = conformalize_sharp(sharp_s, y=y, alpha=0.1)
    lo = sharp_s[[f"sharp_lo_{m}" for m in MODES]].to_numpy()
    hi = sharp_s[[f"sharp_hi_{m}" for m in MODES]].to_numpy()
    assert np.all(lo_e <= lo + 1e-9)
    assert np.all(hi_e >= hi - 1e-9)
    assert np.all((lo_e >= 0) & (hi_e <= 1))


def test_conformal_unlabelled_is_consistency_only(synth_L):
    sharp_s = structural_sharp_set(synth_L, enforce_order=False)
    out, _, _ = conformalize_sharp(sharp_s, alpha=0.1)
    assert out.attrs["mode"] == "unlabelled"
    assert "no truth-coverage" in out.attrs["note"]


# ------------------------------------------------------------ M4 global
def test_global_allocation_is_simplex_and_inside_box(sharp):
    P_global, diag = global_consistent_allocation(sharp)
    assert P_global.shape == (len(sharp), len(MODES))
    assert np.allclose(P_global.sum(axis=1), 1.0, atol=1e-8)
    assert diag["inside_box"] is True
    assert diag["simplex_max_error"] < 1e-6


def test_global_share_within_tolerance(sharp):
    tol = 0.02
    _, diag = global_consistent_allocation(sharp, tol=tol)
    assert diag["global_share_error"] <= tol + 1e-8


# ------------------------------------------------------------ M6 VoI
def test_voi_contains_baseline_and_valid_fractions(real_L):
    tab, rec = minimal_identifying_experiment(real_L)
    assert "baseline" in set(tab["intervention"])
    assert np.all((tab["identified_fraction"] >= 0) &
                  (tab["identified_fraction"] <= 1))
    assert rec["intervention"] in set(tab["intervention"])
    # table is ranked by identified fraction, descending
    fr = tab["identified_fraction"].to_numpy()
    assert np.all(fr[:-1] >= fr[1:] - 1e-12)


def test_voi_recommendation_is_cheapest_best(real_L):
    tab, rec = minimal_identifying_experiment(
        real_L, costs={n: 1.0 for n in ("baseline",)})
    best = tab["identified_fraction"].max()
    chosen = tab[tab["intervention"] == rec["intervention"]].iloc[0]
    assert np.isclose(chosen["identified_fraction"], best)


# ------------------------------------------------------------ end to end
def test_ipfa_fit_end_to_end(real_L):
    res = ipfa_fit(real_L, rho=0.30, alpha=0.1)
    assert set(res.keys()) == {"sharp", "conformal",
                               "lo_expanded", "hi_expanded"}
    assert res["lo_expanded"].shape == real_L.shape
    assert res["hi_expanded"].shape == real_L.shape
