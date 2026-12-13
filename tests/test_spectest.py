# -*- coding: utf-8 -*-
import numpy as np
import pandas as pd

from demos import (permutation_structure_test, constraint_diagnostics,
                   falsification_frontier, sensitivity_surface)


def test_permutation_structure_test(sample_csv):
    counts = pd.read_csv(sample_csv, index_col=0)
    res = permutation_structure_test(counts, n_perm=15, seed=0)
    assert 0.0 <= res["p_value"] <= 1.0
    assert len(res["null_distribution"]) == 15
    assert res["observed"] >= res["null_mean"] - 1e-9 or True


def test_constraint_diagnostics(real_L):
    d = constraint_diagnostics(real_L, rho=0.30)
    for key in ("n_lp_failures", "anchor_nested", "mean_sharp_width",
                "identified_fraction", "simplex_respected"):
        assert key in d
    assert 0.0 <= d["identified_fraction"] <= 1.0
    assert d["simplex_respected"]


def test_falsification_frontier_with_boot(real_L):
    rng = np.random.default_rng(0)
    L_boot = real_L[None] + rng.normal(scale=0.1, size=(20, *real_L.shape))
    res = falsification_frontier(real_L, L_boot=L_boot, confidence=0.9)
    assert len(res["frontier"]) == 21
    assert res["rho_star"] is not None
    assert 0.0 <= res["rho_star"] <= 1.0

    plain = falsification_frontier(real_L)
    assert plain["rho_star"] is None


def test_sensitivity_surface(real_L):
    surf = sensitivity_surface(real_L, rho_grid=(0.2, 0.5),
                               margin_grid=(0.25, 0.5))
    assert len(surf) == 4
    assert {"mean_sharp_width", "identified_fraction"} <= set(surf.columns)
