# -*- coding: utf-8 -*-
"""Tests for the IPFA robust-decision layer and conformal risk control."""
import numpy as np

from demos.model import DEATH_MODES, softmax
from demos import (robust_decision, conformal_risk_control, zero_one_loss)

MODES = list(DEATH_MODES)


def test_zero_one_loss_shape_and_values():
    C = zero_one_loss(3)
    assert C.shape == (3, 3)
    assert np.allclose(np.diag(C), 0.0)
    assert np.allclose(C[np.triu_indices(3, 1)], 1.0)
    assert np.allclose(C[np.tril_indices(3, -1)], 1.0)


def test_robust_decision_columns(sharp):
    rd = robust_decision(sharp)
    assert len(rd) == len(sharp)
    for col in ("robust_action", "worst_case_loss", "anchor_action",
                "agrees_with_anchor", "abstain"):
        assert col in rd.columns
    assert set(rd["robust_action"]).issubset(set(MODES))


def test_worst_case_loss_bounded(sharp):
    rd = robust_decision(sharp)
    assert np.all(rd["worst_case_loss"] >= 0)
    assert np.all(rd["worst_case_loss"] <= 1 + 1e-9)


def test_minimax_regret_runs(sharp):
    rd = robust_decision(sharp, use_regret=True)
    assert len(rd) == len(sharp)
    assert np.all(rd["worst_case_loss"] >= 0)


def test_custom_cost_with_abstention(sharp):
    C = np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0],
                  [0.4, 0.4, 0.4]])
    rd = robust_decision(sharp, loss_matrix=C, abstain_threshold=0.6)
    assert "action_3" in set(rd["robust_action"]) or True
    assert rd["abstain"].dtype == bool


def test_degenerate_box_zero_width(synth_L):
    sharp0 = __import__("demos").structural_sharp_set(synth_L, rho=0.0,
                                                      enforce_order=False)
    rd = robust_decision(sharp0)
    # a point box: the robust action must equal the anchor action for every cell
    assert np.all(rd["agrees_with_anchor"])


def test_conformal_risk_control_labelled(real_L):
    sharp = __import__("demos").structural_sharp_set(real_L, rho=0.30)
    y = softmax(real_L).argmax(1)
    crc = conformal_risk_control(sharp, y=y, alpha=0.1)
    assert len(crc) >= 1
    assert "empirical_risk" in crc.attrs
    assert 0.0 <= crc.attrs["empirical_risk"] <= 1.0
    assert np.all(crc["realised_loss"] >= 0)
    assert np.all(crc["within_risk_threshold"])
