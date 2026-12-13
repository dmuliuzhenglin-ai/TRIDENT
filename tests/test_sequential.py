# -*- coding: utf-8 -*-
from demos import (sequential_experiment_plan, random_experiment_plan,
                   policy_comparison)


def test_greedy_plan(real_L):
    plan = sequential_experiment_plan(real_L, horizon=2, rho=0.30, seed=0)
    assert len(plan) == 3          # baseline + 2 steps
    assert plan["cum_cost"].is_monotonic_increasing
    assert {"intervention", "cost", "identified_fraction",
            "marginal_gain"} <= set(plan.columns)
    assert plan.iloc[0]["intervention"] == "baseline"


def test_random_plan(real_L):
    plan = random_experiment_plan(real_L, horizon=2, rho=0.30, seed=3)
    assert len(plan) == 3
    assert plan["cum_cost"].is_monotonic_increasing


def test_policy_comparison(real_L):
    cmp = policy_comparison(real_L, horizon=2, rho=0.30, n_random=4, seed=0)
    for key in ("greedy_final_identification", "greedy_cum_cost",
                "random_mean_identification", "advantage"):
        assert key in cmp
    assert 0.0 <= cmp["greedy_final_identification"] <= 1.0
