# -*- coding: utf-8 -*-
"""
Sequential, cost-aware active learning for partial identification.
==================================================================
M6 ranks candidate interventions in a single value-of-information step. This
module turns that into a multi-step policy: at each stage every remaining
intervention is scored by its marginal identification gain per unit cost, the
best one is carried out, the liabilities are updated with that intervention's
execution coefficients, and the next intervention is chosen on the new sharp
set. The output is a costed schedule (cumulative cost and identified fraction
at every step) and a head-to-head comparison against a random-order policy with
the same horizon.

The greedy (1-1/e) guarantee of adaptive-submodular batch active learning
applies only when the identification utility is adaptive submodular; we do not
assert that condition here and report the empirical comparison rather than a
universal approximation bound.
"""
from __future__ import annotations
import numpy as np
import pandas as pd

from .model import DEATH_MODES
from .ipfa import structural_sharp_set, _identified_fraction
from .intervene import DEFAULT_EXECUTION


def _identification(L, rho):
    L = np.asarray(L, float)
    sharp = structural_sharp_set(L, rho=rho)
    K = L.shape[1]
    lo = sharp[[f"sharp_lo_{m}" for m in DEATH_MODES[:K]]].to_numpy(float)
    hi = sharp[[f"sharp_hi_{m}" for m in DEATH_MODES[:K]]].to_numpy(float)
    return _identified_fraction(lo, hi)


def _coef(name, execution_table, K):
    return np.array([float(execution_table[name][d])
                     for d in DEATH_MODES[:K]])


def _run_policy(L, execution_table, costs, horizon, rho, choose, seed=0):
    """Generic loop; ``choose`` maps candidates to the selected intervention."""
    L = np.asarray(L, float)
    K = L.shape[1]
    rng = np.random.default_rng(seed)
    remaining = [n for n in execution_table if n != "baseline"]
    cur_L = L.copy()
    cum_cost = 0.0
    base_id = _identification(cur_L, rho)
    rows = [{"step": 0, "intervention": "baseline", "cost": 0.0,
             "cum_cost": 0.0, "identified_fraction": base_id,
             "marginal_gain": 0.0}]

    for step in range(1, min(horizon, len(remaining)) + 1):
        scored = []
        for name in remaining:
            trial_L = cur_L * _coef(name, execution_table, K)
            ident = _identification(trial_L, rho)
            cost = float(costs.get(name, 1.0))
            scored.append((name, ident, cost))
        name, ident, cost = choose(scored, rng)
        cur_L = cur_L * _coef(name, execution_table, K)
        cum_cost += cost
        prev = rows[-1]["identified_fraction"]
        rows.append({"step": step, "intervention": name, "cost": cost,
                     "cum_cost": cum_cost,
                     "identified_fraction": ident,
                     "marginal_gain": ident - prev})
        remaining.remove(name)
    return pd.DataFrame(rows)


def _greedy_choose(scored, rng):
    # gain-per-cost greedy; tie broken on raw identification then random
    best = max(scored, key=lambda t: (t[1] / max(t[2], 1e-9), t[1]))
    return best


def _random_choose(scored, rng):
    return scored[rng.integers(len(scored))]


def sequential_experiment_plan(L, execution_table=None, costs=None,
                               horizon=3, rho=0.30, seed=0):
    """Greedy marginal gain-per-cost schedule with cumulative cost and ID rate."""
    if execution_table is None:
        execution_table = {"baseline": {d: 1.0 for d in DEATH_MODES},
                           **DEFAULT_EXECUTION}
    if costs is None:
        costs = {n: 1.0 for n in execution_table}
    return _run_policy(L, execution_table, costs, horizon, rho,
                       _greedy_choose, seed)


def random_experiment_plan(L, execution_table=None, costs=None, horizon=3,
                           rho=0.30, seed=0):
    """Random-order schedule with the same horizon for comparison."""
    if execution_table is None:
        execution_table = {"baseline": {d: 1.0 for d in DEATH_MODES},
                           **DEFAULT_EXECUTION}
    if costs is None:
        costs = {n: 1.0 for n in execution_table}
    return _run_policy(L, execution_table, costs, horizon, rho,
                       _random_choose, seed)


def policy_comparison(L, execution_table=None, costs=None, horizon=3,
                      rho=0.30, n_random=20, seed=0):
    """Greedy schedule versus the average random schedule at equal horizon."""
    greedy = sequential_experiment_plan(L, execution_table, costs, horizon,
                                       rho, seed)
    rand_final = []
    for r in range(n_random):
        rp = random_experiment_plan(L, execution_table, costs, horizon, rho,
                                    seed + r + 1)
        rand_final.append(rp.iloc[-1]["identified_fraction"])
    g_final = greedy.iloc[-1]
    return {
        "greedy_final_identification": float(g_final["identified_fraction"]),
        "greedy_cum_cost": float(g_final["cum_cost"]),
        "random_mean_identification": float(np.mean(rand_final)),
        "random_sd_identification": float(np.std(rand_final)),
        "advantage": float(g_final["identified_fraction"] - np.mean(rand_final)),
    }
