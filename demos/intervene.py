# -*- coding: utf-8 -*-
"""Counterfactual in-silico interventions for TRIDENT."""
from __future__ import annotations
import numpy as np
import pandas as pd
from .model import softmax, DEATH_MODES

# Mechanistic execution coefficients applied to the STANDARDISED baseline
# liabilities (baseline = 1). Signs are mechanistically fixed; values are
# explicit assumptions to be examined through sensitivity / dose-response.
DEFAULT_EXECUTION = {
    "baseline": {"cupro": 1.0, "disulf": 1.0, "ferro": 1.0},
    "FDX1_knockdown": {"cupro": 0.40, "disulf": 1.0, "ferro": 1.0},
    "copper_chelation": {"cupro": 0.25, "disulf": 1.0, "ferro": 1.0},
    "SLC7A11_inhibition": {"cupro": 1.0, "disulf": 0.40, "ferro": 1.15},
    "GPX4_inhibition": {"cupro": 1.0, "disulf": 1.0, "ferro": 1.70},
    "GSH_supplementation": {"cupro": 1.0, "disulf": 1.0, "ferro": 0.55},
}


def counterfactual(Lbase: np.ndarray, execution: dict,
                   temperature: float = 1.0) -> pd.DataFrame:
    """
    Apply an execution-coefficient vector to baseline liabilities.

    Parameters
    ----------
    Lbase : (n_cells, 3) standardised liabilities in order cupro/disulf/ferro.
    execution : dict with keys cupro/disulf/ferro giving multipliers.

    Returns
    -------
    DataFrame with the new choice probabilities, dominant mode, and (relative
    to a baseline run) the per-cell switching indicator.
    """
    coef = np.array([execution[d] for d in DEATH_MODES])
    Lp = np.asarray(Lbase, float) * coef
    choice = softmax(Lp, temperature)
    base_dom = softmax(Lbase, temperature).argmax(1)
    dom = choice.argmax(1)
    out = pd.DataFrame()
    for j, d in enumerate(DEATH_MODES):
        out[f"P_{d}"] = choice[:, j]
    out["dominant_death"] = [DEATH_MODES[i] for i in dom]
    out["switched"] = dom != base_dom
    return out


def dose_response(Lbase: np.ndarray, target: str, coefficients,
                  temperature: float = 1.0) -> pd.DataFrame:
    """Monotonic dose-response for one death mode's execution coefficient."""
    j = DEATH_MODES.index(target)
    rows = []
    for c in coefficients:
        exec_ = {d: 1.0 for d in DEATH_MODES}
        exec_[target] = float(c)
        cf = counterfactual(Lbase, exec_, temperature)
        rows.append({"coefficient": float(c),
                     f"mean_P_{target}": cf[f"P_{target}"].mean(),
                     "pct_switching": 100 * cf["switched"].mean()})
    return pd.DataFrame(rows)
