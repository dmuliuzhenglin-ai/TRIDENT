# -*- coding: utf-8 -*-
"""Shared pytest fixtures for the TRIDENT / IPFA test suite."""
import os
import sys

import numpy as np
import pandas as pd
import pytest

# make the importable ``demos`` package discoverable regardless of pytest root
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

import demos  # noqa: E402
from demos.signatures import DEFAULT_SIGNATURES  # noqa: E402

def _find_sample_csv():
    """Locate the sample data under both repo and local-dev layouts."""
    candidates = [
        os.path.join(ROOT, "examples", "sample_expression.csv"),
        os.path.join(ROOT, "DeMoS_github", "examples",
                     "sample_expression.csv"),
    ]
    for path in candidates:
        if os.path.exists(path):
            return path
    raise FileNotFoundError("sample_expression.csv not found in: "
                            + ", ".join(candidates))


SAMPLE_CSV = _find_sample_csv()


@pytest.fixture
def sample_csv():
    return SAMPLE_CSV


@pytest.fixture
def rng():
    return np.random.default_rng(42)


@pytest.fixture
def synth_L(rng):
    """Synthetic n x K latent liabilities (no structural ordering assumed)."""
    return rng.normal(size=(40, 3))


@pytest.fixture
def real_L():
    """Liabilities produced by the real mechanistic pipeline on the sample."""
    counts = pd.read_csv(SAMPLE_CSV, index_col=0)
    log_expr = demos.cp10k_log1p(counts)
    scored = demos.score_signatures(log_expr, DEFAULT_SIGNATURES)
    scored = scored.rename(columns={
        "cupro_score": "cuproptosis_score",
        "disulf_score": "disulfidptosis_score",
    })
    scored["LDAM_score"] = 0.0
    decision = demos.DeathDecision()
    decision.fit(scored)
    return decision.liabilities()


@pytest.fixture
def sharp(real_L):
    return demos.structural_sharp_set(real_L, rho=0.30)
