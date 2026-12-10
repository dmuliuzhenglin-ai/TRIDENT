# -*- coding: utf-8 -*-
"""
Identifiability formalisation (WP9).
==================================
States the structural assumptions under which the FR -> cuproptosis trade-off
coefficient is identifiable, and turns each assumption into either a data-based
diagnostic or an explicit "unverifiable from this design" flag. This replaces the
verbal claim that the causal direction is not identifiable with a formal,
auditable condition table.

Identifying estimands
---------------------
* conditional association (adjusted beta / Spearman): identifiable when the
  design is full rank and the exposure is well defined;
* causal effect / direction: additionally requires conditional exchangeability,
  positivity and correct temporal ordering - the cross-sectional observational
  design cannot satisfy the last two in full, so only the conditional dependency
  is identified.
"""
from __future__ import annotations
import numpy as np
import pandas as pd


def _positivity(x, bins=10):
    """Fraction of exposure bins containing at least one observation."""
    edges = np.linspace(x.min(), x.max(), bins + 1)
    occupied = sum(np.any((x >= edges[i]) & (x < edges[i + 1]))
                   for i in range(bins))
    return occupied / bins


def identifiability_report(X, g, groups=None, longitudinal=False):
    X = np.asarray(X, float)
    g = np.asarray(g, float)
    n, p = X.shape
    rank = np.linalg.matrix_rank(X)
    cond = float(np.linalg.matrix_condition(X)) if hasattr(
        np.linalg, "matrix_condition") else np.linalg.cond(X)
    fr = X[:, 2] if p > 2 else X[:, 0]

    rows = [
        {"assumption": "Consistency (well-defined exposure)",
         "kind": "design", "status": "satisfied",
         "evidence": "FR operationalised as fixed gene-set mean on CP10k log1p"},
        {"assumption": "Design full rank (coefficient identification)",
         "kind": "testable", "status": "satisfied" if rank == p else "violated",
         "evidence": f"rank {rank}/{p}, condition number {cond:.1f}"},
        {"assumption": "Positivity / overlap across FR range",
         "kind": "testable",
         "status": "satisfied" if _positivity(fr) >= 0.8 else "weak",
         "evidence": f"{_positivity(fr):.0%} of FR bins occupied; "
                     f"range [{fr.min():.2f},{fr.max():.2f}]"},
        {"assumption": "Gate identified (gating variable varies)",
         "kind": "testable",
         "status": "satisfied" if g.std() > 0 else "violated",
         "evidence": f"gating SD {g.std():.3f}"},
        {"assumption": "Correct temporal ordering",
         "kind": "design",
         "status": "violated" if not longitudinal else "satisfied",
         "evidence": "cross-sectional; no within-cell time precedence"},
        {"assumption": "No interference (SUTVA)",
         "kind": "design", "status": "assumed",
         "evidence": "cell-level estimand; intercellular signalling may violate"},
        {"assumption": "Conditional exchangeability (no unmeasured confounding)",
         "kind": "unverifiable", "status": "unverifiable",
         "evidence": "cannot be tested; donor/cell-state covariates measured, "
                     "latent history unobserved"},
    ]
    return pd.DataFrame(rows)


def identifiable_estimands(report):
    """State which estimands survive the diagnosed conditions."""
    status = dict(zip(report.assumption, report.status))
    causal_ok = all(status[a] == "satisfied" for a in
                    ["Positivity / overlap across FR range",
                     "Correct temporal ordering"]) and \
        status["Conditional exchangeability (no unmeasured confounding)"] == "satisfied"
    return pd.DataFrame([
        {"estimand": "conditional association (rho / adjusted beta)",
         "identifiable": status["Design full rank (coefficient identification)"] == "satisfied"},
        {"estimand": "causal effect magnitude", "identifiable": bool(causal_ok)},
        {"estimand": "causal direction", "identifiable": bool(causal_ok)},
    ])
