# -*- coding: utf-8 -*-
"""
realdata - IPFA structural certification on real, public single-cell data.
==========================================================================
The certbench and T10 experiments live on synthetic Gaussian mixtures. This
module moves the same structural sharp certificate onto **real raw counts**
(GSE138852 human microglia, with an independent GSE162610 mouse cohort used as
the external information source of theorem T10-b), so the certification is no
longer only validated in simulation.

Honesty about the ground truth
------------------------------
There is no experimental gold standard for the *death fate* of a cell; the death
scores are model outputs and cannot be used as their own truth (circular). What is
available are experimentally fixed **condition labels** (AD vs control, high vs
low LDAM; injury time points). We therefore test whether the structural
certificate is externally consistent with those independent perturbations - not
claim to have predicted a true death fate.
"""
from __future__ import annotations
import numpy as np
import pandas as pd

from .model import DEATH_MODES, DeathDecision
from .signatures import score_signatures, cp10k_log1p
from .ipfa import structural_sharp_set


# ------------------------------------------------------------- input handling
def load_gene_by_cell_csv(path):
    """Read a gene x cell raw-count CSV and return a cell x gene DataFrame."""
    raw = pd.read_csv(path, index_col=0)   # rows = genes, cols = cells
    counts = raw.T.astype(float)           # cell x gene
    counts.index.name = "barcode"
    return counts


def align_labels(counts, metadata, barcode_col="barcode", label_cols=None):
    """Align a metadata table to the counts row order on shared barcodes."""
    label_cols = label_cols or []
    meta = metadata.set_index(barcode_col)
    common = counts.index.intersection(meta.index)
    return common, meta.loc[common, label_cols].reset_index(drop=True)


# ------------------------------------------------------------- M1 anchor
def anchor_logits(counts, signatures=None):
    """Reproduce the M1 anchor on real counts and return liabilities L (n x K)."""
    from .signatures import DEFAULT_SIGNATURES
    signatures = signatures or DEFAULT_SIGNATURES
    log_expr = cp10k_log1p(counts)
    scored = score_signatures(log_expr, signatures).rename(columns={
        "cupro_score": "cuproptosis_score",
        "disulf_score": "disulfidptosis_score"})
    scored["LDAM_score"] = 0.0
    model = DeathDecision()
    model.fit(scored)
    return model.liabilities()


def anchor_logits_from_scores(scores):
    """Build anchor logits directly from precomputed death score columns.

    Used for the external mouse cohort, where only death scores (not raw counts)
    are retained locally.
    """
    cols = ["cuproptosis_score", "disulfidptosis_score", "FR_score",
            "LDAM_score"]
    model = DeathDecision()
    model.fit(scores[cols].reset_index(drop=True))
    return model.liabilities()


def _certify(sharp, K):
    """Per-cell dominant fate and structural margin (T10 criterion)."""
    lo = sharp[[f"sharp_lo_{m}" for m in DEATH_MODES[:K]]].to_numpy(float)
    hi = sharp[[f"sharp_hi_{m}" for m in DEATH_MODES[:K]]].to_numpy(float)
    p_hat = sharp[[f"P_{m}" for m in DEATH_MODES[:K]]].to_numpy(float)
    kstar = p_hat.argmax(axis=1)
    lo_k = lo[np.arange(len(kstar)), kstar]
    hi_other = hi.copy()
    hi_other[np.arange(len(kstar)), kstar] = -np.inf
    return kstar, lo_k - hi_other.max(axis=1)


# ------------------------------------------------------------- real certification
def certify_logits(L, rho_grid=None, order_margin=0.5, enforce_order=False):
    """Run the structural sharp certificate over a budget grid from logits."""
    L = np.asarray(L, float)
    n, K = L.shape
    if rho_grid is None:
        rho_grid = (0.30, 0.50, 0.70, 0.90)

    rows, boxes = [], {}
    for rho in rho_grid:
        sharp = structural_sharp_set(
            L, rho=float(rho), order_margin=order_margin,
            enforce_order=enforce_order)
        kstar, margin = _certify(sharp, K)
        width = sharp[[f"sharp_width_{m}" for m in DEATH_MODES[:K]]
                      ].to_numpy(float).mean(axis=1)
        boxes[float(rho)] = {"sharp": sharp, "kstar": kstar, "margin": margin}
        rows.append({
            "rho": float(rho),
            "certified_fraction": float((margin > 0).mean()),
            "mean_sharp_width": float(width.mean()),
            "median_sharp_width": float(np.median(width))})
    return {"per_rho": pd.DataFrame(rows), "boxes": boxes, "n": int(n), "K": int(K)}


def real_certification(counts, rho_grid=None, order_margin=0.5,
                       enforce_order=False):
    """Run the structural sharp certificate over a budget grid on real counts."""
    return certify_logits(anchor_logits(counts), rho_grid=rho_grid,
                          order_margin=order_margin,
                          enforce_order=enforce_order)


# ------------------------------------------------------------- external consistency
def condition_consistency(boxes, rho, labels, label_col):
    """Certification rate and margin across experimentally fixed conditions."""
    box = boxes[float(rho)]
    df = pd.DataFrame({
        "certified": box["margin"] > 0,
        "margin": box["margin"],
        label_col: np.asarray(labels)})
    out = df.groupby(label_col).agg(
        n=("certified", "size"),
        certified_fraction=("certified", "mean"),
        mean_margin=("margin", "mean"))
    return out.reset_index()


# ------------------------------------------------------------- cross-cohort anchor
def cross_cohort_anchor(reference_summary, external_fraction, external_label):
    """Translate an independent cohort's observed non-identifiable fraction into
    a conservative budget adjustment for the reference cohort (T10-b(ii)).

    The external cohort does not share the reference's modelling bias, so the
    fraction of its cells that remain ambiguous under a known condition is an
    externally informed lower bound on the ambiguity the reference should admit.
    """
    floor = np.maximum(reference_summary["rho"].to_numpy(float),
                       external_fraction)
    return {
        "external_label": external_label,
        "external_nonidentified_fraction": float(external_fraction),
        "recommended_budget_floor": [float(x) for x in floor],
        "note": "external cohort supplies a moment unavailable within one cohort"}
