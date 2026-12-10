# -*- coding: utf-8 -*-
"""
Gene regulatory and intercellular network inference for TRIDENT (WP7).
====================================================================
Two complementary, dependency-light network analyses on a single-cell
expression matrix with cell-type labels:

  * build_regulon           : TF -> target co-expression regulon (Spearman,
                              BH-FDR) restricted to the microglia cells;
  * tf_program_links        : TF expression correlated with the death scores /
                              metabolic liabilities so the GRN is tied to the
                              mechanism rather than reported in isolation;
  * lr_communication        : ligand-receptor product scores between cell
                              types with a label-permutation null.

Co-expression is association, not proof of direct binding, and the LR product
is an expression-based interaction score; these are hypotheses for validation.
"""
from __future__ import annotations
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from scipy.stats import false_discovery_control

# Curated human ligand-receptor pairs relevant to microglia / neuroinflammation.
CURATED_LR = [
    ("TGFB1", "TGFBR1"), ("TGFB1", "TGFBR2"), ("IL1B", "IL1R1"),
    ("TNF", "TNFRSF1A"), ("TNF", "TNFRSF1B"), ("CCL2", "CCR2"),
    ("CCL3", "CCR1"), ("CCL3", "CCR5"), ("CCL4", "CCR5"), ("CCL5", "CCR5"),
    ("CXCL10", "CXCR3"), ("CXCL16", "CXCR6"), ("VEGFA", "KDR"),
    ("VEGFA", "FLT1"), ("MIF", "CD74"), ("LGALS3", "ITGAM"),
    ("SPP1", "ITGAV"), ("GPNMB", "CD44"), ("APOE", "LRP1"),
    ("CX3CL1", "CX3CR1"), ("CSF1", "CSF1R"), ("IL34", "CSF1R"),
    ("JAG1", "NOTCH1"), ("DLL1", "NOTCH1"), ("B2M", "LILRB1"),
]


def _spearman_matrix(a: pd.DataFrame, b: pd.DataFrame):
    """Spearman correlations between every column of a and b."""
    ra = a.rank(axis=0)
    rb = b.rank(axis=0)
    ra = (ra - ra.mean()) / ra.std(ddof=0)
    rb = (rb - rb.mean()) / rb.std(ddof=0)
    return pd.DataFrame((ra.T @ rb) / len(ra), index=a.columns,
                        columns=b.columns)


def build_regulon(expr: pd.DataFrame, tfs, min_detection=0.10,
                  fdr=0.05, min_abs_rho=0.20) -> pd.DataFrame:
    """TF -> target regulon edges within one cell population (cells x genes)."""
    detected = (expr > 0).mean()
    targets = detected[detected >= min_detection].index.tolist()
    tfs = [t for t in tfs if t in expr.columns]
    corr = _spearman_matrix(expr[tfs], expr[targets])
    # approximate p from rho, then BH per TF; keep strong edges
    n = len(expr)
    tstat = corr * np.sqrt((n - 2) / (1 - corr ** 2).clip(lower=1e-9))
    from scipy.stats import t as tdist
    pvals = pd.DataFrame(2 * tdist.sf(np.abs(tstat), df=n - 2),
                         index=corr.index, columns=corr.columns)
    edges = []
    for tf in tfs:
        q = false_discovery_control(pvals.loc[tf].to_numpy())
        for j, tg in enumerate(targets):
            if q[j] <= fdr and abs(corr.loc[tf, tg]) >= min_abs_rho:
                edges.append({"tf": tf, "target": tg, "spearman": corr.loc[tf, tg],
                              "fdr": q[j]})
    return pd.DataFrame(edges)


def tf_program_links(expr: pd.DataFrame, programs: pd.DataFrame, tfs) -> pd.DataFrame:
    """Correlate each TF's expression with external score/liability columns."""
    common = expr.index.intersection(programs.index)
    rows = []
    for tf in tfs:
        if tf not in expr.columns:
            continue
        for col in programs.columns:
            rho, p = spearmanr(expr.loc[common, tf], programs.loc[common, col])
            rows.append({"tf": tf, "program": col, "spearman": rho, "p": p})
    out = pd.DataFrame(rows)
    out["fdr"] = false_discovery_control(out["p"].to_numpy())
    return out


def lr_communication(expr: pd.DataFrame, labels: pd.Series, focus="mg",
                     n_perm=300, seed=0) -> pd.DataFrame:
    """Ligand-receptor product scores between the focus type and each type."""
    genes = set(expr.columns)
    pairs = [(l, r) for l, r in CURATED_LR if l in genes and r in genes]
    types = [t for t in labels.unique() if t != focus]
    means = expr.groupby(labels).mean()
    rng = np.random.default_rng(seed)
    rows = []
    null_scores = {p: [] for p in pairs}
    for _ in range(n_perm):
        perm_labels = labels.iloc[rng.permutation(len(labels))].to_numpy()
        pmeans = expr.groupby(perm_labels).mean()
        for lig, rec in pairs:
            for t in types:
                if t in pmeans.index:
                    null_scores[(lig, rec)].append(
                        pmeans.loc[t, rec] * pmeans.loc[focus, lig]
                        if focus in pmeans.index else np.nan)
    for lig, rec in pairs:
        for t in types:
            # focus as sender, partner as receiver
            s_out = means.loc[focus, lig] * means.loc[t, rec]
            # partner as sender, focus as receiver
            s_in = means.loc[t, lig] * means.loc[focus, rec]
            null = np.array(null_scores[(lig, rec)], float)
            null = null[~np.isnan(null)]
            for direction, score in (("mg->"+t, s_out), (t+"->mg", s_in)):
                p = (null >= score).mean() if len(null) else np.nan
                rows.append({"ligand": lig, "receptor": rec,
                             "direction": direction, "score": score,
                             "perm_p": p})
    return pd.DataFrame(rows)
