# -*- coding: utf-8 -*-
"""Death-signature handling and the CP10k + log1p + mean scoring recipe."""
from __future__ import annotations
import numpy as np
import pandas as pd

# Built-in human signatures (gene symbols). The LDAM gene set is project-specific
# and is supplied by the caller; FR / cuproptosis / disulfidptosis are bundled.
DEFAULT_SIGNATURES = {
    "FR": ["GPX4", "SLC7A11", "GCLC", "GCLM", "SLC3A2", "FTH1", "FTL",
           "NFE2L2", "AKR1C1", "AKR1C3"],
    "cupro": ["FDX1", "LIAS", "LIPT1", "DLAT", "DLST", "PDHA1", "PDHB",
              "MTF1", "GLS", "CDKN2A", "ATP7A", "ATP7B", "DBT", "GCSH",
              "DLD", "NLRP3", "NFE2L2"],
    "disulf": ["SLC7A11", "GYS1", "YWHAG", "YWHAE", "YWHAB", "YWHAH",
               "YWHAQ", "YWHAZ", "ACTB", "ACTN4", "MYL6", "MYL12A",
               "MYL12B", "NCKAP1", "RAC1", "IQGAP1"],
}

_MOUSE_EXCEPTIONS = {"G6PD": "G6pdx", "FTL": "Ftl1"}


def human_to_mouse(gene: str) -> str:
    """Capitalise rule with documented human->mouse symbol exceptions."""
    g = gene.strip().upper()
    if g in _MOUSE_EXCEPTIONS:
        return _MOUSE_EXCEPTIONS[g]
    return g[0].upper() + g[1:].lower() if len(g) > 1 else g


def map_signatures_mouse(signatures: dict) -> dict:
    return {k: [human_to_mouse(g) for g in genes] for k, genes in signatures.items()}


def score_signatures(expr_log: pd.DataFrame, signatures: dict) -> pd.DataFrame:
    """
    Mean of log-expression over the observed genes of each signature.

    Parameters
    ----------
    expr_log : DataFrame cells x genes, already CP10k-normalised and log1p.
    signatures : dict signature name -> list of gene symbols.

    Returns
    -------
    DataFrame cells x signatures, with a `_genes_used` count recorded per
    signature so coverage differences cannot silently drive the result.
    """
    out = pd.DataFrame(index=expr_log.index)
    coverage = {}
    for name, genes in signatures.items():
        observed = [g for g in dict.fromkeys(genes) if g in expr_log.columns]
        coverage[name] = len(observed)
        if observed:
            out[name + "_score"] = expr_log[observed].mean(axis=1)
        else:
            out[name + "_score"] = np.nan
    out.attrs["genes_used"] = coverage
    return out


def cp10k_log1p(counts: pd.DataFrame, library_size=None) -> pd.DataFrame:
    """Counts-per-10k normalisation followed by log1p. Counts cells x genes."""
    if library_size is None:
        library_size = counts.sum(axis=1)
    library_size = np.asarray(library_size, float)
    X = counts.to_numpy(float)
    norm = np.divide(X, library_size[:, None],
                     out=np.zeros_like(X), where=library_size[:, None] > 0) * 1e4
    return pd.DataFrame(np.log1p(norm), index=counts.index, columns=counts.columns)
