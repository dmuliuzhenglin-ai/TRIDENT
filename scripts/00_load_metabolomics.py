# -*- coding: utf-8 -*-
"""
00_load_metabolomics.py
Parse MTBLS8856 MAF (POS/NEG), QC-filter, half-min impute, log2 transform,
and compute sample-level TLE vs control effects with a permutation test.

The discovery set is small (6 vs 6), so no metabolite is expected to survive
FDR. We therefore keep the *sign* of the effect (direction) for the
direction-of-effect validation in later layers rather than relying on p-values.

Outputs
-------
data/processed/MTBLS8856_abundance_<POL>.csv      log2 abundance (samples x features)
data/processed/MTBLS8856_annotation_<POL>.csv     feature annotation
results/MTBLS8856_effects.csv                      merged POS/NEG effect table
"""
from __future__ import annotations
import os
import numpy as np
import pandas as pd

import config as C


def _bh_fdr(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    n = p.shape[0]
    order = np.argsort(p)
    ranked = p[order]
    adj = ranked * n / (np.arange(n) + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.clip(adj, 0, 1)
    return out


def _hedges_g(x1: np.ndarray, x0: np.ndarray) -> float:
    n1, n0 = len(x1), len(x0)
    s1, s0 = np.var(x1, ddof=1), np.var(x0, ddof=1)
    sp = np.sqrt(((n1 - 1) * s1 + (n0 - 1) * s0) / (n1 + n0 - 2))
    if sp == 0 or np.isnan(sp):
        return np.nan
    d = (np.mean(x1) - np.mean(x0)) / sp
    j = 1.0 - 3.0 / (4.0 * (n1 + n0) - 9.0)
    return float(d * j)


def _permutation_p(X: np.ndarray, n_case: int, n_perm: int, seed: int):
    """Two-sided permutation p for the mean difference (case - control)."""
    rng = np.random.default_rng(seed)
    n_feat, n_samp = X.shape
    t_obs = X[:, :n_case].mean(axis=1) - X[:, n_case:].mean(axis=1)
    null = np.empty((n_feat, n_perm), dtype=np.float32)
    for k in range(n_perm):
        idx = rng.permutation(n_samp)
        null[:, k] = X[:, idx[:n_case]].mean(axis=1) - X[:, idx[n_case:]].mean(axis=1)
    p = (1.0 + (np.abs(null) >= np.abs(t_obs)[:, None]).sum(axis=1)) / (1.0 + n_perm)
    return t_obs, p


def process_polarity(pol: str) -> pd.DataFrame:
    path = os.path.join(C.MTBLS8856_DIR, C.MTBLS8856_FILES[pol])
    maf = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    maf.columns = [c.strip() for c in maf.columns]

    case_cols = [c for c in C.MTBLS8856_GROUPS["TLE"] if c in maf.columns]
    ctrl_cols = [c for c in C.MTBLS8856_GROUPS["control"] if c in maf.columns]
    sample_cols = case_cols + ctrl_cols
    n_case, n_ctrl = len(case_cols), len(ctrl_cols)
    if n_case == 0 or n_ctrl == 0:
        raise RuntimeError(f"{pol}: missing group columns")

    # raw numeric abundance
    raw = maf[sample_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0).to_numpy(float)

    # feature id: prefer metabolite name, ensure unique within polarity
    names = maf["metabolite_identification"].replace("", np.nan)
    names = names.fillna(maf["database_identifier"].replace("", "UNIDENTIFIED"))
    feat_ids = [f"{pol}::{n}" for n in names]
    feat_ids = pd.Index(feat_ids).astype(str)
    if feat_ids.duplicated().any():
        seen: dict = {}
        fixed = []
        for f in feat_ids:
            if f in seen:
                seen[f] += 1
                fixed.append(f"{f}#{seen[f]}")
            else:
                seen[f] = 0
                fixed.append(f)
        feat_ids = pd.Index(fixed)

    # QC filter on detected (non-zero) rate
    detected = (raw > 0).sum(axis=1)
    keep = (detected >= max(C.MIN_SAMPLES, C.MIN_NONZERO * (n_case + n_ctrl)))
    raw, feat_ids, maf_keep = raw[keep], feat_ids[keep], maf.loc[keep].reset_index(drop=True)

    # half-min imputation on raw scale, then log2
    Xlog = np.empty_like(raw)
    for i in range(raw.shape[0]):
        nz = raw[i][raw[i] > 0]
        floor = C.ZERO_EPS_FACTOR * nz.min() if len(nz) else 1.0
        v = raw[i].copy()
        v[v <= 0] = floor
        Xlog[i] = np.log2(v)

    # effect statistics
    t_obs, perm_p = _permutation_p(Xlog.astype(np.float32), n_case, C.N_PERM, C.SEED)
    fdr = _bh_fdr(perm_p)

    mean_case = Xlog[:, :n_case].mean(axis=1)
    mean_ctrl = Xlog[:, n_case:].mean(axis=1)
    g = np.array([_hedges_g(Xlog[i, :n_case], Xlog[i, n_case:]) for i in range(Xlog.shape[0])])

    eff = pd.DataFrame({
        "feature": feat_ids,
        "polarity": pol,
        "n_case": n_case,
        "n_ctrl": n_ctrl,
        "mean_case_log2": mean_case,
        "mean_ctrl_log2": mean_ctrl,
        "log2fc": t_obs,
        "hedges_g": g,
        "perm_p": perm_p,
        "fdr": fdr,
        "direction": np.where(t_obs > 0, "up", "down"),
    })

    # save abundance (samples x features) and annotation
    abund = pd.DataFrame(Xlog.T, index=sample_cols, columns=feat_ids)
    abund.index.name = "sample"
    abund.to_csv(os.path.join(C.DATA_PROC, f"MTBLS8856_abundance_{pol}.csv"))

    annot_cols = [c for c in C.MAF_ANNOT_COLS if c in maf_keep.columns]
    annot = maf_keep[annot_cols].copy()
    annot.insert(0, "feature", feat_ids)
    annot.to_csv(os.path.join(C.DATA_PROC, f"MTBLS8856_annotation_{pol}.csv"), index=False)

    print(f"[{pol}] kept {keep.sum()}/{len(keep)} features | "
          f"up={(eff.direction=='up').sum()} down={(eff.direction=='down').sum()} | "
          f"FDR<{C.FDR_ALPHA}: {(eff.fdr<C.FDR_ALPHA).sum()}")
    return eff


def main():
    frames = [process_polarity(pol) for pol in ("NEG", "POS")]
    effects = pd.concat(frames, ignore_index=True)
    out = os.path.join(C.RESULTS, "MTBLS8856_effects.csv")
    effects.to_csv(out, index=False)
    print(f"\nSaved {len(effects)} features -> {out}")
    print("Direction counts (effect sign, not FDR):")
    print(effects.groupby(["polarity", "direction"]).size())


if __name__ == "__main__":
    main()
