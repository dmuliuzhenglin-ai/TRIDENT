# -*- coding: utf-8 -*-
"""
03_flux_contrast.py
Layer-1 convergence and high-vs-low LDAM contrasts of scFEA outputs.

Two questions are answered here, all on the 449 human-brain microglia.

A. Layer 1 (internal / tool convergence).
   scFEA is a neural estimator, so we build an *independent* module activity
   score that uses no neural network: for every module we average the
   cell-wise z-scored log-normalised expression of the module's genes. We then
   correlate that score across cells with scFEA's predicted flux of the same
   module (Spearman). High, positive rho means the estimated flux tracks a
   transparent, gene-driven activity signal and is not an artefact of the
   optimiser.

B. high-vs-low LDAM contrast.
   For every module flux and every metabolite balance we compute the mean
   difference, standardised mean difference, Cliff's delta, a label-permutation
   p-value and BH FDR. We additionally report (i) the direction inside the AD
   and control cells separately, and (ii) the stratum coefficient from a
   multiple regression controlling for condition, so the effect is not simply
   the AD/control difference.

Tiny negative fluxes (|x| < 1e-3, numerical noise) are clipped to 0. Metabolite
balances are signed (net accumulation / depletion stress) and are left as is.

Outputs
-------
results/L1_convergence.csv            per-module Spearman rho vs gene score
results/scfea_flux_effects.csv        168 module contrasts + supermodule info
results/scfea_balance_effects.csv     70 metabolite-balance contrasts
results/pathway_summary.csv           supermodule-level direction summary
"""
from __future__ import annotations
import os
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

import config as C


# Supermodule readable names (ids follow Human_M168_information.symbols.csv)
SUPER_NAMES = {
    1: "Glycolysis & TCA",
    2: "Ser/Gly/Cys & glutathione (ferroptosis defense)",
    3: "Pentose phosphate",
    4: "Fatty acid synthesis & beta-oxidation",
    5: "Aspartate & pyrimidine",
    6: "Beta-alanine / pantothenate",
    7: "Propionyl-CoA",
    8: "Glu/Gln/GABA",
    9: "BCAA & aromatic AA",
    10: "Arg/Pro/polyamine",
    11: "Polyamine",
    12: "Exchange/transport (boundary)",
    13: "Amino sugar & GAG",
    14: "Glycogen",
    15: "Sialate",
    16: "Terpenoid/isoprenoid & N-glycosylation",
    17: "O-glycosylation",
    18: "GAG/chondroitin",
    19: "Proteoglycan",
    20: "Purine",
    21: "Pyrimidine",
    22: "Cholesterol/steroid/bile acid",
}


# ---------------------------------------------------------------------------
# small statistics helpers
# ---------------------------------------------------------------------------
def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    n = p.shape[0]
    order = np.argsort(p)
    ranked = p[order]
    adj = ranked * n / (np.arange(n) + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.clip(adj, 0, 1)
    return out


def cliffs_delta(x1: np.ndarray, x0: np.ndarray) -> float:
    x1, x0 = np.asarray(x1, float), np.asarray(x0, float)
    gt = sum((v > x0).sum() for v in x1)
    lt = sum((v < x0).sum() for v in x1)
    return float((gt - lt) / (len(x1) * len(x0)))


def smd(x1: np.ndarray, x0: np.ndarray) -> float:
    x1, x0 = np.asarray(x1, float), np.asarray(x0, float)
    n1, n0 = len(x1), len(x0)
    sp = np.sqrt(((n1 - 1) * np.var(x1, ddof=1) + (n0 - 1) * np.var(x0, ddof=1))
                 / (n1 + n0 - 2))
    return float((x1.mean() - x0.mean()) / sp) if sp > 0 else np.nan


def permutation_contrast(values: np.ndarray, is_high: np.ndarray,
                         n_perm: int, seed: int):
    """Mean difference (high-low) with a two-sided label-permutation p."""
    rng = np.random.default_rng(seed)
    hi, lo = is_high, ~is_high
    obs = values[hi].mean() - values[lo].mean()
    diffs = np.empty(n_perm)
    for k in range(n_perm):
        perm = rng.permutation(is_high)
        diffs[k] = values[perm].mean() - values[~perm].mean()
    p = (1.0 + (np.abs(diffs) >= abs(obs)).sum()) / (1.0 + n_perm)
    return float(obs), float(p)


def partial_coef(values: np.ndarray, is_high: np.ndarray,
                 is_ad: np.ndarray) -> float:
    """OLS slope of stratum (high=1) controlling for condition (AD=1)."""
    X = np.column_stack([np.ones_like(values, dtype=float),
                         is_high.astype(float), is_ad.astype(float)])
    beta, *_ = np.linalg.lstsq(X, values, rcond=None)
    return float(beta[1])


def contrast_table(mat: pd.DataFrame, meta: pd.DataFrame, seed: int) -> pd.DataFrame:
    is_high = (meta["stratum"].to_numpy() == "high_LDAM")
    is_ad = (meta["condition"].to_numpy() == "AD")
    ad_high = is_ad & is_high
    ad_low = is_ad & ~is_high
    ct_high = ~is_ad & is_high
    ct_low = ~is_ad & ~is_high

    rows = []
    for j, col in enumerate(mat.columns):
        v = mat[col].to_numpy(float)
        diff, p = permutation_contrast(v, is_high, C.N_PERM, seed + j)
        vh, vl = v[is_high], v[~is_high]
        d_ad = (v[ad_high].mean() - v[ad_low].mean()) if ad_high.any() and ad_low.any() else np.nan
        d_ct = (v[ct_high].mean() - v[ct_low].mean()) if ct_high.any() and ct_low.any() else np.nan
        rows.append({
            "feature": col,
            "mean_high": vh.mean(), "mean_low": vl.mean(),
            "mean_diff": diff,
            "smd": smd(vh, vl),
            "cliffs_delta": cliffs_delta(vh, vl),
            "perm_p": p,
            "direction": "up" if diff > 0 else "down",
            "mean_diff_AD": d_ad,
            "mean_diff_control": d_ct,
            "direction_consistent_strata": bool(np.sign(d_ad) == np.sign(d_ct)),
            "partial_coef_stratum": partial_coef(v, is_high, is_ad),
        })
    out = pd.DataFrame(rows)
    out["fdr"] = bh_fdr(out["perm_p"].to_numpy())
    return out


# ---------------------------------------------------------------------------
# Layer 1: independent gene-based module score vs scFEA flux
# ---------------------------------------------------------------------------
def layer1_convergence(flux: pd.DataFrame, meta: pd.DataFrame) -> pd.DataFrame:
    # log-normalised expression (CP10k then log1p), same recipe as scoring
    counts = pd.read_csv(os.path.join(C.DATA_PROC, "scfea_input_microglia.csv"),
                         index_col=0)
    counts = counts[meta["barcode"]]                      # align cells
    X = counts.to_numpy(float)
    lib = X.sum(axis=0)
    cp10k = np.divide(X, lib, out=np.zeros_like(X), where=lib > 0) * 1e4
    logexpr = np.log1p(cp10k)
    # z-score each gene across cells
    mu = logexpr.mean(axis=1, keepdims=True)
    sd = logexpr.std(axis=1, ddof=1, keepdims=True)
    z = np.divide(logexpr - mu, sd, out=np.zeros_like(logexpr), where=sd > 0)
    z_df = pd.DataFrame(z, index=counts.index, columns=counts.columns)

    module_gene = pd.read_csv(os.path.join(C.SCFEA_DATA, C.SCFEA_HUMAN["module_gene"]),
                              index_col=0)
    module_gene = module_gene[module_gene.index.astype(str).str.startswith("M_")]

    rec = []
    for module in flux.columns:
        genes = [g for g in module_gene.loc[module].dropna().astype(str)
                 if g and g != "nan" and g in z_df.index]
        if not genes:
            rec.append({"module": module, "n_genes": 0, "spearman_rho": np.nan,
                        "spearman_p": np.nan})
            continue
        score = z_df.loc[genes].mean(axis=0).to_numpy()
        if np.std(score) == 0 or np.std(flux[module].to_numpy()) == 0:
            rho, p = np.nan, np.nan
        else:
            rho, p = spearmanr(score, flux[module].to_numpy())
        rec.append({"module": module, "n_genes": len(genes),
                    "spearman_rho": rho, "spearman_p": p})
    conv = pd.DataFrame(rec)
    valid = conv["spearman_rho"].dropna()
    print("\n[Layer 1] module score vs scFEA flux (n=%d testable modules)" % len(valid))
    print("  median Spearman rho = %.3f" % valid.median())
    print("  fraction rho > 0    = %.3f" % (valid > 0).mean())
    print("  fraction rho >= 0.3 = %.3f" % (valid >= 0.3).mean())
    return conv


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------
def main():
    meta = pd.read_csv(os.path.join(C.DATA_PROC, "microglia_metadata.csv"))
    flux = pd.read_csv(os.path.join(C.DATA_PROC, "scfea_output", "microglia_flux.csv"),
                       index_col=0)
    balance = pd.read_csv(os.path.join(C.DATA_PROC, "scfea_output", "microglia_balance.csv"),
                          index_col=0)

    # align cell order everywhere
    assert (meta["barcode"].to_numpy() == flux.index.to_numpy()).all()
    assert (flux.index.to_numpy() == balance.index.to_numpy()).all()

    # clip only numerical-noise negatives in flux (not balances)
    flux = flux.clip(lower=0.0)

    # module annotation
    info = pd.read_csv(os.path.join(C.SCFEA_DATA, "Human_M168_information.symbols.csv"))
    info = info.rename(columns={"Unnamed: 0": "module"})
    info["supermodule_name"] = info["Supermodule_id"].map(SUPER_NAMES)
    anno = info.set_index("module")[
        ["Supermodule_id", "supermodule_name", "Compound_IN_name", "Compound_OUT_name"]]

    # ---- Layer 1
    conv = layer1_convergence(flux, meta)
    conv.to_csv(os.path.join(C.RESULTS, "L1_convergence.csv"), index=False)

    # ---- contrasts
    flux_eff = contrast_table(flux, meta, C.SEED)
    flux_eff = flux_eff.rename(columns={"feature": "module"}).set_index("module")
    flux_eff = anno.join(flux_eff).reset_index()
    flux_eff.to_csv(os.path.join(C.RESULTS, "scfea_flux_effects.csv"), index=False)

    bal_eff = contrast_table(balance, meta, C.SEED + 777)
    bal_eff.to_csv(os.path.join(C.RESULTS, "scfea_balance_effects.csv"), index=False)

    # ---- supermodule / pathway summary (exclude boundary exchange modules)
    internal = flux_eff[flux_eff["Supermodule_id"] != 12]
    pw = (internal.groupby(["Supermodule_id", "supermodule_name"])
          .agg(n_modules=("module", "size"),
               median_smd=("smd", "median"),
               n_up=("direction", lambda s: (s == "up").sum()),
               n_down=("direction", lambda s: (s == "down").sum()),
               n_fdr05=("fdr", lambda s: (s < C.FDR_ALPHA).sum()),
               n_direction_consistent=("direction_consistent_strata", "sum"))
          .reset_index())
    pw["pathway_direction"] = np.where(pw["n_up"] >= pw["n_down"], "up", "down")
    pw.to_csv(os.path.join(C.RESULTS, "pathway_summary.csv"), index=False)

    print("\n[flux contrast] FDR<0.05 modules: %d / %d"
          % ((flux_eff["fdr"] < C.FDR_ALPHA).sum(), len(flux_eff)))
    print("[balance contrast] FDR<0.05 metabolites: %d / %d"
          % ((bal_eff["fdr"] < C.FDR_ALPHA).sum(), len(bal_eff)))
    print("\nSaved: L1_convergence.csv, scfea_flux_effects.csv, "
          "scfea_balance_effects.csv, pathway_summary.csv")


if __name__ == "__main__":
    main()
