# -*- coding: utf-8 -*-
"""
08_flux_coupling.py
Anchor the death-mode scores to metabolism: Spearman correlation across the 449
cells between each death score and (a) every scFEA module flux and (b) every
metabolite balance.

This is what keeps WP2 from being a mere gene-set exercise -- each death mode is
expected to track a specific metabolic axis:
  cuproptosis   -> TCA / mitochondrial respiration (M7-M13, Succinyl-CoA, 2OG)
  disulfidptosis-> pentose phosphate / glucose / cysteine (M33, G6P, Cysteine)
  FR            -> glutathione / cysteine defence
BH FDR is applied within each score.

Outputs
-------
results/WP2_score_module_correlation.csv
results/WP2_score_balance_correlation.csv
"""
from __future__ import annotations
import os
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

import config as C

SCORES = ["cuproptosis_score", "disulfidptosis_score", "FR_score"]


def bh_fdr(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order]
    adj = ranked * n / (np.arange(n) + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.clip(adj, 0, 1)
    return out


def correlate(score_mat: pd.DataFrame, target_mat: pd.DataFrame,
              target_label: str) -> pd.DataFrame:
    rows = []
    for score in SCORES:
        s = score_mat[score].to_numpy()
        rhos, ps = [], []
        for target in target_mat.columns:
            t = target_mat[target].to_numpy(float)
            if np.std(t) == 0:
                rhos.append(np.nan); ps.append(np.nan)
            else:
                r, pv = spearmanr(s, t)
                rhos.append(r); ps.append(pv)
        fdr = bh_fdr(np.array([0.5 if np.isnan(x) else x for x in ps]))
        for j, target in enumerate(target_mat.columns):
            rows.append({
                "score": score, target_label: target,
                "spearman_rho": rhos[j], "spearman_p": ps[j],
                "fdr": fdr[j],
                "direction": ("positive" if (rhos[j] or 0) > 0 else "negative"),
            })
    return pd.DataFrame(rows)


def main():
    meta = pd.read_csv(os.path.join(C.DATA_PROC, "microglia_death_metadata.csv"))
    flux = pd.read_csv(os.path.join(C.DATA_PROC, "scfea_output", "microglia_flux.csv"),
                       index_col=0).clip(lower=0)
    balance = pd.read_csv(os.path.join(C.DATA_PROC, "scfea_output", "microglia_balance.csv"),
                          index_col=0)
    assert (meta["barcode"].to_numpy() == flux.index.to_numpy()).all()

    # module annotation (supermodule + reaction text)
    anno = pd.read_csv(os.path.join(C.RESULTS, "scfea_flux_effects.csv"))[
        ["module", "supermodule_name", "Compound_IN_name", "Compound_OUT_name"]]

    mod_cor = correlate(meta, flux, "module").merge(anno, on="module", how="left")
    bal_cor = correlate(meta, balance, "metabolite")

    mod_cor.to_csv(os.path.join(C.RESULTS, "WP2_score_module_correlation.csv"), index=False)
    bal_cor.to_csv(os.path.join(C.RESULTS, "WP2_score_balance_correlation.csv"), index=False)

    # ------------------------------------------------------------------
    print("=== strongest metabolic coupling per death score (FDR<0.05, |rho|) ===")
    for score in SCORES:
        d = mod_cor[(mod_cor["score"] == score) & (mod_cor["fdr"] < 0.05)]
        d = d.reindex(d["spearman_rho"].abs().sort_values(ascending=False).index)
        print(f"\n-- {score}: {len(d)} significant modules")
        print(d.head(8)[["module", "supermodule_name", "spearman_rho",
                         "fdr", "direction"]].to_string(index=False))

        b = bal_cor[(bal_cor["score"] == score) & (bal_cor["fdr"] < 0.05)]
        b = b.reindex(b["spearman_rho"].abs().sort_values(ascending=False).index)
        print(f"   {len(b)} significant metabolite balances:")
        print(b.head(8)[["metabolite", "spearman_rho", "fdr",
                         "direction"]].to_string(index=False))


if __name__ == "__main__":
    main()
