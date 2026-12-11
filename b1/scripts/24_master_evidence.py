# -*- coding: utf-8 -*-
"""
24_master_evidence.py
WP4 integration. Assemble every key result across the five measurement layers
into one auditable evidence table, with an explicit evidence weight and a flag
for whether it supports the core hypothesis (ferroptosis resistance shifts
microglia toward cuproptosis susceptibility, embedded in a high-turnover LDAM
metabolic state). All effects are read from the result files, not re-typed.

Outputs
-------
results/master_evidence.csv
"""
from __future__ import annotations
import os
import numpy as np
import pandas as pd

import config as C
R = C.RESULTS


def row(layer, source, species, claim, effect, p, direction, supports, weight):
    return {"layer": layer, "source": source, "species": species, "claim": claim,
            "effect": effect, "p": p, "direction": direction,
            "supports_core": supports, "weight": weight}


def main():
    E = []

    # ---- A. flux-inference credibility ----
    l1 = pd.read_csv(os.path.join(R, "L1_convergence.csv"))
    E.append(row("flux validation", "GSE138852", "human",
                 "Module-gene scores vs scFEA flux: median Spearman",
                 round(l1["spearman_rho"].median(), 3), np.nan, "+",
                 "method credibility", "high"))
    l2 = pd.read_csv(os.path.join(R, "L2_concordance.csv"))
    E.append(row("flux validation", "scFEA vs MTBLS8856", "human",
                 f"Curated flux-vs-lipid direction pairs concordant: {int(l2['concordant'].sum())}/{len(l2)}",
                 l2["concordant"].mean(), np.nan, "+",
                 "method credibility", "high"))
    l3 = pd.read_csv(os.path.join(R, "L3_prior_benchmark.csv"))
    E.append(row("flux validation", "prior benchmark", "human",
                 f"Independent prior expectations supported: {int(l3['supported'].sum())}/{len(l3)}",
                 l3["supported"].mean(), np.nan, "+",
                 "method credibility", "high"))

    # ---- B. LDAM metabolic state (independent measured metabolomics) ----
    pufa = pd.read_csv(os.path.join(R, "MTBLS_pufa_contrast.csv")).set_index("set")
    delta = pufa.loc["non-PUFA_phospholipid", "median_log2fc"] - \
            pufa.loc["PUFA_phospholipid (chain>=4 DB)", "median_log2fc"]
    E.append(row("bulk metabolomics", "MTBLS8856", "human",
                 "PUFA phospholipids depleted relative to non-PUFA (median log2fc gap)",
                 round(delta, 3), pufa["mannwhitney_p"].iloc[0], "+",
                 "LDAM metabolic state", "high"))
    ps = pd.read_csv(os.path.join(R, "pathway_summary.csv"))
    tca = ps[ps["supermodule_name"].str.contains("TCA")].iloc[0]
    E.append(row("flux inference", "GSE138852", "human",
                 "Glycolysis/TCA catabolic turnover direction",
                 tca["pathway_direction"], np.nan, tca["pathway_direction"],
                 "LDAM metabolic state", "medium"))

    # ---- C. core hypothesis: FR -> cuproptosis (purified single-cell) ----
    cd = pd.read_csv(os.path.join(R, "cross_dataset_consistency.csv"))
    marg = cd[cd["analysis"] == "marginal Spearman"].set_index("death_mode")
    for death, supp in [("cuproptosis", "yes"), ("disulfidptosis", "weak")]:
        for cohort, sp in [("human", "human"), ("mouse", "mouse")]:
            statc = "human_stat" if cohort == "human" else "mouse_stat"
            pc = "human_p" if cohort == "human" else "mouse_p"
            E.append(row("single-cell",
                         "GSE138852" if cohort == "human" else "GSE162610",
                         sp, f"FR vs {death} marginal Spearman",
                         round(float(marg.loc[death, statc]), 3),
                         marg.loc[death, pc],
                         "+" if float(marg.loc[death, statc]) > 0 else "-",
                         supp, "high" if death == "cuproptosis" else "low"))

    # external within-stratum robustness (mouse)
    et = pd.read_csv(os.path.join(R, "external_tradeoff_summary.csv"))
    w_inj = et[(et["death_mode"] == "cuproptosis") &
               (et["analysis"] == "Spearman within Injured")].iloc[0]
    E.append(row("single-cell", "GSE162610", "mouse",
                 "FR-cupro within Injured cells", round(w_inj["statistic"], 3),
                 w_inj["p"], "+", "yes", "high"))
    s_lvl = et[(et["death_mode"] == "cuproptosis") &
               (et["analysis"] == "sample-level Spearman (n=10)")].iloc[0]
    E.append(row("sample-level", "GSE162610", "mouse",
                 "FR-cupro across 10 animals (between-animal)", round(s_lvl["statistic"], 3),
                 s_lvl["p"], "null", "no (different level)", "low"))

    # ---- D. spatial ----
    mi = pd.read_csv(os.path.join(R, "spatial_morans_I.csv"))
    ldam_i = mi[mi["score"] == "LDAM"]["moran_I"].median()
    E.append(row("spatial", "GSE288888+GSE301260", "human+rat",
                 "LDAM score median Moran's I (spatial structure)",
                 round(ldam_i, 3), np.nan, "+", "localization", "medium"))
    st = pd.read_csv(os.path.join(R, "spatial_tradeoff.csv"))
    for sp, sign in [("human", "+"), ("rat", "-")]:
        v = st[(st["species"] == sp) & (st["death"] == "cuproptosis")]["spearman_rho"].median()
        E.append(row("spatial (mixed spots)",
                     "GSE288888" if sp == "human" else "GSE301260", sp,
                     "Spot FR-cupro Spearman (mixed-cell composition)",
                     round(v, 3), np.nan, sign,
                     "level limitation", "low"))

    out = pd.DataFrame(E)
    out.to_csv(os.path.join(R, "master_evidence.csv"), index=False)
    pd.set_option("display.width", 250, "display.max_colwidth", 55)
    print(out.to_string(index=False))

    hi = out[out["weight"] == "high"]
    n_support = hi["supports_core"].isin(
        ["yes", "method credibility", "LDAM metabolic state"]).sum()
    print(f"\nHigh-weight evidence rows: {len(hi)} | supporting core: {n_support}")
    print("Saved -> results/master_evidence.csv")


if __name__ == "__main__":
    main()
