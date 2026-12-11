# -*- coding: utf-8 -*-
"""
05_concordance.py
Layer 2 (flux-vs-measured direction concordance) and Layer 3 (prior benchmark).

Layer 2 joins the two independent evidence streams through a small, explicit,
curated alignment table:
  * scFEA side  -> a module, a metabolite balance, or a supermodule direction
                   in high-vs-low LDAM human microglia;
  * MTBLS side  -> a lipid class, a broad lipid group, or the special
                   PUFA-vs-non-PUFA contrast in TLE human brain.

Concordance is computed from the *signs stored in the result tables*, not hard
coded, so it refreshes if the data change. Expected relations are either
same-sign (parallel change) or substrate->product (precursor down, product up).
Each pair carries an evidence-strength label so weak (non-significant) ends are
never presented as strong proof.

Layer 3 checks observed directions against pre-specified biological priors
(catabolic/BCAA/fatty-acid turnover, lipid/sterol accumulation, ferroptosis
defence-vs-substrate mismatch, non-negativity).

Outputs
-------
results/L2_concordance.csv      explicit alignment pairs + concordance flags
results/L3_prior_benchmark.csv  prior direction checks
"""
from __future__ import annotations
import os
import numpy as np
import pandas as pd
from scipy.stats import binomtest

import config as C


# ---------------------------------------------------------------------------
# curated alignment (targets reference real ids in the result tables)
# relation:
#   same_sign        -> concordant when both directions share a sign
#   substrate_product-> concordant when scFEA precursor is 'down' and MTBLS
#                       product is 'up'
#   pufa_mismatch    -> special: GSH synthesis not up AND PUFA relatively depleted
# ---------------------------------------------------------------------------
ALIGNMENT = [
    {"pair_id": "P1", "scfea_target": "M_167", "scfea_kind": "module",
     "mtbls_target": "ChE", "mtbls_kind": "class",
     "relation": "same_sign", "strength": "strong",
     "rationale": "Acetyl-CoA->cholesterol flux vs measured cholesterol ester accumulation"},
    {"pair_id": "P2", "scfea_target": "M_113", "scfea_kind": "module",
     "mtbls_target": "ChE", "mtbls_kind": "class",
     "relation": "same_sign", "strength": "strong",
     "rationale": "Upstream isoprenoid/Farnesyl-PP flux vs sterol ester build-up"},
    {"pair_id": "P3", "scfea_target": "M_34", "scfea_kind": "module",
     "mtbls_target": "DG", "mtbls_kind": "class",
     "relation": "same_sign", "strength": "strong",
     "rationale": "Fatty-acid synthesis/turnover vs glyceride (DG) storage"},
    {"pair_id": "P4", "scfea_target": "M_35", "scfea_kind": "module",
     "mtbls_target": "fatty_acid", "mtbls_kind": "broad_group",
     "relation": "same_sign", "strength": "moderate",
     "rationale": "Fatty-acid beta-oxidation/mobilisation vs free fatty-acid level"},
    {"pair_id": "P5", "scfea_target": "G3P", "scfea_kind": "balance",
     "mtbls_target": "TG", "mtbls_kind": "class",
     "relation": "substrate_product", "strength": "moderate",
     "rationale": "G3P backbone consumed (down) while esterified glyceride TG accumulates (up)"},
    {"pair_id": "P6", "scfea_target": "M_10", "scfea_kind": "module",
     "mtbls_target": "MLCL", "mtbls_kind": "class",
     "relation": "same_sign", "strength": "moderate",
     "rationale": "TCA Succinyl-CoA->Succinate flux vs mitochondrial cardiolipin remodelling"},
    {"pair_id": "P7", "scfea_target": "M_26", "scfea_kind": "module",
     "mtbls_target": "PUFA_vs_nonPUFA", "mtbls_kind": "special",
     "relation": "pufa_mismatch", "strength": "weak_trend",
     "rationale": "GSH synthesis not induced while peroxidation-prone PUFA-PL are relatively depleted"},
]


# priors for Layer 3 (checked against observed signs / constraints)
PRIORS = [
    {"prior": "Activated/LDAM microglia rely on catabolic turnover (BCAA, FA oxidation)",
     "check": "supermodule_up", "target": "BCAA & aromatic AA"},
    {"prior": "Fatty-acid turnover is elevated in LDAM",
     "check": "supermodule_up", "target": "Fatty acid synthesis & beta-oxidation"},
    {"prior": "Sterol/lipid storage accumulates (LDAM lipid-droplet phenotype)",
     "check": "class_up", "target": "ChE"},
    {"prior": "Mitochondrial cardiolipin remodelling is active",
     "check": "class_up", "target": "MLCL"},
    {"prior": "Ferroptosis defence (GSH synthesis) is not enhanced under lipid stress",
     "check": "module_not_up", "target": "M_26"},
    {"prior": "Predicted fluxes respect the non-negativity constraint",
     "check": "nonnegative", "target": "flux"},
]


def load_lookups():
    flux = pd.read_csv(os.path.join(C.RESULTS, "scfea_flux_effects.csv"))
    bal = pd.read_csv(os.path.join(C.RESULTS, "scfea_balance_effects.csv"))
    pw = pd.read_csv(os.path.join(C.RESULTS, "pathway_summary.csv"))
    cls = pd.read_csv(os.path.join(C.RESULTS, "MTBLS_lipid_class_effects.csv"))
    parsed = pd.read_csv(os.path.join(C.RESULTS, "MTBLS_lipid_features_parsed.csv"))
    pufa = pd.read_csv(os.path.join(C.RESULTS, "MTBLS_pufa_contrast.csv"))
    return flux, bal, pw, cls, parsed, pufa


def scfea_sign(flux, bal, pw, target, kind):
    if kind == "module":
        return flux.loc[flux["module"] == target, "direction"].iloc[0], \
               flux.loc[flux["module"] == target, "fdr"].iloc[0]
    if kind == "balance":
        return bal.loc[bal["feature"] == target, "direction"].iloc[0], \
               bal.loc[bal["feature"] == target, "fdr"].iloc[0]
    if kind == "supermodule":
        return pw.loc[pw["supermodule_name"] == target, "pathway_direction"].iloc[0], np.nan
    raise ValueError(kind)


def mtbls_sign(cls, parsed, pufa, target, kind):
    if kind == "class":
        r = cls.loc[cls["lipid_class"] == target].iloc[0]
        return r["class_direction"], r["sign_test_p"]
    if kind == "broad_group":
        vals = parsed.loc[parsed["broad_group"] == target, "log2fc"]
        return ("up" if vals.median() > 0 else "down"), np.nan
    if kind == "special":
        # PUFA median minus non-PUFA median; negative = PUFA relatively depleted
        med = pufa.set_index("set")["median_log2fc"]
        delta = med.iloc[0] - med.iloc[1]
        return ("PUFA_depleted" if delta < 0 else "PUFA_enriched"), \
               pufa["mannwhitney_p"].iloc[0]
    raise ValueError(kind)


def is_concordant(relation, s_sign, m_sign):
    if relation == "same_sign":
        return s_sign == m_sign
    if relation == "substrate_product":
        return s_sign == "down" and m_sign == "up"
    if relation == "pufa_mismatch":
        return s_sign != "up" and m_sign == "PUFA_depleted"
    return False


def layer2(flux, bal, pw, cls, parsed, pufa):
    rows = []
    for a in ALIGNMENT:
        s_sign, s_fdr = scfea_sign(flux, bal, pw, a["scfea_target"], a["scfea_kind"])
        m_sign, m_p = mtbls_sign(cls, parsed, pufa, a["mtbls_target"], a["mtbls_kind"])
        conc = is_concordant(a["relation"], s_sign, m_sign)
        rows.append({
            **a,
            "scfea_direction": s_sign, "scfea_fdr": s_fdr,
            "mtbls_direction": m_sign, "mtbls_sign_p": m_p,
            "concordant": conc,
        })
    out = pd.DataFrame(rows)
    n = len(out)
    k = int(out["concordant"].sum())
    binom_p = binomtest(k, n, 0.5, alternative="greater").pvalue
    return out, k, n, binom_p


def layer3(flux, bal, pw, cls, parsed, pufa):
    raw_flux = pd.read_csv(os.path.join(C.DATA_PROC, "scfea_output", "microglia_flux.csv"),
                           index_col=0)
    rows = []
    for pr in PRIORS:
        ok, observed = False, ""
        if pr["check"] == "supermodule_up":
            r = pw.loc[pw["supermodule_name"] == pr["target"]].iloc[0]
            ok, observed = r["pathway_direction"] == "up", r["pathway_direction"]
        elif pr["check"] == "class_up":
            r = cls.loc[cls["lipid_class"] == pr["target"]].iloc[0]
            ok, observed = r["class_direction"] == "up", r["class_direction"]
        elif pr["check"] == "module_not_up":
            r = flux.loc[flux["module"] == pr["target"]].iloc[0]
            ok, observed = r["direction"] != "up", r["direction"]
        elif pr["check"] == "nonnegative":
            # tolerance matches the numerical-noise level clipped in analysis
            ok = bool((raw_flux.values >= -1e-3).all())
            observed = "min=%.2e (noise, clipped to 0)" % raw_flux.values.min()
        rows.append({"prior": pr["prior"], "observed": observed, "supported": ok})
    return pd.DataFrame(rows)


def main():
    flux, bal, pw, cls, parsed, pufa = load_lookups()

    l2, k, n, binom_p = layer2(flux, bal, pw, cls, parsed, pufa)
    l2.to_csv(os.path.join(C.RESULTS, "L2_concordance.csv"), index=False)

    l3 = layer3(flux, bal, pw, cls, parsed, pufa)
    l3.to_csv(os.path.join(C.RESULTS, "L3_prior_benchmark.csv"), index=False)

    print("=== Layer 2: flux-vs-measured direction ===")
    show = l2[["pair_id", "scfea_target", "scfea_direction", "mtbls_target",
               "mtbls_direction", "strength", "concordant"]]
    print(show.to_string(index=False))
    print("\nConcordant pairs: %d/%d | binomial test vs 0.5: p=%.4f" % (k, n, binom_p))
    strong = l2[l2["strength"] == "strong"]
    print("Strong pairs concordant: %d/%d"
          % (strong["concordant"].sum(), len(strong)))

    print("\n=== Layer 3: prior benchmark ===")
    print(l3.to_string(index=False))
    print("\nPriors supported: %d/%d" % (l3["supported"].sum(), len(l3)))


if __name__ == "__main__":
    main()
