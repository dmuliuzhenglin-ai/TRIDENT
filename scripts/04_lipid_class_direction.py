# -*- coding: utf-8 -*-
"""
04_lipid_class_direction.py
Parse the MTBLS8856 human-brain lipidomics (TLE vs control) into lipid classes
and acyl-chain composition, then aggregate the direction of change.

Why this script exists
----------------------
MTBLS8856 contains essentially no polar small molecules; every feature is a
lipid given by class and chain composition, e.g. PE(18:3e/24:2), CL(...),
ChE(20:3), TG(...). A metabolite-name match to scFEA is therefore impossible,
so we validate at the *class / pathway* level and exploit the chemistry that
drives ferroptosis: polyunsaturated (peroxidation-prone) phospholipids vs
saturated ones, and the mitochondrial cardiolipins.

For each feature we extract every (carbons:double-bonds) chain, total carbon and
double-bond counts, ether (e/p) flags, and PUFA markers (any chain >=4 double
bonds; explicit 20:4 / 22:6 / 22:4). We then report:
  * per-class median/mean TLE log2fc and a sign (binomial) test;
  * PUFA vs saturated phospholipid direction;
  * cardiolipin (CL/MLCL/DLCL) and sterol-ester (ChE) classes separately.

Outputs
-------
results/MTBLS_lipid_features_parsed.csv   every feature, parsed + effect
results/MTBLS_lipid_class_effects.csv     class-level direction + sign test
results/MTBLS_pufa_contrast.csv           PUFA vs SFA phospholipid contrast
"""
from __future__ import annotations
import os
import re
import numpy as np
import pandas as pd
from scipy.stats import binomtest, mannwhitneyu

import config as C


# map each class prefix to a broad functional group for pathway alignment
BROAD_GROUP = {
    # glycerophospholipids (membrane)
    "PC": "glycerophospholipid", "PE": "glycerophospholipid",
    "PS": "glycerophospholipid", "PG": "glycerophospholipid",
    "PI": "glycerophospholipid", "PIP": "glycerophospholipid",
    "PEt": "glycerophospholipid", "PMe": "glycerophospholipid",
    "dMePE": "glycerophospholipid", "MePC": "glycerophospholipid",
    "BisMePA": "glycerophospholipid",
    "LPC": "glycerophospholipid", "LPE": "glycerophospholipid",
    "LPG": "glycerophospholipid", "LPI": "glycerophospholipid",
    "LdMePE": "glycerophospholipid", "LPMe": "glycerophospholipid",
    # cardiolipins (mitochondrial inner membrane)
    "CL": "cardiolipin", "MLCL": "cardiolipin", "DLCL": "cardiolipin",
    # glycerides / galactolipids
    "TG": "glyceride", "DG": "glyceride", "MG": "glyceride",
    "MGDG": "glyceride", "MGMG": "glyceride",
    # sphingolipids
    "Cer": "sphingolipid", "SM": "sphingolipid", "SPH": "sphingolipid",
    "Hex": "sphingolipid", "ST": "sphingolipid", "GD": "sphingolipid",
    "GM": "sphingolipid", "SPHP": "sphingolipid",
    # sterols / sterol esters
    "ChE": "sterol", "StE": "sterol", "ZyE": "sterol", "Co": "sterol",
    # free fatty acids / complex fatty acids / wax
    "FA": "fatty_acid", "OAHFA": "fatty_acid", "WE": "fatty_acid",
}

CHAIN_RE = re.compile(r"(\d+):(\d+)")
PREFIX_RE = re.compile(r"^([A-Za-z0-9\-/]+?)\(")


def parse_feature(name: str) -> dict:
    m = PREFIX_RE.match(name)
    cls = m.group(1) if m else name
    chains = CHAIN_RE.findall(name)
    carbons = [int(a) for a, b in chains]
    doubles = [int(b) for a, b in chains]
    is_ether = bool(re.search(r"\d+:\d+[ep](?:\)|/|$)", name))
    max_dbl = max(doubles) if doubles else 0
    return {
        "lipid_class": cls,
        "broad_group": BROAD_GROUP.get(cls, "other"),
        "n_chains": len(chains),
        "total_carbon": sum(carbons),
        "total_double_bonds": sum(doubles),
        "max_double_bonds": max_dbl,
        "is_ether": is_ether,
        "has_20:4": any(c == 20 and d == 4 for c, d in zip(carbons, doubles)),
        "has_22:6": any(c == 22 and d == 6 for c, d in zip(carbons, doubles)),
        "has_22:4": any(c == 22 and d == 4 for c, d in zip(carbons, doubles)),
        "is_PUFA": max_dbl >= 4,
    }


def sign_test_p(n_up: int, n_down: int) -> float:
    n = n_up + n_down
    if n == 0:
        return np.nan
    k = max(n_up, n_down)
    return float(binomtest(k, n, 0.5, alternative="greater").pvalue)


def main():
    eff = pd.read_csv(os.path.join(C.RESULTS, "MTBLS8856_effects.csv"))
    # base lipid name without polarity prefix / duplicate suffix
    eff["lipid_name"] = (eff["feature"].str.split("::", n=1).str[1]
                         .str.replace(r"#\d+$", "", regex=True))

    parsed = pd.DataFrame([parse_feature(n) for n in eff["lipid_name"]])
    feat = pd.concat([eff.reset_index(drop=True), parsed], axis=1)
    feat.to_csv(os.path.join(C.RESULTS, "MTBLS_lipid_features_parsed.csv"), index=False)

    # ------------------------------------------------------------------
    # class-level direction
    # ------------------------------------------------------------------
    rows = []
    for cls, d in feat.groupby("lipid_class"):
        n_up = int((d["log2fc"] > 0).sum())
        n_down = int((d["log2fc"] < 0).sum())
        rows.append({
            "lipid_class": cls,
            "broad_group": d["broad_group"].iloc[0],
            "n_features": len(d),
            "median_log2fc": d["log2fc"].median(),
            "mean_log2fc": d["log2fc"].mean(),
            "n_up": n_up, "n_down": n_down,
            "class_direction": "up" if n_up >= n_down else "down",
            "sign_test_p": sign_test_p(n_up, n_down),
        })
    cls_tbl = pd.DataFrame(rows).sort_values("broad_group", kind="stable")
    cls_tbl.to_csv(os.path.join(C.RESULTS, "MTBLS_lipid_class_effects.csv"), index=False)

    # ------------------------------------------------------------------
    # PUFA vs SFA within glycerophospholipids (ferroptosis substrate axis)
    # ------------------------------------------------------------------
    gp = feat[feat["broad_group"] == "glycerophospholipid"].copy()
    pufa = gp[gp["is_PUFA"]]
    sfa = gp[~gp["is_PUFA"]]
    mw_p = mannwhitneyu(pufa["log2fc"], sfa["log2fc"], alternative="two-sided").pvalue
    pufa_tbl = pd.DataFrame([
        {"set": "PUFA_phospholipid (chain>=4 DB)", "n": len(pufa),
         "median_log2fc": pufa["log2fc"].median(), "mean_log2fc": pufa["log2fc"].mean(),
         "fraction_up": (pufa["log2fc"] > 0).mean()},
        {"set": "non-PUFA_phospholipid", "n": len(sfa),
         "median_log2fc": sfa["log2fc"].median(), "mean_log2fc": sfa["log2fc"].mean(),
         "fraction_up": (sfa["log2fc"] > 0).mean()},
    ])
    pufa_tbl["mannwhitney_p"] = mw_p
    pufa_tbl.to_csv(os.path.join(C.RESULTS, "MTBLS_pufa_contrast.csv"), index=False)

    # ------------------------------------------------------------------
    # console summary
    # ------------------------------------------------------------------
    print("=== class-level TLE direction (sign-test p<0.05) ===")
    sig = cls_tbl[cls_tbl["sign_test_p"] < 0.05]
    print(sig[["lipid_class", "broad_group", "n_features", "median_log2fc",
               "class_direction", "sign_test_p"]].to_string(index=False))
    print("\n=== broad-group median log2fc ===")
    print(feat.groupby("broad_group")["log2fc"].median().to_string())
    print("\n=== PUFA vs SFA phospholipids ===")
    print(pufa_tbl.to_string(index=False))
    print("\nSaved: MTBLS_lipid_features_parsed.csv, "
          "MTBLS_lipid_class_effects.csv, MTBLS_pufa_contrast.csv")


if __name__ == "__main__":
    main()
