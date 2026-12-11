# -*- coding: utf-8 -*-
"""
WP5-6  Proteomic integration (independent human TLE evidence, no wet-lab work)
---------------------------------------------------------------------------
Two public human TLE proteomes are used to test the death/metabolic proteins at
the protein level.

PXD064519 (LFQ, hippocampal proteome, human TLE model): three clearly labelled
  groups C (control) / NS (non-sclerotic TLE) / S (sclerotic TLE). Non-zero LFQ
  intensities are log2 transformed; core proteins and protein-level signature
  scores are compared S vs C and NS vs C.
PXD068312 (TMT, microdissected hippocampus/neocortex/white matter): 32 ratios
  already normalised to a reference mix. Public metadata do not unambiguously
  map channel labels to case/control, so this cohort is used conservatively to
  confirm detectability and distribution of the core mechanistic proteins, not
  to claim group-level causality.

Outputs:
  results/proteomics_PXD064519_core.csv
  results/proteomics_PXD064519_signatures.csv
  results/proteomics_PXD068312_detectability.csv
  results/proteomics_cross_layer_concordance.csv
"""
import os, numpy as np, pandas as pd
from scipy.stats import mannwhitneyu
import config as C

np.random.seed(C.SEED)
PROC, RES = C.DATA_PROC, C.RESULTS
BASE = C.DATA_RAW
P1_FILE = os.path.join(BASE, "PXD064519", "proteinGroups.txt")
P2_FILE = os.path.join(
    BASE, "PXD068312",
    "20240412_EVO_EVO_MVL_FAIMS_2CV_Endurance15_44min_P0705_DDA_TMTPro_Proteins.txt")
C.require(P1_FILE, "PXD064519 proteinGroups")


def geneset(path):
    return [x.strip().upper() for x in open(path) if x.strip()]


CORE = ["FDX1", "DLAT", "DLST", "LIAS", "LIPT1", "GPX4", "SLC7A11", "GCLC", "GCLM",
        "SLC3A2", "FTL", "FTH1", "ACLY", "CS", "PDHA1", "PDHB", "ACTB", "RAC1",
        "GLS", "NFE2L2"]


def rows_for_gene(df, gene):
    hit = df[df["GENE"].fillna("").str.split(";").apply(lambda gs: gene in gs)]
    return hit


# ============================================================ PXD064519
p1 = pd.read_csv(P1_FILE, sep="\t", low_memory=False)
groups = {
    "C": [f"LFQ intensity C{i:02d}" for i in range(1, 11)],
    "NS": [f"LFQ intensity NS{i:02d}" for i in range(1, 8)],
    "S": [f"LFQ intensity S{i:02d}" for i in range(1, 8)],
}
# log2 LFQ (0 = missing -> NaN)
log = {}
for g, cols in groups.items():
    arr = p1[cols].to_numpy(float).copy()
    arr[arr == 0] = np.nan
    log[g] = np.log2(arr)

core_rows = []
for gene in CORE:
    idx = rows_for_gene(p1, gene).index
    if len(idx) == 0:
        core_rows.append({"gene": gene, "detected": False})
        continue
    vals = {g: np.nanmedian(log[g][idx], axis=0) for g in log}   # per-sample median
    rec = {"gene": gene, "detected": True,
           "n_C": int(np.sum(~np.isnan(vals["C"]))),
           "n_S": int(np.sum(~np.isnan(vals["S"]))),
           "n_NS": int(np.sum(~np.isnan(vals["NS"])))}
    for target in ("S", "NS"):
        a = vals[target][~np.isnan(vals[target])]
        b = vals["C"][~np.isnan(vals["C"])]
        if len(a) >= 3 and len(b) >= 3:
            rec[f"log2diff_{target}_vs_C"] = float(a.mean() - b.mean())
            try:
                rec[f"p_{target}_vs_C"] = mannwhitneyu(a, b).pvalue
            except ValueError:
                rec[f"p_{target}_vs_C"] = np.nan
        else:
            rec[f"log2diff_{target}_vs_C"] = np.nan
            rec[f"p_{target}_vs_C"] = np.nan
    core_rows.append(rec)
core_df = pd.DataFrame(core_rows)
core_df.to_csv(os.path.join(RES, "proteomics_PXD064519_core.csv"), index=False)

# protein-level signature scores (same mean-of-log2 recipe, observed subset)
sig_def = {
    "cupro": geneset(os.path.join(C.DATA_REF, "genesets", "cuproptosis_geneset.txt")),
    "disulf": geneset(os.path.join(C.DATA_REF, "genesets", "disulfidptosis_geneset.txt")),
    "FR": geneset(os.path.join(C.DATA_REF, "genesets", "ferroptosis_resistance_geneset.txt")),
    "LDAM": geneset(C.LDAM_GENESET),
}
sig_rows = []
for name, genes in sig_def.items():
    # observed protein rows for any signature gene
    idx = []
    for g in genes:
        idx.extend(rows_for_gene(p1, g).index.tolist())
    idx = list(dict.fromkeys(idx))
    if not idx:
        continue
    for grp in ("C", "NS", "S"):
        per_sample = np.nanmean(log[grp][idx], axis=0)
        sig_rows.append({"signature": name, "group": grp,
                         "mean_protein_score": np.nanmean(per_sample),
                         "n_genes_observed": len(idx)})
sig_df = pd.DataFrame(sig_rows)
sig_df.to_csv(os.path.join(RES, "proteomics_PXD064519_signatures.csv"), index=False)

# ============================================================ PXD068312
p2 = pd.read_csv(P2_FILE, sep="\t", low_memory=False)
ratio_cols = [c for c in p2.columns if c.startswith("Abundance Ratio")]
det_rows = []
for gene in CORE:
    hit = p2[p2["Gene Symbol"].fillna("") == gene]
    if len(hit) == 0:
        det_rows.append({"gene": gene, "detected": False})
        continue
    vals = hit[ratio_cols].to_numpy(float)
    det_rows.append({"gene": gene, "detected": True,
                     "n_protein_groups": len(hit),
                     "median_ratio": np.nanmedian(vals),
                     "q25": np.nanpercentile(vals, 25),
                     "q75": np.nanpercentile(vals, 75)})
det_df = pd.DataFrame(det_rows)
det_df.to_csv(os.path.join(RES, "proteomics_PXD068312_detectability.csv"), index=False)

# ============================================================ cross-layer
# No a-priori up/down expectation is imposed on the BULK tissue: the sclerotic
# hippocampus loses neurons and gains glia, so bulk TCA/mitochondrial proteins
# (largely neuron-rich) move with cell composition, not with microglial biology.
# We report the observed direction and the measurement layer; the microglial
# intracellular mechanism is tested only on purified single-cell data.
layer_rows = []
for _, r in core_df.iterrows():
    d = r.get("log2diff_S_vs_C", np.nan)
    if not pd.isna(d):
        layer_rows.append({
            "gene": r["gene"],
            "protein_layer": "bulk hippocampal tissue",
            "observed_direction_S_vs_C": "up" if d > 0 else "down",
            "log2diff": d,
            "p": r.get("p_S_vs_C", np.nan),
            "interpretation": "bulk composition (neuron loss / glial remodeling); "
                              "not a microglial intracellular readout"})
conc = pd.DataFrame(layer_rows)
conc.to_csv(os.path.join(RES, "proteomics_cross_layer_concordance.csv"), index=False)

print("=== PXD064519 core proteins (S vs C) ===")
print(core_df[["gene", "detected", "log2diff_S_vs_C", "p_S_vs_C"]].to_string(index=False))
print("\n=== PXD068312 detectability ===")
print(det_df.to_string(index=False))
if len(conc):
    print("\n=== bulk protein direction (S vs C; composition-aware, no imposed expectation) ===")
    print(conc[["gene", "observed_direction_S_vs_C", "log2diff", "p"]].to_string(index=False))
    print("\nNote: bulk hippocampal changes reflect neuron loss / glial remodeling; the")
    print("microglial intracellular FR-cupro mechanism is established on purified scRNA.")
