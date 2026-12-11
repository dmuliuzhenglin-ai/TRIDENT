# -*- coding: utf-8 -*-
"""WP7 driver: microglial GRN/regulon and intercellular ligand-receptor network."""
import os, sys, numpy as np, pandas as pd
import config as C
from demos.signatures import cp10k_log1p
from demos.networkinference import (build_regulon, tf_program_links,
                                     lr_communication, CURATED_LR)

SRC = C.GSE138852_DIR
C.require(C.GSE138852_COUNTS, "GSE138852 dataset")
counts = pd.read_csv(os.path.join(SRC, "GSE138852_counts.csv.gz"),
                     index_col=0)           # genes x cells
cov = pd.read_csv(os.path.join(SRC, "GSE138852_covariates.csv.gz")
                  ).set_index("Unnamed: 0")
counts = counts.T                          # cells x genes
lib_size = counts.sum(axis=1)

labels = cov.loc[counts.index, "oupSample.cellType"]
mg_cells = labels[labels == "mg"].index
print("microglia cells:", len(mg_cells))

# -------------------------------------------------- 1. microglial GRN
mg_log = cp10k_log1p(counts.loc[mg_cells], library_size=lib_size.loc[mg_cells])
TF_LIST = ["NFE2L2", "MTF1", "RELA", "STAT1", "STAT3", "HIF1A", "SP1", "JUN",
           "FOS", "PPARG", "ATF4", "XBP1", "IRF1", "IRF8"]
regulon = build_regulon(mg_log, TF_LIST)
regulon.to_csv(os.path.join(C.RESULTS, "wp7_grn_regulon.csv"), index=False)
print("regulon edges:", len(regulon), "across TFs:",
      regulon["tf"].nunique() if len(regulon) else 0)

# -------------------------------------------------- 2. TF -> program links
dec = pd.read_csv(os.path.join(C.DATA_PROC, "decision_model_human.csv")
                  ).set_index("barcode")
prog_cols = [c for c in ["FR_score", "L_cupro", "P_cupro", "cuproptosis_score",
                         "disulfidptosis_score"] if c in dec.columns]
links = tf_program_links(mg_log, dec.loc[mg_cells, prog_cols], TF_LIST)
links.to_csv(os.path.join(C.RESULTS, "wp7_grn_tf_program_links.csv"), index=False)
print("\n=== TF -> program links (FDR<=0.05) ===")
sig = links[links["fdr"] <= 0.05]
print(sig.pivot_table(index="tf", columns="program", values="spearman")
      .round(3).to_string())

# -------------------------------------------------- 3. LR communication
lr_genes = sorted({g for pair in CURATED_LR for g in pair})
lr_genes = [g for g in lr_genes if g in counts.columns]
full_lr = cp10k_log1p(counts[lr_genes], library_size=lib_size)
comm = lr_communication(full_lr, labels, focus="mg", n_perm=300, seed=C.SEED)
comm.to_csv(os.path.join(C.RESULTS, "wp7_lr_communication.csv"), index=False)
print("\n=== Significant LR interactions (perm_p<=0.05), top 25 ===")
top = comm[comm["perm_p"] <= 0.05].sort_values("score", ascending=False)
print(top.head(25).to_string(index=False))
print("\ntotal LR rows:", len(comm), "significant:", len(top))
