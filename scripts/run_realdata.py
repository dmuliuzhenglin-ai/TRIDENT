# -*- coding: utf-8 -*-
"""Driver: run IPFA structural certification on real GSE138852 microglia."""
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

import pandas as pd

from demos.realdata import (
    load_gene_by_cell_csv, align_labels, real_certification,
    condition_consistency)

COUNTS = r"D:\LDAM_Metabolism\data\processed\scfea_input_microglia.csv"
META = r"D:\LDAM_Metabolism\data\processed\microglia_metadata.csv"
OUT = r"D:\LDAM_Metabolism\results"

counts = load_gene_by_cell_csv(COUNTS)
meta = pd.read_csv(META)
print(f"counts: {counts.shape[0]} cells x {counts.shape[1]} genes")

common, labels = align_labels(
    counts, meta, label_cols=["condition", "stratum"])
counts = counts.loc[common]
print(f"aligned on {len(common)} shared barcodes")

res = real_certification(counts, rho_grid=(0.30, 0.50, 0.70, 0.90))
print("\n=== per-rho summary ===")
print(res["per_rho"].round(3).to_string(index=False))

for rho in (0.30, 0.90):
    print(f"\n=== condition consistency @rho={rho} ===")
    print(condition_consistency(
        res["boxes"], rho, labels["condition"], "condition")
        .round(3).to_string(index=False))
    print(f"--- stratum consistency @rho={rho} ---")
    print(condition_consistency(
        res["boxes"], rho, labels["stratum"], "stratum")
        .round(3).to_string(index=False))

res["per_rho"].to_csv(os.path.join(OUT, "realdata_certification.csv"),
                      index=False)
print("\nsaved results/realdata_certification.csv")
