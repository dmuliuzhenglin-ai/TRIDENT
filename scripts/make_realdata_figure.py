# -*- coding: utf-8 -*-
"""Publication figure: structural certification on real public cohorts."""
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from demos.realdata import (
    load_gene_by_cell_csv, align_labels, real_certification,
    condition_consistency)

plt.rcParams.update({
    "font.size": 9,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linewidth": 0.6,
    "figure.dpi": 200,
})

# ---- human (re-run, fast)
counts = load_gene_by_cell_csv(
    r"D:\LDAM_Metabolism\data\processed\scfea_input_microglia.csv")
meta = pd.read_csv(r"D:\LDAM_Metabolism\data\processed\microglia_metadata.csv")
common, labels = align_labels(counts, meta, label_cols=["stratum"])
hres = real_certification(counts.loc[common],
                          rho_grid=(0.30, 0.50, 0.70, 0.90))
h = hres["per_rho"]
strat = condition_consistency(hres["boxes"], 0.30,
                              labels["stratum"], "stratum")

# ---- mouse (saved per-rho; time-point values from the certification run)
m = pd.read_csv(r"D:\LDAM_Metabolism\results\mouse_certification.csv")
mouse_time = pd.DataFrame({
    "time": ["Uninjured", "1dpi", "3dpi", "7dpi"],
    "certified_fraction": [0.493, 0.461, 0.373, 0.432]})

fig, axes = plt.subplots(1, 2, figsize=(9.2, 3.6))

# A: certified fraction vs budget, both cohorts
ax = axes[0]
ax.plot(h["rho"], h["certified_fraction"], "o-", color="#1f6f8b",
        label="Human GSE138852 (n=449)")
ax.plot(m["rho"], m["certified_fraction"], "s-", color="#c1440e",
        label="Mouse GSE162610 (n=19,817)")
ax.set_xlabel(r"Structural budget $\rho$")
ax.set_ylabel("Certified fraction")
ax.set_title("A. Structural certification on real cohorts", loc="left")
ax.legend(frameon=False, fontsize=8)

# B: external condition consistency at rho = 0.30
ax = axes[1]
x_h = np.arange(len(strat))
ax.bar(x_h - 0.2, strat["certified_fraction"], width=0.4,
       color="#1f6f8b", label="Human LDAM stratum")
x_m = np.arange(len(mouse_time)) + len(strat) + 0.6
ax.bar(x_m, mouse_time["certified_fraction"], width=0.4,
       color="#c1440e", label="Mouse injury time")
ax.set_xticks(np.concatenate([x_h - 0.2, x_m]))
ax.set_xticklabels(list(strat["stratum"]) + list(mouse_time["time"]),
                   rotation=30, ha="right", fontsize=8)
ax.set_ylabel("Certified fraction (rho = 0.30)")
ax.set_title("B. Consistency with experimental conditions", loc="left")
ax.legend(frameon=False, fontsize=8)

fig.tight_layout()
out_pdf = r"D:\LDAM_Metabolism\figures\Figure_realdata.pdf"
out_png = r"D:\LDAM_Metabolism\figures\Figure_realdata.png"
fig.savefig(out_pdf)
fig.savefig(out_png)
print("saved", out_pdf, "and", out_png)
