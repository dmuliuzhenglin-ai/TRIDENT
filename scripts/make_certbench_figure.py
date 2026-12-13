# -*- coding: utf-8 -*-
"""Publication-grade figure for the certification benchmark (2x2)."""
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from demos.certbench import run_certification_experiment

FIG = r"D:\LDAM_Metabolism\figures"
os.makedirs(FIG, exist_ok=True)

with open(r"D:\LDAM_Metabolism\results\certbench_summary.json") as f:
    summ = json.load(f)
one = run_certification_experiment(n=600, sigma=3.0, tolerance=0.06, seed=0)

plt.rcParams.update({"font.size": 9, "axes.spines.top": False,
                     "axes.spines.right": False, "figure.dpi": 150})
fig, ax = plt.subplots(2, 2, figsize=(11, 8.5))
COL = {"single": "#2c7fb8", "rashomon": "#d95f0e", "structural": "#31a354"}

# A. mean AUC with SD
names = ["single", "rashomon", "structural"]
labels = ["Single model", "Rashomon FM (infimum)", "Structural sharp"]
means = [summ[f"auc_{n}"]["mean"] for n in names]
sds = [summ[f"auc_{n}"]["sd"] for n in names]
bars = ax[0, 0].bar(labels, means, yerr=sds, capsize=4,
                    color=[COL[n] for n in names], alpha=0.9)
ax[0, 0].set_ylim(0.75, 0.98)
ax[0, 0].set_ylabel("AUC for misassignment")
ax[0, 0].set_title("A. Discrimination (50 replicates, mean $\\pm$ SD)")
for b, m in zip(bars, means):
    ax[0, 0].text(b.get_x() + b.get_width() / 2, m + 0.005, f"{m:.3f}",
                   ha="center", fontsize=9)
ax[0, 0].tick_params(axis="x", rotation=12)

# B. rho sensitivity
sens = pd.read_csv(r"D:\LDAM_Metabolism\results\certbench_rho_sensitivity.csv")
ax[0, 1].plot(sens.rho, sens.auc_single, "o-", color=COL["single"],
              label="Single model")
ax[0, 1].plot(sens.rho, sens.auc_rashomon, "s-", color=COL["rashomon"],
              label="Rashomon FM")
ax[0, 1].plot(sens.rho, sens.auc_structural, "^--", color=COL["structural"],
              label="Structural sharp")
ax[0, 1].set_xlabel("L1 budget $\\rho$")
ax[0, 1].set_ylabel("AUC")
ax[0, 1].set_title("B. Robustness to the ambiguity budget")
ax[0, 1].legend(frameon=False, fontsize=8)

# C. margin erosion scatter
ms = one["margins"]
ax[1, 0].scatter(ms["single"], ms["rashomon"], s=18, alpha=0.7,
                 color=COL["rashomon"], label="Rashomon FM")
ax[1, 0].scatter(ms["single"], ms["structural"], s=18, alpha=0.7,
                 color=COL["structural"], marker="^", label="Structural sharp")
lims = [-0.6, 1.0]
ax[1, 0].plot(lims, lims, "k--", lw=1, label="no erosion")
ax[1, 0].set_xlim(lims)
ax[1, 0].set_ylim(lims)
ax[1, 0].set_xlabel("Single-model margin")
ax[1, 0].set_ylabel("Certified margin")
ax[1, 0].set_title("C. Margin erosion over the admitted set")
ax[1, 0].legend(frameon=False, fontsize=8)

# D. misassignment rate by margin quintile for each method
err = one["error_flag"]
q = np.arange(1, 6)
ax[1, 1].plot(q, [0] * 5, alpha=0)  # placeholder for axis
for n, mk in [("single", "o-"), ("rashomon", "s-"), ("structural", "^-")]:
    m = ms[n]
    bins = pd.qcut(m, 5, labels=False, duplicates="drop")
    rates = [err[bins == j].mean() if (bins == j).sum() else np.nan
             for j in np.unique(bins)]
    ax[1, 1].plot(np.arange(1, len(rates) + 1), np.array(rates) * 100, mk,
                  color=COL[n], label=labels[names.index(n)])
ax[1, 1].set_xlabel("Margin quintile (low to high)")
ax[1, 1].set_ylabel("Misassignment rate (%)")
ax[1, 1].set_title("D. Error falls with certified margin")
ax[1, 1].legend(frameon=False, fontsize=8)

fig.tight_layout()
for ext in ("pdf", "png"):
    fig.savefig(os.path.join(FIG, f"Figure_certbench.{ext}"),
                bbox_inches="tight")
print("saved Figure_certbench.pdf/.png")
