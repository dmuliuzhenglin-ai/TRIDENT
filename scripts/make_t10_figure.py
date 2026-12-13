# -*- coding: utf-8 -*-
"""Publication-grade figure for theorem T10 (shared-confounding blind spot)."""
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from demos.certbench import confounding_stress_test

FIG = r"D:\LDAM_Metabolism\figures"
os.makedirs(FIG, exist_ok=True)

SEEDS = range(6)
curves, rash_cw, boot_rho = [], [], []
for s in SEEDS:
    out = confounding_stress_test(
        n=400, sigma=3.0, tolerance=0.08, cv=4, seed=s,
        rho_grid=(0.30, 0.45, 0.60, 0.75, 0.90, 1.00))
    curves.append(out["stress_curve"])
    rash_cw.append(out["rashomon_confident_wrong"])
    boot_rho.append(out["rho_bootstrap"])

rho = curves[0]["rho"].to_numpy()
cw = np.vstack([c["confident_wrong"].to_numpy() for c in curves]).mean(0)
cf = np.vstack([c["certified_fraction"].to_numpy() for c in curves]).mean(0)
cw_sd = np.vstack([c["confident_wrong"].to_numpy() for c in curves]).std(0)
mean_boot = float(np.mean(boot_rho))
mean_rash = float(np.mean(rash_cw))

plt.rcParams.update({"font.size": 10, "axes.spines.top": False,
                     "axes.spines.right": False, "figure.dpi": 150})
fig, ax = plt.subplots(1, 2, figsize=(11, 4.4))
GREEN, ORANGE, PURPLE = "#31a354", "#d95f0e", "#756bb1"

# A. confident-but-wrong vs budget
ax[0].errorbar(rho, cw, yerr=cw_sd, marker="o", color=GREEN, capsize=3,
               label="Structural sharp")
ax[0].axhline(mean_rash, color=ORANGE, ls="--", lw=1.5,
              label=f"Rashomon FM ({mean_rash:.2f})")
ax[0].axvline(mean_boot, color=PURPLE, ls=":", lw=1.8,
              label=f"Bootstrap $\\rho$ ({mean_boot:.2f})")
ax[0].set_xlabel("L1 budget $\\rho$")
ax[0].set_ylabel("Confident-but-wrong fraction")
ax[0].set_title("A. Resampling leaves the shared bias unanchored")
ax[0].legend(frameon=False, fontsize=8)

# B. coverage cost: certified fraction vs budget
ax[1].plot(rho, cf, marker="^", color=GREEN, label="Structural sharp")
ax[1].axvline(mean_boot, color=PURPLE, ls=":", lw=1.8,
              label=f"Bootstrap $\\rho$ ({mean_boot:.2f})")
ax[1].set_xlabel("L1 budget $\\rho$")
ax[1].set_ylabel("Fraction of cells certified")
ax[1].set_title("B. The wider, externally informed budget certifies fewer cells")
ax[1].legend(frameon=False, fontsize=8)

fig.tight_layout()
for ext in ("pdf", "png"):
    fig.savefig(os.path.join(FIG, f"Figure_T10_confounding.{ext}"),
                bbox_inches="tight")
print("saved Figure_T10_confounding.pdf/.png")
print(f"mean bootstrap rho={mean_boot:.3f} mean rashomon cw={mean_rash:.3f}")
print("confident-wrong curve:", np.round(cw, 3))
