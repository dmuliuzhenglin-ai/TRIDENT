# -*- coding: utf-8 -*-
"""Journal-grade figure for the IPFA decision layer and data-driven ambiguity.
Panel A: bootstrap anchor L1 error with the calibrated rho vs the hand-set rho.
Panel B: per-cell Gamma-minimax worst-case loss under the calibrated budget."""
import sys
sys.path.insert(0, r"D:\LDAM_Metabolism")

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from demos.signatures import DEFAULT_SIGNATURES
from demos.model import softmax, DEATH_MODES
from demos import (cp10k_log1p, score_signatures, DeathDecision,
                   structural_sharp_set, robust_decision)

SAMPLE = r"D:\LDAM_Metabolism\DeMoS_github\examples\sample_expression.csv"
OUT_PDF = r"D:\LDAM_Metabolism\figures\Figure_IPFA_decision.pdf"
N_BOOT = 60
CONF = 0.9
HAND_RHO = 0.30

counts = pd.read_csv(SAMPLE, index_col=0)
X = counts.to_numpy(float)
n, G = X.shape
lib = X.sum(1)
rng = np.random.default_rng(7)


def _anchor_liabilities(cdf):
    log_expr = cp10k_log1p(cdf)
    scored = score_signatures(log_expr, DEFAULT_SIGNATURES).rename(columns={
        "cupro_score": "cuproptosis_score",
        "disulf_score": "disulfidptosis_score"})
    scored["LDAM_score"] = 0.0
    m = DeathDecision()
    m.fit(scored)
    return m.liabilities()


L_ref = _anchor_liabilities(counts)
P_ref = softmax(L_ref)

dev = np.zeros((N_BOOT, n))
for b in range(N_BOOT):
    Xb = np.zeros_like(X)
    for i in range(n):
        Xb[i] = rng.multinomial(int(lib[i]), X[i] / X[i].sum())
    cdf = pd.DataFrame(Xb, index=counts.index, columns=counts.columns)
    Pb = softmax(_anchor_liabilities(cdf))
    dev[b] = np.abs(Pb - P_ref).sum(1)

rho_cal = float(np.quantile(dev, CONF))

# Panel B decisions under the calibrated budget
sharp = structural_sharp_set(L_ref, rho=rho_cal)
rd = robust_decision(sharp)

action_color = {"cupro": "#1f6f8b", "disulf": "#2e8b57", "ferro": "#c1440e"}
bar_colors = [action_color[a] for a in rd["robust_action"]]

fig, axes = plt.subplots(1, 2, figsize=(10, 4.0))

ax = axes[0]
ax.boxplot([dev[:, i] for i in range(n)], showmeans=True,
           meanprops=dict(marker="D", markerfacecolor="white",
                          markeredgecolor="black", markersize=4),
           boxprops=dict(color="#1f6f8b"), medianprops=dict(color="#c1440e"),
           whiskerprops=dict(color="#1f6f8b"), capprops=dict(color="#1f6f8b"),
           flierprops=dict(marker=".", markersize=3, alpha=0.5))
ax.axhline(rho_cal, color="#c1440e", lw=1.4,
           label=f"Calibrated rho = {rho_cal:.3f} (90%)")
ax.axhline(HAND_RHO, color="grey", ls="--", lw=1.2,
           label=f"Hand-set rho = {HAND_RHO:.2f}")
ax.set_xlabel("Cell")
ax.set_ylabel("Anchor L1 error from bootstrap")
ax.set_title("Data-driven ambiguity calibration")
ax.legend(frameon=False, fontsize=8)

ax = axes[1]
xpos = np.arange(n)
ax.bar(xpos, rd["worst_case_loss"], color=bar_colors, width=0.7)
ax.axhline(0.5, color="grey", ls=":", lw=1.1, label="Abstention reference (0.5)")
ax.set_xlabel("Cell")
ax.set_ylabel("Worst-case expected loss")
ax.set_title("Gamma-minimax robust decision (calibrated rho)")
handles = [plt.Line2D([0], [0], color=c, lw=6) for c in action_color.values()]
ax.legend(handles, list(action_color.keys()), frameon=False, fontsize=8,
          loc="upper right")

fig.tight_layout()
fig.savefig(OUT_PDF)
fig.savefig(OUT_PDF.replace(".pdf", ".png"), dpi=200)

print("calibrated rho =", round(rho_cal, 4),
      "| hand-set rho =", HAND_RHO)
print("robust actions:", list(rd["robust_action"]))
print("mean worst-case loss:", round(float(rd["worst_case_loss"].mean()), 4))
print("Saved:", OUT_PDF)
