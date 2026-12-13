# -*- coding: utf-8 -*-
"""Journal-grade figure for partial-ID fate-commitment intervals.
Panel A: anchor probabilities and sharp bands along pseudotime.
Panel B: point and identified [t_lo, t_hi] commitment interval per fate."""
import sys
sys.path.insert(0, r"D:\LDAM_Metabolism")

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from demos import (cp10k_log1p, score_signatures, DeathDecision,
                   structural_sharp_set, infer_pseudotime,
                   bootstrap_commitment)
from demos.signatures import DEFAULT_SIGNATURES

SAMPLE = r"D:\LDAM_Metabolism\DeMoS_github\examples\sample_expression.csv"
OUT_PDF = r"D:\LDAM_Metabolism\figures\Figure_IPFA_commitment.pdf"

counts = pd.read_csv(SAMPLE, index_col=0)
log_expr = cp10k_log1p(counts)
scored = score_signatures(log_expr, DEFAULT_SIGNATURES).rename(columns={
    "cupro_score": "cuproptosis_score",
    "disulf_score": "disulfidptosis_score"})
scored["LDAM_score"] = 0.0
m = DeathDecision()
m.fit(scored)
L = m.liabilities()

pt = infer_pseudotime(L)
order = np.argsort(pt)
sharp = structural_sharp_set(L, rho=0.30)
ci = bootstrap_commitment(counts, n_boot=30, confidence=0.9, rho=0.30, seed=5)

colors = {"cupro": "#1f6f8b", "disulf": "#2e8b57", "ferro": "#c1440e"}

fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.0),
                         gridspec_kw={"width_ratios": [1.15, 1.0]})

ax = axes[0]
for fate in colors:
    p = sharp[f"P_{fate}"].to_numpy()[order]
    lo = sharp[f"sharp_lo_{fate}"].to_numpy()[order]
    hi = sharp[f"sharp_hi_{fate}"].to_numpy()[order]
    t = pt[order]
    ax.plot(t, p, "-", color=colors[fate], lw=1.6, label=fate)
    ax.fill_between(t, lo, hi, color=colors[fate], alpha=0.18)
ax.set_xlabel("Pseudotime")
ax.set_ylabel("Fate probability")
ax.set_title("Sharp bands along the trajectory")
ax.legend(frameon=False, fontsize=8)

ax = axes[1]
ypos = np.arange(len(ci))
for y, (_, r) in zip(ypos, ci.iterrows()):
    ax.plot([r["commitment_t_lo"], r["commitment_t_hi"]], [y, y],
            color=colors[r["fate"]], lw=5, solid_capstyle="butt", alpha=0.85)
    ax.plot(r["commitment_point"], y, "o", color="white",
            markeredgecolor="black", markersize=6)
ax.set_yticks(ypos)
ax.set_yticklabels(ci["fate"])
ax.set_xlim(0, 1)
ax.set_xlabel("Commitment time (pseudotime)")
ax.set_title("Partial-ID commitment interval")

fig.tight_layout()
fig.savefig(OUT_PDF)
fig.savefig(OUT_PDF.replace(".pdf", ".png"), dpi=200)
print(ci.to_string())
print("Saved:", OUT_PDF)
