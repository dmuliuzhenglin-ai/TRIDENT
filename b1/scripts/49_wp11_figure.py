# -*- coding: utf-8 -*-
"""WP11 Figure13: real-GWAS MR (vector PDF + PNG)."""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

# Portable repo root (this script lives in <ROOT>/scripts).
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")
FIG = os.path.join(ROOT, "figures")
os.makedirs(FIG, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9,
    "axes.linewidth": 0.8, "axes.edgecolor": "#333333",
    "xtick.color": "#333333", "ytick.color": "#333333",
    "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.7,
    "figure.dpi": 120,
})
NAVY, TEAL, RED, GRAY = "#1f3a5f", "#2a8f8f", "#c0392b", "#7f8c8d"

est = pd.read_csv(os.path.join(RES, "wp11_mr_real_estimates.csv"))
coloc = pd.read_csv(os.path.join(RES, "wp11_mr_real_coloc.csv"))
instr = pd.read_csv(os.path.join(RES, "wp11_mr_real_instruments.csv"))
loo = pd.read_csv(os.path.join(RES, "wp11_mr_real_leave_one_out.csv"))

fig, axes = plt.subplots(2, 2, figsize=(11, 9))

# ---- Panel A: IVW estimates with 95% CI ----
ax = axes[0, 0]
iv = est[est["method"] == "IVW"].copy()
iv["label"] = iv["exposure"] + " → " + iv["outcome"]
iv = iv.sort_values(["exposure", "outcome"]).reset_index(drop=True)
y = np.arange(len(iv))[::-1]
ci = 1.96 * iv["se"]
colors = [RED if p < 0.05 else NAVY for p in iv["p"]]
ax.errorbar(iv["beta"], y, xerr=ci, fmt="o", color=NAVY, ecolor=GRAY,
            elinewidth=0.9, markersize=5, mfc="white", mec=NAVY, mew=1.2)
# recolor significant markers
for i, (yy, p) in enumerate(zip(y, iv["p"])):
    if p < 0.05:
        ax.plot(iv["beta"][i], yy, "o", color=RED, markersize=5, zorder=5)
ax.axvline(0, color="#222222", linewidth=1)
ax.set_yticks(y); ax.set_yticklabels(iv["label"], fontsize=7.5)
ax.set_xlabel("IVW causal estimate (β) ± 95% CI")
ax.set_title("A. Real-GWAS MR: IVW estimates (FinnGen R10)", loc="left",
             fontweight="bold", fontsize=10)

# ---- Panel B: T2D -> Epilepsy SNP scatter ----
ax = axes[0, 1]
d = instr[(instr["exposure"] == "T2D") & (instr["outcome"] == "G6_EPLEPSY")]
bx = d["beta.exposure"].to_numpy(); by = d["beta.outcome"].to_numpy()
sy = d["se.outcome"].to_numpy()
ax.errorbar(bx, by, yerr=1.96*sy, fmt="o", color=TEAL, ecolor="#c9d6df",
            elinewidth=0.7, markersize=5, mfc="white", mec=TEAL, mew=1.1)
b_ivw = iv[(iv["exposure"] == "T2D") & (iv["outcome"] == "G6_EPLEPSY")]["beta"].iloc[0]
xs = np.linspace(bx.min(), bx.max(), 50)
ax.plot(xs, b_ivw*xs, color=RED, linewidth=1.6, label=f"IVW slope={b_ivw:.3f}")
# Egger line
eg = est[(est["exposure"] == "T2D") & (est["outcome"] == "G6_EPLEPSY") &
         (est["method"] == "MR-Egger slope")]["beta"]
ax.axhline(0, color="#222222", linewidth=0.8); ax.axvline(0, color="#222222", linewidth=0.8)
ax.set_xlabel("SNP effect on T2D (β exposure)")
ax.set_ylabel("SNP effect on epilepsy (β outcome)")
ax.set_title("B. T2D → Epilepsy: SNP-level effects (n=49)", loc="left",
             fontweight="bold", fontsize=10)
ax.legend(frameon=False, loc="upper left", fontsize=8)

# ---- Panel C: coloc PP.H4 heatmap ----
ax = axes[1, 0]
pv = coloc.pivot(index="exposure", columns="outcome", values="PP.H4")
pv = pv.reindex(columns=["G6_EPLEPSY", "G6_STATUSEPI", "FE", "GE"])
mat = pv.to_numpy(dtype=float)
cmap = LinearSegmentedColormap.from_list("ygb", ["#f7fcfd", "#a6dbd4", "#0b6e7a"])
im = ax.imshow(mat, cmap=cmap, vmin=0, vmax=max(0.25, np.nanmax(mat)), aspect="auto")
ax.set_xticks(range(len(pv.columns))); ax.set_xticklabels(pv.columns, fontsize=8)
ax.set_yticks(range(len(pv.index))); ax.set_yticklabels(pv.index, fontsize=8)
for i in range(mat.shape[0]):
    for j in range(mat.shape[1]):
        v = mat[i, j]
        ax.text(j, i, f"{v:.3f}", ha="center", va="center", fontsize=7.5,
                color="#083033" if v < 0.13 else "white")
ax.set_title("C. Colocalization PP.H4 (low = no shared causal variant)",
             loc="left", fontweight="bold", fontsize=10)
ax.grid(False)
fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)

# ---- Panel D: leave-one-out T2D -> Epilepsy ----
ax = axes[1, 1]
ld = loo[(loo["exposure"] == "T2D") & (loo["outcome"] == "G6_EPLEPSY")].sort_values("excluded_snp")
xx = ld["excluded_snp"].to_numpy(); yy = ld["b"].to_numpy()
ee = 1.96 * ld["se"].to_numpy()
ax.errorbar(xx, yy, yerr=ee, fmt="o-", color=NAVY, ecolor="#c9d6df",
            elinewidth=0.7, markersize=4, linewidth=1)
ax.axhline(b_ivw, color=RED, linewidth=1.2, linestyle="--",
           label=f"full IVW={b_ivw:.3f}")
ax.axhline(0, color="#222222", linewidth=0.8)
ax.set_xlabel("Excluded SNP index"); ax.set_ylabel("IVW estimate after exclusion")
ax.set_title("D. Leave-one-out sensitivity: T2D → Epilepsy", loc="left",
             fontweight="bold", fontsize=10)
ax.legend(frameon=False, fontsize=8)

fig.tight_layout(pad=1.4)
pdf = os.path.join(FIG, "Figure13_WP11_real_GWAS_MR.pdf")
png = os.path.join(FIG, "Figure13_WP11_real_GWAS_MR.png")
fig.savefig(pdf, format="pdf", bbox_inches="tight")
fig.savefig(png, format="png", dpi=300, bbox_inches="tight")
print("saved", pdf, png)
