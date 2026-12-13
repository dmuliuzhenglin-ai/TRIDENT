# -*- coding: utf-8 -*-
"""Journal-grade 2x2 figure for the four advanced methodological directions."""
import sys
sys.path.insert(0, r"D:\LDAM_Metabolism")

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import torch
from demos import (cp10k_log1p, score_signatures, DeathDecision,
                   structural_sharp_set, DifferentiableSharpLayer,
                   falsification_frontier, mondrian_conformal,
                   sequential_experiment_plan, random_experiment_plan)
from demos.signatures import DEFAULT_SIGNATURES

SAMPLE = r"D:\LDAM_Metabolism\DeMoS_github\examples\sample_expression.csv"
OUT = r"D:\LDAM_Metabolism\figures\Figure_IPFA_advanced.pdf"
counts = pd.read_csv(SAMPLE, index_col=0)

# reference liabilities
log0 = cp10k_log1p(counts)
sc0 = score_signatures(log0, DEFAULT_SIGNATURES).rename(columns={
    "cupro_score": "cuproptosis_score",
    "disulf_score": "disulfidptosis_score"})
sc0["LDAM_score"] = 0.0
dm = DeathDecision(); dm.fit(sc0)
L = dm.liabilities()

fig, axes = plt.subplots(2, 2, figsize=(11, 8.2))

# ---- A: identifiability-aware learning width curve
X = log0.to_numpy(float)
layer = DifferentiableSharpLayer(n_features=X.shape[1], rho=0.30, seed=0)
layer.fit(X, epochs=200, lr=0.02, w_anchor=1.0)
hist = pd.DataFrame(layer.history_)
ax = axes[0, 0]
ax.plot(hist["epoch"], hist["width"], color="#34495e", lw=1.6)
ax.set_xlabel("Epoch"); ax.set_ylabel("Soft box width")
ax.set_title("A. Learning for identifiability")

# ---- B: falsification frontier (multinomial bootstrap liabilities)
rng = np.random.default_rng(0)
Xc = counts.to_numpy(float); lib = Xc.sum(1)
L_boot = []
for _ in range(20):
    res = np.zeros_like(Xc)
    for i in range(len(Xc)):
        res[i] = rng.multinomial(int(lib[i]), Xc[i] / Xc[i].sum())
    bdf = pd.DataFrame(res, index=counts.index, columns=counts.columns)
    le = cp10k_log1p(bdf)
    bs = score_signatures(le, DEFAULT_SIGNATURES).rename(columns={
        "cupro_score": "cuproptosis_score",
        "disulf_score": "disulfidptosis_score"})
    bs["LDAM_score"] = 0.0
    bm = DeathDecision(); bm.fit(bs)
    L_boot.append(bm.liabilities())
front = falsification_frontier(L, L_boot=np.stack(L_boot), confidence=0.9)
ax = axes[0, 1]
ax.plot(front["frontier"]["rho"], front["frontier"]["anchor_coverage"],
        "-o", ms=3, color="#c0392b")
ax.axvline(front["rho_star"], color="gray", ls="--", lw=1)
ax.axhline(0.9, color="#27ae60", ls=":", lw=1)
ax.set_xlabel(r"Budget $\rho$"); ax.set_ylabel("Anchor coverage")
ax.set_title("B. Falsification frontier")

# ---- C: Mondrian conditional coverage (self-consistent anchor labels)
sharp = structural_sharp_set(L, rho=0.30)
y = sharp[["P_cupro", "P_disulf", "P_ferro"]].to_numpy().argmax(1)
conf = np.where(sharp["P_ferro"] > 0.4, "high-FR", "other")
mon = mondrian_conformal(sharp, y, conf, alpha=0.1)
ax = axes[1, 0]
ax.bar(np.arange(len(mon)), mon["empirical_coverage"], color="#2980b9",
       width=0.6)
ax.axhline(0.9, color="#e67e22", ls="--", label="target 0.90")
ax.set_xticks(np.arange(len(mon))); ax.set_xticklabels(mon["group"])
ax.set_ylim(0, 1.05); ax.set_ylabel("Empirical coverage")
ax.set_title("C. Mondrian conditional coverage"); ax.legend(frameon=False)

# ---- D: sequential greedy vs random
g = sequential_experiment_plan(L, horizon=3, rho=0.30, seed=0)
r = random_experiment_plan(L, horizon=3, rho=0.30, seed=1)
ax = axes[1, 1]
ax.plot(g["step"], g["identified_fraction"], "-o", label="greedy VoI",
        color="#8e44ad")
ax.plot(r["step"], r["identified_fraction"], "--s", label="random",
        color="#7f8c8d")
ax.set_xlabel("Experiment step"); ax.set_ylabel("Identified fraction")
ax.set_ylim(-0.03, 1.05); ax.set_title("D. Sequential active learning")
ax.legend(frameon=False)

fig.tight_layout()
fig.savefig(OUT)
fig.savefig(OUT.replace(".pdf", ".png"), dpi=200)
print("rho_star:", front["rho_star"])
print(mon.to_string())
print("Saved:", OUT)
