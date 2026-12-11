# -*- coding: utf-8 -*-
"""
21_spatial_tradeoff.py
WP3 spatial statistics on the 54,809 in-tissue spots, computed per section so
between-section batch effects do not inflate the result:

  1. spot-level trade-off: within each section, Spearman FR vs cuproptosis /
     disulfidptosis, and a median-split odds ratio (Fisher exact);
  2. Moran's I spatial autocorrelation for every score, using a symmetric KNN
     (k=6) row-standardised weight on the spot coordinates, with 999
     permutation add-one p-values;
  3. colocalisation: FR-high & cuproptosis-high ("double-high") spots vs the
     microglia enrichment score (Mann-Whitney), i.e. do the trade-off spots sit
     in microglia-rich regions.

All numbers are computed; nothing is simulated. Spot-level inference is
descriptive (spots nested in few donors) and is reported as effect sizes.

Outputs
-------
results/spatial_tradeoff.csv
results/spatial_morans_I.csv
results/spatial_colocalization.csv
"""
from __future__ import annotations
import os
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, fisher_exact, mannwhitneyu
from sklearn.neighbors import NearestNeighbors

import config as C

ALL_SCORES = ["LDAM", "FR", "cuproptosis", "disulfidptosis", "microglia"]
DEATH = ["cuproptosis", "disulfidptosis"]
KNN_K = 6
N_PERM = 999
rng = np.random.default_rng(C.SEED)


def build_weights(coords):
    nn = NearestNeighbors(n_neighbors=KNN_K).fit(coords)
    A = nn.kneighbors_graph(coords, mode="connectivity")
    A = ((A + A.T) > 0).astype(float)          # symmetric adjacency
    A.setdiag(0)
    rs = np.asarray(A.sum(axis=1)).ravel()
    A = A.multiply(1.0 / rs[:, None]).tocsr()   # row-standardised
    return A


def moran(x, W):
    z = x - x.mean()
    S0 = W.sum()
    return (len(x) / S0) * (z @ (W @ z)) / (z @ z)


def moran_perm(x, W):
    I = moran(x, W)
    cnt = 0
    for _ in range(N_PERM):
        xp = x[rng.permutation(len(x))]
        if abs(moran(xp, W)) >= abs(I):
            cnt += 1
    return I, (1 + cnt) / (N_PERM + 1)


def main():
    spots = pd.read_csv(os.path.join(C.DATA_PROC, "spatial_per_spot.csv"))
    trade_rows, moran_rows, colo_rows = [], [], []

    for sample, s in spots.groupby("sample"):
        s = s.reset_index(drop=True)
        coords = s[["x", "y"]].to_numpy()
        W = build_weights(coords)

        info = {"sample": sample, "species": s.loc[0, "species"],
                "group": s.loc[0, "group"], "treatment": s.loc[0, "treatment"],
                "n_spots": len(s)}

        # 1. trade-off within section
        for d in DEATH:
            rho, p = spearmanr(s["FR_score"], s[d + "_score"])
            fr_hi = s["FR_score"] >= s["FR_score"].median()
            d_hi = s[d + "_score"] >= s[d + "_score"].median()
            tab = [[int((fr_hi & d_hi).sum()), int((fr_hi & ~d_hi).sum())],
                   [int((~fr_hi & d_hi).sum()), int((~fr_hi & ~d_hi).sum())]]
            OR, fp = fisher_exact(tab)
            trade_rows.append({**info, "death": d, "spearman_rho": rho,
                               "spearman_p": p, "odds_ratio": OR, "fisher_p": fp})

        # 2. Moran's I for all scores
        for sc in ALL_SCORES:
            I, mp = moran_perm(s[sc + "_score"].to_numpy(float), W)
            moran_rows.append({**info, "score": sc, "moran_I": I, "perm_p": mp})

        # 3. double-high colocalisation with microglia
        fr_hi = s["FR_score"] >= s["FR_score"].median()
        cu_hi = s["cuproptosis_score"] >= s["cuproptosis_score"].median()
        dh = fr_hi & cu_hi
        mg = s["microglia_score"]
        if dh.sum() and (~dh).sum():
            u, up = mannwhitneyu(mg[dh], mg[~dh])
            colo_rows.append({**info, "n_double_high": int(dh.sum()),
                              "microglia_med_double_high": mg[dh].median(),
                              "microglia_med_other": mg[~dh].median(),
                              "mw_p": up})
        print(f"{sample} {info['group']} {info['treatment']} n={len(s)}")

    tdf = pd.DataFrame(trade_rows)
    mdf = pd.DataFrame(moran_rows)
    cdf = pd.DataFrame(colo_rows)
    tdf.to_csv(os.path.join(C.RESULTS, "spatial_tradeoff.csv"), index=False)
    mdf.to_csv(os.path.join(C.RESULTS, "spatial_morans_I.csv"), index=False)
    cdf.to_csv(os.path.join(C.RESULTS, "spatial_colocalization.csv"), index=False)

    print("\n=== within-section trade-off (median across sections) ===")
    print(tdf.groupby(["species", "death"])[["spearman_rho", "odds_ratio"]]
          .median().round(3).to_string())

    print("\n=== rat Stage progression: median per-section FR-cupro rho ===")
    rat = tdf[(tdf.species == "rat") & (tdf.death == "cuproptosis")]
    print(rat.groupby(["group", "treatment"])["spearman_rho"].median().round(3)
          .to_string())

    print("\n=== Moran's I median by score ===")
    print(mdf.groupby("score")["moran_I"].median().round(3).to_string())
    print("\n=== double-high spots sit in higher-microglia regions? ===")
    print(cdf[["sample", "microglia_med_double_high", "microglia_med_other", "mw_p"]]
          .round(4).to_string(index=False))
    print("\nSaved spatial trade-off / Moran / colocalization tables.")


if __name__ == "__main__":
    main()
