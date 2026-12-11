# -*- coding: utf-8 -*-
"""
22_diagnose_spatial_sign.py
Diagnose why the rat Visium FR-cupro spot correlation is negative while the
purified single-cell correlation is positive. Visium spots contain multiple
cells, so spot-level correlations can be driven by spatial cell-type composition
rather than within-microglia coupling. Compute, per section:
  - marginal FR~cupro Spearman;
  - partial Spearman controlling for the microglia content (microglia score);
  - FR~microglia and cupro~microglia Spearman.
If the negative sign disappears after controlling microglia content, the sign
reversal is a spot-composition artefact, not a reversal of the within-cell trade-off.
"""
import os
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, pearsonr

import config as C


def partial_spearman(x, y, z):
    rx, ry, rz = x.rank().to_numpy(float), y.rank().to_numpy(float), z.rank().to_numpy(float)
    A = np.column_stack([np.ones(len(rx)), rz])
    bx, *_ = np.linalg.lstsq(A, rx, rcond=None)
    by, *_ = np.linalg.lstsq(A, ry, rcond=None)
    return pearsonr(rx - A @ bx, ry - A @ by)[0]


def main():
    spots = pd.read_csv(os.path.join(C.DATA_PROC, "spatial_per_spot.csv"))
    rows = []
    for sample, s in spots.groupby("sample"):
        fr, cu, mg = s["FR_score"], s["cuproptosis_score"], s["microglia_score"]
        marg = spearmanr(fr, cu)[0]
        part = partial_spearman(fr, cu, mg)
        h = s.iloc[0]
        rows.append({
            "sample": sample, "species": h["species"],
            "group": h["group"], "treatment": h["treatment"],
            "marginal_rho": marg,
            "partial_ctl_microglia": part,
            "FR_vs_microglia": spearmanr(fr, mg)[0],
            "cupro_vs_microglia": spearmanr(cu, mg)[0],
        })
    out = pd.DataFrame(rows)
    pd.set_option("display.width", 200)
    print(out.round(3).to_string(index=False))
    print("\n=== median by species ===")
    print(out.groupby("species")[["marginal_rho", "partial_ctl_microglia",
                                 "FR_vs_microglia", "cupro_vs_microglia"]]
          .median().round(3).to_string())
    out.to_csv(os.path.join(C.RESULTS, "spatial_sign_diagnostic.csv"), index=False)
    print("\nSaved -> results/spatial_sign_diagnostic.csv")


if __name__ == "__main__":
    main()
