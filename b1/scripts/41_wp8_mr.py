# -*- coding: utf-8 -*-
"""WP8 driver: validate MR/coloc engine (synthetic) and document real path."""
import os, sys, pandas as pd
import config as C
from demos import mendelian as M

# ---- software validation on a known-causal synthetic instrument ----
dat = M.synthetic_demo(n=20, true_effect=0.5, seed=C.SEED)
h = M.harmonize(dat)
summ = M.mr_summary(h)
summ.to_csv(os.path.join(C.RESULTS, "wp8_mr_synthetic_estimates.csv"),
            index=False)
q = summ.attrs["Q"]
print("=== MR estimates on synthetic instrument (true effect = 0.5) ===")
print(summ.to_string(index=False))
print(f"Cochran Q={q[0]:.3f} df={q[1]} p={q[2]:.3f}")

coloc = M.coloc_abf(h["beta.exposure"], h["se.exposure"],
                    h["beta.outcome"], h["se.outcome"])
coloc.to_csv(os.path.join(C.RESULTS, "wp8_coloc_synthetic.csv"), index=False)
print("\n=== colocalisation (synthetic) ===")
print(coloc.to_string(index=False))

loo = M.leave_one_out(h["beta.exposure"], h["beta.outcome"],
                      h["se.outcome"])
loo.to_csv(os.path.join(C.RESULTS, "wp8_mr_leave_one_out.csv"), index=False)
print("\n=== leave-one-out IVW range ===")
print("b range:", round(loo.b.min(), 3), round(loo.b.max(), 3))

# ---- real-data path documentation (no fabricated outcome betas) ----
note = pd.DataFrame([{
    "status": "engine validated on synthetic data; real run pending GWAS access",
    "exposure_instruments": "rs1175550(SMIM1), rs2769264, rs2769270 (Evans/QIMR)",
    "outcome_needed": "two-sample outcome GWAS summary (e.g. epilepsy ILAE)",
    "access": "OpenGWAS requires token; full summary files downloadable separately",
    "rule": "never infer outcome betas; supply real harmonised summary statistics",
}])
note.to_csv(os.path.join(C.RESULTS, "wp8_mr_real_data_note.csv"), index=False)
print("\nReal-data note written.")
