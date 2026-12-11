# -*- coding: utf-8 -*-
import os, sys, pandas as pd
sys.path.insert(0, r"D:\LDAM_Metabolism")
import config as C
from demos.robustness import permutation_null
mouse = pd.read_csv(os.path.join(C.DATA_PROC, "decision_model_external.csv"))
pn = permutation_null(mouse, "L_cupro", "FR_score", "sample_id",
                      n_perm=1000, seed=C.SEED)
pd.DataFrame({"null_value": pn["null_values"]}).to_csv(
    os.path.join(C.RESULTS, "wp7_permutation_null_distribution.csv"),
    index=False)
print("null n:", len(pn["null_values"]), "range:",
      pn["null_values"].min(), pn["null_values"].max(),
      "observed:", pn["observed"], "p:", pn["perm_p"])
