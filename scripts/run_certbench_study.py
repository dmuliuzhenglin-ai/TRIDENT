# -*- coding: utf-8 -*-
"""Driver: run the replicated certification benchmark and persist results."""
import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)
import pandas as pd

from demos.certbench import replicate_study, rho_sensitivity

OUT = r"D:\LDAM_Metabolism\results"
os.makedirs(OUT, exist_ok=True)

df, summary = replicate_study(n_reps=50, n=600, sigma=3.0, tolerance=0.06)
df.to_csv(os.path.join(OUT, "certbench_replicates.csv"), index=False)
with open(os.path.join(OUT, "certbench_summary.json"), "w") as f:
    json.dump(summary, f, indent=2)

# rho robustness across a budget grid
sens = rho_sensitivity(seed=0, n=600, sigma=3.0, tolerance=0.06)
sens.to_csv(os.path.join(OUT, "certbench_rho_sensitivity.csv"), index=False)

print(json.dumps(summary, indent=2))
print("\nRHO SENSITIVITY\n", sens.to_string(index=False))
