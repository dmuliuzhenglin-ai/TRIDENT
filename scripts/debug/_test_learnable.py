# -*- coding: utf-8 -*-
import sys
sys.path.insert(0, r"D:\LDAM_Metabolism")
from demos import simulation as S
for sep in [0.6, 1.0, 1.4]:
    counts, labels, gl = S.simulate_scrna(seed=5, separation=sep)
    print(f"--- separation {sep} ---")
    print(S.benchmark_one(counts, labels, gl, seed=5).to_string(index=False))
