# -*- coding: utf-8 -*-
import sys, numpy as np
sys.path.insert(0, r"D:\LDAM_Metabolism")
from demos.icp import icp, structural_counterfactual

rng = np.random.default_rng(1)
frames_X, frames_y, frames_e = [], [], []
for e in range(2):
    m = 200
    # environment shifts the causal variable's distribution (a do-intervention)
    xc = rng.normal(loc=(0.0 if e == 0 else 1.5), size=m)
    # environment also shifts an irrelevant variable, which never enters y
    xs = rng.normal(loc=(0.0 if e == 0 else 2.0), size=m)
    # structural equation is INVARIANT: same coefficient, same noise across envs
    y = 1.0 * xc + rng.normal(scale=0.5, size=m)
    frames_X.append(np.column_stack([xc, xs]))
    frames_y.append(y)
    frames_e.append(np.full(m, e))

X = np.vstack(frames_X)
y = np.concatenate(frames_y)
env = np.concatenate(frames_e)
names = ["x_causal", "x_shift"]

table, parents = icp(X, y, env, names, alpha=0.05)
print(table.to_string(index=False))
print("method:", table.attrs["method"], "| empty accepted:",
      table.attrs["empty_set_accepted"])
print("estimated parents:", parents)

cf = structural_counterfactual(X, y, names, parents, "x_causal", [-1.0, 0.0, 1.0])
print(cf.to_string(index=False))

assert "x_causal" in parents, "failed to recover invariant cause"
assert "x_shift" not in parents, "falsely kept environment-specific variable"
assert cf["identified"].all() and cf["ace"].is_monotonic_increasing
print("SMOKE OK")
