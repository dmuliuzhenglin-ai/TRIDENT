# -*- coding: utf-8 -*-
import sys, numpy as np
sys.path.insert(0, r"D:\LDAM_Metabolism")
from demos.allocation import (biochemical_gates, constrained_allocation,
                              soft_allocation, compare_with_unconstrained)

rng = np.random.default_rng(0)
n = 120
Z = {k: rng.normal(size=n) for k in
     ["tca", "lipoyl", "gsh", "ppp", "cupro_g", "disulf_g", "FR", "ldam"]}
L = np.column_stack([Z["cupro_g"], Z["disulf_g"], -Z["FR"]])

G = biochemical_gates(Z)
print("gate shape:", G.shape, "empty feasible rows:", int((~G.any(1)).sum()))
print("feasible counts per mode:", G.mean(0).round(3))

res = constrained_allocation(L, Z)
print("max SLSQP vs analytic discrepancy:", res.attrs["max_slsqp_discrepancy"])
print("rows sum to 1:", np.allclose(res[["P_const_cupro", "P_const_disulf",
                                         "P_const_ferro"]].sum(1), 1))
print("soft allocation sums to 1:", np.allclose(soft_allocation(L, Z).sum(1), 1))

cmp = compare_with_unconstrained(L, Z)
print(cmp.to_string(index=False))
print("mean KL:", cmp.attrs["mean_kl_divergence"])
assert res.attrs["max_slsqp_discrepancy"] < 1e-4, "analytic/numerical mismatch"
print("SMOKE OK")
