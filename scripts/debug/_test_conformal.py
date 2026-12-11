# -*- coding: utf-8 -*-
import sys, numpy as np
sys.path.insert(0, r"D:\LDAM_Metabolism")
from demos.conformal import group_split, conformal_predict, coverage_curve

rng = np.random.default_rng(2)
n_groups, per_group, k = 20, 50, 3
n = n_groups * per_group
groups = np.repeat(np.arange(n_groups), per_group)
y = rng.integers(0, k, size=n)

# build probabilities that favour the true class
logits = rng.normal(size=(n, k))
logits[np.arange(n), y] += 1.5
P = np.exp(logits - logits.max(1, keepdims=True))
P /= P.sum(1, keepdims=True)

# group split integrity
ci, ti = group_split(groups, 0.5, 0)
assert set(groups[ci]).isdisjoint(set(groups[ti])), "group leakage"
print("calibration groups disjoint from test groups: OK")

for method in ("naive", "aps"):
    r = conformal_predict(P, y, groups, alpha=0.1, method=method, seed=0)
    a = r.attrs
    print(f"[{method}] target=0.90 coverage={a['empirical_coverage']:.3f} "
          f"mean_set_size={a['mean_set_size']:.3f} threshold={a['threshold']:.3f}")
    print("  per-class coverage:",
          {c: round(v, 3) for c, v in a["per_class_coverage"].items()})
    assert a["empirical_coverage"] >= 0.88, "coverage below guarantee"

curve = coverage_curve(P, y, groups)
print(curve.to_string(index=False))
print("SMOKE OK")
