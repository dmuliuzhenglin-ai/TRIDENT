# -*- coding: utf-8 -*-
import sys, numpy as np
sys.path.insert(0, r"D:\LDAM_Metabolism")
from demos.differentiable import DifferentiableDeathModel
from demos.model import softmax

rng = np.random.default_rng(3)
n, p = 300, 6
X = rng.normal(size=(n, p))
# fixed smooth reference mechanism (standardised-scale linear logits)
W = np.array([
    [1.0, 0.0, -0.5],
    [0.6, -0.4, 0.0],
    [0.0, 1.0, -0.6],
    [-0.3, 0.7, 0.2],
    [0.2, 0.1, 0.8],
    [-0.5, 0.3, 0.5],
])
L_ref = X @ W
L_ref = (L_ref - L_ref.mean(0)) / L_ref.std(0)
P_ref = softmax(L_ref)

model = DifferentiableDeathModel(p, hidden=16, seed=0)
model.fit(X, L_ref, epochs=400, verbose=False)
ag = model.agreement(X, P_ref)
print("agreement:", {k: round(v, 4) for k, v in ag.items()})
assert ag["argmax_agreement"] > 0.85 and ag["mean_prob_corr"] > 0.85

ig = model.integrated_gradients(X, steps=24)
print("integrated gradients shape:", ig.shape)
print("mean |IG| per feature:\n", np.round(np.abs(ig).mean(1), 3))

# pick a cell and force it toward a mode that is not its current dominant
x0 = X[0]
cur = P_ref[0].argmax()
target = (cur + 1) % 3
cf = model.minimal_counterfactual(x0, target, max_change=1.5, iters=200)
print("counterfactual dominant after:", cf["dominant_after"],
      "target:", target, "l2 change:", round(cf["l2_change"], 3))
print("probs after:", np.round(cf["probs_after"], 3))
assert cf["dominant_after"] == target, "counterfactual failed to flip mode"
print("SMOKE OK")
