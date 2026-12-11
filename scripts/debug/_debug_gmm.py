# -*- coding: utf-8 -*-
import numpy as np, sys
sys.path.insert(0, r"D:\LDAM_Metabolism")
from demos import simulation as S
from demos.learnable import LearnableDecisionModel
counts, labels, gl = S.simulate_scrna(seed=5, separation=1.0)
expr = S._normalize(counts)
scores = np.column_stack([expr[gl[m]].mean(axis=1) for m in gl])
z = (scores - scores.mean(0)) / scores.std(0)
g = scores[:, 1]
m = LearnableDecisionModel(seed=5).fit(z, g, n_iter=200)
print("true class means (standardized z):")
for j in range(3):
    print(" class", j, z[labels == j].mean(0).round(3))
print("\nlearned mu:\n", m.mu.round(3))
print("learned var:", m.var.round(3))
print("priors:", m.pi.round(3))
print("gate tau/scale:", round(m.tau, 3), round(m.scale, 3))
print("gate a by true class:", [round(m._gate(g, m.tau, m.scale)[labels == j].mean(), 3) for j in range(3)])
from sklearn.metrics import accuracy_score
print("acc:", accuracy_score(labels, m.p_.argmax(1)))
