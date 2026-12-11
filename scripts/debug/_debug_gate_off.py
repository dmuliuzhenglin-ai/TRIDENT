# -*- coding: utf-8 -*-
import numpy as np, sys
sys.path.insert(0, r"D:\LDAM_Metabolism")
from demos import simulation as S
from demos.learnable import LearnableDecisionModel
from sklearn.metrics import accuracy_score
counts, labels, gl = S.simulate_scrna(seed=5, separation=1.0)
expr = S._normalize(counts)
scores = np.column_stack([expr[gl[m]].mean(axis=1) for m in gl])
z = (scores - scores.mean(0)) / scores.std(0)
g = scores[:, 1]
m = LearnableDecisionModel(seed=5).fit(z, g)
# neutral gate override
neutral = np.ones_like(g)
R_neutral = m._e_step(z, g, m.mu, m.var, m.pi, 1e9, 1.0)  # tau huge -> a~0.01? no
# build neutral manually
from scipy.special import softmax as _sp
from scipy.stats import norm
logpost = np.tile(np.log(m.pi), (len(z), 1))
for j in range(3):
    logpost[:, j] += norm.logpdf(z, m.mu[j], np.sqrt(m.var)).sum(1)
Pn = _sp(logpost, axis=1)
print("acc with learned gate:", accuracy_score(labels, m.p_.argmax(1)))
print("acc if gate neutralized:", accuracy_score(labels, Pn.argmax(1)))
print("mu:\n", m.mu.round(3), "\nvar:", m.var.round(3))
print("neutralized mean prob true class:", Pn[np.arange(len(labels)), labels].mean().round(3))
