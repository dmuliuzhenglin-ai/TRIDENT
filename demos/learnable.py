# -*- coding: utf-8 -*-
"""
Learnable constrained decision model (WP9).
==========================================
A plug-in Gaussian discriminant whose parameters are *estimated from the data*,
replacing the hand-set execution coefficients and hard gate:

  * class-conditional Gaussians in signature/flux score space with the known
    feature j <-> class j correspondence; pooled within-class diagonal
    covariance; the equivalent softmax weights are W = Sigma^-1 mu;
  * a learned soft feasibility gate for disulfidptosis, a penalised logistic
    function of a gating variable with estimated location and scale;
  * one-shot estimation (no iterative reassignment) avoids EM local optima and
    gate-induced centroid drift.

Grouped bootstrap (resampling donors) gives confidence intervals. No external
labels are required.
"""
from __future__ import annotations
import numpy as np
import pandas as pd
from scipy.special import softmax as _sp
from scipy.optimize import minimize
from scipy.stats import norm


def _softplus(x):
    return np.log1p(np.exp(-np.abs(x))) + np.maximum(x, 0)


class LearnableDecisionModel:
    def __init__(self, n_modes=3, seed=0):
        self.k = n_modes
        self.rng = np.random.default_rng(seed)

    def _gate(self, g, tau, scale):
        eta = np.clip((g - tau) / scale, -30, 30)
        a = 1.0 / (1.0 + np.exp(-eta))
        return np.clip(a, 0.01, 0.99)        # soft mask, never fully removes

    def _e_step(self, X, g, mu, var, pi, tau, scale):
        n = X.shape[0]
        logpost = np.tile(np.log(pi), (n, 1))
        logpost[:, 1] += np.log(np.clip(self._gate(g, tau, scale), 1e-9, 1))
        for j in range(self.k):
            logpost[:, j] += norm.logpdf(X, mu[j], np.sqrt(var)).sum(axis=1)
        return _sp(logpost, axis=1)

    def _fit_gate(self, g, target, penalty=1.0):
        # penalised, bounded logistic MLE (L2 handles perfect separation)
        g0, gs = g.mean(), g.std() + 1e-9
        z = (g - g0) / gs                       # fit on standardised scale
        def nll(par):
            tau_z, raw_scale = par
            a = self._gate(z, tau_z, _softplus(raw_scale) + 1e-6)
            ce = -np.sum(target * np.log(a) + (1 - target) * np.log(1 - a))
            return ce + penalty * (tau_z ** 2 + raw_scale ** 2)
        r = minimize(nll, [0.0, 0.0], method="L-BFGS-B",
                     bounds=[(-6, 6), (-4, 4)])
        tau_z, raw = r.x
        scale = (_softplus(raw) + 1e-6) * gs
        tau = g0 + tau_z * gs                  # back to original units
        return tau, scale

    def fit(self, X, g):
        """One-shot plug-in Gaussian discriminant; parameters estimated once."""
        X = np.asarray(X, float)
        g = np.asarray(g, float)
        n, p = X.shape
        # hard labels from the known feature j <-> class j correspondence
        hard = np.argmax(X, axis=1)
        mu = np.zeros((self.k, p))
        for j in range(self.k):
            m = hard == j
            mu[j] = X[m].mean(0) if m.any() else 0.0
        # pooled within-class (diagonal) variance; no iterative reassignment
        var, ws_all = np.zeros(p), []
        for d in range(p):
            vals, ws = [], []
            for j in range(self.k):
                m = hard == j
                if m.sum() > 1:
                    vals.append(X[m, d].var()), ws.append(m.sum())
            var[d] = np.average(vals, weights=ws) + 1e-6
        pi = np.repeat(1 / self.k, self.k)                  # equal, fixed
        tau, scale = self._fit_gate(g, (hard == 1).astype(float))
        self.mu, self.var, self.pi = mu, var, pi
        self.tau, self.scale = tau, scale
        self.W = mu / var                       # equivalent softmax weights
        self.p_ = self._e_step(X, g, mu, var, pi, tau, scale)
        self._X, self._g = X, g
        return self

    def _proba(self, X, g, theta):
        # compatibility hook used by uncertainty Monte Carlo
        mu, var, pi, tau, scale = theta
        n = X.shape[0]
        logpost = np.tile(np.log(pi), (n, 1))
        logpost[:, 1] += np.log(np.clip(self._gate(g, tau, scale), 1e-9, 1))
        for j in range(self.k):
            logpost[:, j] += norm.logpdf(X, mu[j], np.sqrt(var)).sum(axis=1)
        return _sp(logpost, axis=1)

    @property
    def theta(self):
        return (self.mu, self.var, self.pi, self.tau, self.scale)

    def fit_bootstrap(self, X, g, groups, n_boot=200):
        X = np.asarray(X, float)
        g = np.asarray(g, float)
        groups = np.asarray(groups)
        uniq = np.unique(groups)
        recs = []
        for b in range(n_boot):
            chosen = self.rng.choice(uniq, size=len(uniq), replace=True)
            idx = np.concatenate([np.where(groups == u)[0] for u in chosen])
            m = LearnableDecisionModel(self.k, seed=b).fit(X[idx], g[idx])
            recs.append({"boot": b, "tau": m.tau, "gate_scale": m.scale,
                         **{f"W{j}{j}": m.W[j, j] for j in range(self.k)}})
        self.boot_ = pd.DataFrame(recs)
        return self.boot_

    def coefficient_table(self):
        rows = [{"parameter": f"W{j}{j} (own-signature weight)",
                 "estimate": self.W[j, j]} for j in range(self.k)]
        rows += [{"parameter": "gate location tau", "estimate": self.tau},
                 {"parameter": "gate scale", "estimate": self.scale}]
        out = pd.DataFrame(rows)
        if hasattr(self, "boot_"):
            ci = self.boot_.drop(columns="boot")
            low = {f"W{j}{j} (own-signature weight)": ci[f"W{j}{j}"].quantile(.025)
                   for j in range(self.k)} | {
                    "gate location tau": ci["tau"].quantile(.025),
                    "gate scale": ci["gate_scale"].quantile(.025)}
            high = {f"W{j}{j} (own-signature weight)": ci[f"W{j}{j}"].quantile(.975)
                    for j in range(self.k)} | {
                    "gate location tau": ci["tau"].quantile(.975),
                    "gate scale": ci["gate_scale"].quantile(.975)}
            out["ci_low"] = out["parameter"].map(low)
            out["ci_high"] = out["parameter"].map(high)
        return out
