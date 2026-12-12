# -*- coding: utf-8 -*-
"""
End-to-end differentiable flux/signature -> death model (WP6, contribution D).
==============================================================================
The production pipeline is piecewise: signatures and scFEA fluxes are computed
first, then combined by fixed mechanistic equations. This module trains a
single *fully differentiable* PyTorch surrogate over the same inputs. It is
learned by knowledge distillation against the mechanistic reference liabilities
(so it preserves the established biology) plus weight decay, and because every
operation is differentiable it unlocks analyses that the piecewise model cannot
provide:

  * automatic Jacobian / integrated-gradient sensitivity of every death
    probability to every input feature;
  * gradient-based minimal counterfactuals: the smallest bounded input change
    that flips the dominant death mode (projected-gradient optimisation).

The surrogate is audited against the piecewise model (argmax agreement and
liability correlation); it is presented as a differentiable companion, not a
replacement for the mechanistic model.
"""
from __future__ import annotations
import numpy as np
import pandas as pd

try:
    import torch
    _Base = torch.nn.Module
except ImportError:  # the differentiable companion is optional
    torch = None

    class _Base:  # placeholder so the module still imports without PyTorch
        pass


class DifferentiableDeathModel(_Base):
    def __init__(self, n_features: int, hidden: int = 16, seed: int = 0):
        if torch is None:
            raise ImportError(
                "DifferentiableDeathModel requires PyTorch; install with "
                "'pip install demos-death[torch]'")
        super().__init__()
        torch.manual_seed(seed)
        self.net = torch.nn.Sequential(
            torch.nn.Linear(n_features, hidden),
            torch.nn.Tanh(),
            torch.nn.Linear(hidden, 3),
        )
        self.feature_means_ = None
        self.feature_stds_ = None

    # ------------------------------------------------------------ training
    def fit(self, X, L_ref, epochs=400, lr=0.02, weight_decay=1e-3, verbose=False):
        X = np.asarray(X, float)
        self.feature_means_ = X.mean(0)
        self.feature_stds_ = np.where(X.std(0) > 0, X.std(0), 1.0)
        Xs = (X - self.feature_means_) / self.feature_stds_
        Xt = torch.tensor(Xs, dtype=torch.float32)
        yt = torch.tensor(np.asarray(L_ref, float), dtype=torch.float32)

        opt = torch.optim.Adam(self.parameters(), lr=lr, weight_decay=weight_decay)
        loss_fn = torch.nn.MSELoss()
        self.train()
        for ep in range(epochs):
            opt.zero_grad()
            loss = loss_fn(self.logits(Xt), yt)
            loss.backward()
            opt.step()
            if verbose and (ep % 50 == 0):
                print(f"epoch {ep:4d}  distillation MSE {loss.item():.5f}")
        return self

    def logits(self, Xt):
        return self.net(Xt)

    def forward(self, X):
        """Return softmax death probabilities for a raw (n, p) numpy / tensor input."""
        if not torch.is_tensor(X):
            X = np.asarray(X, float)
            X = (X - self.feature_means_) / self.feature_stds_
            Xt = torch.tensor(X, dtype=torch.float32)
        else:
            Xt = X
        return torch.softmax(self.logits(Xt), dim=1)

    def predict_proba(self, X) -> np.ndarray:
        self.eval()
        with torch.no_grad():
            return self.forward(X).numpy()

    # ------------------------------------------------------------ audit
    def agreement(self, X, reference_probs) -> dict:
        P = self.predict_proba(X)
        ref = np.asarray(reference_probs, float)
        return {
            "argmax_agreement": float((P.argmax(1) == ref.argmax(1)).mean()),
            "mean_prob_corr": float(np.mean([
                np.corrcoef(P[:, j], ref[:, j])[0, 1] for j in range(3)])),
            "mean_abs_prob_error": float(np.abs(P - ref).mean()),
        }

    # ------------------------------------------------------------ sensitivity
    def integrated_gradients(self, X, steps=32) -> np.ndarray:
        """Mean absolute integrated gradient attribution (features x 3 modes)."""
        X = np.asarray(X, float)
        Xs = (X - self.feature_means_) / self.feature_stds_
        baseline = np.zeros_like(Xs)
        attr = np.zeros((Xs.shape[1], 3))
        self.eval()
        for s in range(1, steps + 1):
            Xi = baseline + (s / steps) * (Xs - baseline)
            Xt = torch.tensor(Xi, dtype=torch.float32, requires_grad=True)
            probs = torch.softmax(self.logits(Xt), dim=1)
            for j in range(3):
                grad = torch.autograd.grad(probs[:, j].sum(), Xt,
                                           retain_graph=True)[0]
                attr[:, j] += grad.detach().numpy().mean(0)
        attr /= steps
        # global mean path-integrated gradient (signed); take abs() for ranking.
        return attr

    # ------------------------------------------------------------ counterfactual
    def minimal_counterfactual(self, x0, target_mode: int, max_change=1.5,
                               l2=0.1, iters=200, lr=0.05):
        """
        Smallest bounded perturbation of one cell that makes ``target_mode``
        dominant, solved by projected gradient descent.
        """
        x0 = np.asarray(x0, float)
        x0s = (x0 - self.feature_means_) / self.feature_stds_
        delta = torch.zeros(len(x0s), requires_grad=True)
        xbase = torch.tensor(x0s, dtype=torch.float32)
        opt = torch.optim.Adam([delta], lr=lr)
        self.eval()
        for _ in range(iters):
            opt.zero_grad()
            d = torch.clamp(delta, -max_change, max_change)
            probs = torch.softmax(self.logits((xbase + d).unsqueeze(0)), dim=1)[0]
            others = torch.cat([probs[:target_mode], probs[target_mode + 1:]])
            loss = (others.max() - probs[target_mode]) + l2 * torch.sum(d ** 2)
            loss.backward()
            opt.step()
        with torch.no_grad():
            d = torch.clamp(delta, -max_change, max_change)
            probs = torch.softmax(self.logits((xbase + d).unsqueeze(0)),
                                  dim=1)[0].numpy()
        # convert standardised-space delta back to raw input units
        delta_raw = d.detach().numpy() * self.feature_stds_
        return {"delta_raw": delta_raw, "probs_after": probs,
                "dominant_after": int(probs.argmax()),
                "l2_change": float(np.sqrt((d.detach().numpy() ** 2).sum()))}
