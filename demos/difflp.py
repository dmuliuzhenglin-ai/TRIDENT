# -*- coding: utf-8 -*-
"""
Differentiable sharp layer and identifiability-aware learning.
=============================================================
The exact sharp set is an LP solved by HiGHS (M3), which is not differentiable
and so cannot be used as a layer in representation learning. cvxpy/cvxpylayers
are not installed, so this module provides a self-contained, fully differentiable
*surrogate* of the sharp box using temperature-smoothed clipping, built only on
PyTorch. It is a companion for learning, never a replacement for the exact LP:

  * the encoder maps input features to anchor logits and a softmax anchor;
  * the differentiable sharp layer forms smooth lower/upper bounds around the
    anchor with a soft L1 budget and soft clipping to [0, 1];
  * identifiability-aware training minimises the total soft box width while an
    anchor KL term prevents collapse to a degenerate distribution and a
    conformal-style hinge preserves label coverage.

The reported sharp intervals for inference remain the exact HiGHS LP values;
this layer only learns a representation under which the fates are more
identifiable (narrower boxes) without sacrificing anchor fidelity or coverage.
"""
from __future__ import annotations
import numpy as np

try:
    import torch
except ImportError:  # pragma: no cover - torch is a declared optional dependency
    torch = None


def _soft_clip(x, sharpness):
    """Smooth projection of x onto [0, 1] (softplus based, differentiable)."""
    sp = torch.nn.functional.softplus
    return sp(sharpness * x) / sharpness - \
        sp(sharpness * (x - 1.0)) / sharpness


class DifferentiableSharpLayer(torch.nn.Module if torch is not None else object):
    """Encoder + differentiable soft sharp box, trained for identifiability."""

    def __init__(self, n_features: int, hidden: int = 16, rho: float = 0.30,
                 sharpness: float = 12.0, seed: int = 0):
        if torch is None:
            raise ImportError("DifferentiableSharpLayer requires PyTorch")
        super().__init__()
        torch.manual_seed(seed)
        self.encoder = torch.nn.Sequential(
            torch.nn.Linear(n_features, hidden),
            torch.nn.Tanh(),
            torch.nn.Linear(hidden, 3),
        )
        self.rho = float(rho)
        self.sharpness = float(sharpness)
        self.history_ = []

    # ------------------------------------------------------------ forward
    def anchor(self, X):
        return torch.softmax(self.encoder(X), dim=1)

    def soft_box(self, X):
        """Return (anchor p, soft lower, soft upper), all differentiable."""
        p = self.anchor(X)
        lo = _soft_clip(p - self.rho, self.sharpness)
        hi = _soft_clip(p + self.rho, self.sharpness)
        return p, lo, hi

    # ------------------------------------------------------------ losses
    def width_loss(self, X):
        _, lo, hi = self.soft_box(X)
        return (hi - lo).sum(dim=1).mean()

    @staticmethod
    def anchor_kl(p, p_ref):
        return (p * (torch.log(p + 1e-12) -
                     torch.log(p_ref + 1e-12))).sum(dim=1).mean()

    def coverage_loss(self, X, y):
        _, _, hi = self.soft_box(X)
        hi_y = hi[torch.arange(len(y)), y]
        # soft hinge: penalise whenever the upper bound does not reach 1
        return torch.nn.functional.softplus(1.0 - hi_y).mean()

    # ------------------------------------------------------------ training
    def fit(self, X, p_ref=None, y=None, epochs=300, lr=0.02,
            w_width=1.0, w_anchor=1.0, w_coverage=0.5, verbose=False):
        """Minimise soft width subject to anchor fidelity and coverage."""
        if not torch.is_tensor(X):
            X = torch.tensor(np.asarray(X, float), dtype=torch.float32)
        if p_ref is None:
            with torch.no_grad():
                p_ref = self.anchor(X).detach()
        elif not torch.is_tensor(p_ref):
            p_ref = torch.tensor(np.asarray(p_ref, float),
                                 dtype=torch.float32)
        if y is not None and not torch.is_tensor(y):
            y = torch.tensor(np.asarray(y, int), dtype=torch.long)

        opt = torch.optim.Adam(self.parameters(), lr=lr)
        for ep in range(epochs):
            opt.zero_grad()
            p = self.anchor(X)
            width = self.width_loss(X)
            loss = (w_width * width +
                    w_anchor * self.anchor_kl(p, p_ref))
            if y is not None:
                loss = loss + w_coverage * self.coverage_loss(X, y)
            loss.backward()
            opt.step()
            self.history_.append({"epoch": ep, "width": float(width.item()),
                                  "loss": float(loss.item())})
            if verbose and ep % 50 == 0:
                print(f"epoch {ep:4d} width {width.item():.4f} "
                      f"loss {loss.item():.4f}")
        return self

    # ------------------------------------------------------------ numpy access
    def predict_box(self, X):
        if not torch.is_tensor(X):
            X = torch.tensor(np.asarray(X, float), dtype=torch.float32)
        self.eval()
        with torch.no_grad():
            p, lo, hi = self.soft_box(X)
        return p.numpy(), lo.numpy(), hi.numpy()
