# -*- coding: utf-8 -*-
import numpy as np
import torch

from demos import DifferentiableSharpLayer


def _separable(n=60, seed=0):
    rng = np.random.default_rng(seed)
    centers = np.eye(3)
    labels = rng.integers(0, 3, size=n)
    X = centers[labels] + rng.normal(scale=0.3, size=(n, 3))
    return X.astype(float), labels


def test_soft_box_shapes_and_bounds():
    X, _ = _separable()
    layer = DifferentiableSharpLayer(n_features=3, rho=0.3, seed=0)
    p, lo, hi = layer.predict_box(X)
    assert p.shape == lo.shape == hi.shape == (60, 3)
    assert np.all(lo >= -1e-6) and np.all(hi <= 1.0 + 1e-6)
    assert np.all(lo <= p + 1e-6) and np.all(p <= hi + 1e-6)


def test_gradients_flow():
    X, _ = _separable()
    layer = DifferentiableSharpLayer(n_features=3, rho=0.3, seed=0)
    Xt = torch.tensor(X, dtype=torch.float32)
    loss = layer.width_loss(Xt)
    loss.backward()
    grads = [p.grad for p in layer.parameters()]
    assert all(g is not None and torch.isfinite(g).all() for g in grads)


def test_training_reduces_width():
    X, y = _separable()
    layer = DifferentiableSharpLayer(n_features=3, rho=0.3, sharpness=12,
                                     seed=0)
    before = layer.width_loss(torch.tensor(X, dtype=torch.float32)).item()
    layer.fit(X, y=y, epochs=120, lr=0.03, w_coverage=0.5)
    after = layer.width_loss(torch.tensor(X, dtype=torch.float32)).item()
    assert after <= before + 1e-6
    assert len(layer.history_) == 120
