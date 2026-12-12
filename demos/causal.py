# -*- coding: utf-8 -*-
"""Observational causal-discovery helpers: PC (constraint) and NOTEARS (score)."""
from __future__ import annotations
import itertools
import numpy as np
import pandas as pd
from scipy.stats import norm

try:
    import torch
except ImportError:  # NOTEARS is optional; PC needs no torch
    torch = None


# ---------------------------------------------------------------- PC
def _partial_corr(data, x, y, S):
    xv, yv = data[:, x], data[:, y]
    if not S:
        return np.corrcoef(xv, yv)[0, 1]
    Xs = np.column_stack([np.ones(len(data))] + [data[:, s] for s in S])
    bx, *_ = np.linalg.lstsq(Xs, xv, rcond=None)
    by, *_ = np.linalg.lstsq(Xs, yv, rcond=None)
    return np.corrcoef(xv - Xs @ bx, yv - Xs @ by)[0, 1]


def _ci_pvalue(r, n, k):
    r = np.clip(r, -0.99999, 0.99999)
    zf = 0.5 * np.log((1 + r) / (1 - r))
    stat = np.sqrt(max(n - k - 3, 1)) * abs(zf)
    return 2 * (1 - norm.cdf(stat))


def pc_algorithm(X, names, alpha: float = 0.05, max_cond: int = 3) -> pd.DataFrame:
    """
    Constraint-based PC: skeleton via partial-correlation Fisher-z tests, then
    v-structure orientation. Contradictory orientations are left unresolved
    (undirected); PC therefore primarily reports the graph skeleton.
    """
    data = np.asarray(X, float)
    p = data.shape[1]
    adj = {i: set(range(p)) - {i} for i in range(p)}
    sepsets = {}
    for lvl in range(max_cond + 1):
        while True:
            edge = None
            for x in range(p):
                for y in list(adj[x]):
                    if y <= x:
                        continue
                    for S in itertools.combinations(adj[x] - {y}, lvl):
                        r = _partial_corr(data, x, y, S)
                        if _ci_pvalue(r, len(data), len(S)) > alpha:
                            edge = (x, y, S)
                            break
                    if edge:
                        break
                if edge:
                    break
            if not edge:
                break
            x, y, S = edge
            adj[x].discard(y)
            adj[y].discard(x)
            sepsets[(x, y)] = set(S)
            sepsets[(y, x)] = set(S)

    directed = set()
    for z in range(p):
        for x, y in itertools.combinations(list(adj[z]), 2):
            if y not in adj[x] and z not in sepsets.get((x, y), set()):
                directed.add((z, x))
                directed.add((z, y))

    rows, seen = [], set()
    for x in range(p):
        for y in adj[x]:
            key = tuple(sorted((x, y)))
            if key in seen:
                continue
            seen.add(key)
            d1, d2 = (x, y) in directed, (y, x) in directed
            if d1 and d2:
                kind, src, tgt, why = "undirected", names[x], names[y], "conflicting v-structure"
            elif d1:
                kind, src, tgt, why = "directed", names[x], names[y], "v-structure"
            elif d2:
                kind, src, tgt, why = "directed", names[y], names[x], "v-structure"
            else:
                kind, src, tgt, why = "undirected", names[x], names[y], "skeleton"
            r = _partial_corr(data, x, y, [])
            rows.append({"edge_type": kind, "from": src, "to": tgt,
                         "orientation_source": why, "marginal_r": r,
                         "p": _ci_pvalue(r, len(data), 0)})
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- NOTEARS
def notears(X, lambda1: float = 0.05, h_tol: float = 1e-8) -> pd.DataFrame:
    """
    Linear NOTEARS: learn weighted acyclic W (X = X W + noise) under the
    differentiable constraint tr(exp W o W) - d = 0, via augmented-Lagrangian
    + L-BFGS. Returns a DataFrame of non-zero directed edges.
    """
    X = np.asarray(X, float)
    if torch is None:
        raise ImportError(
            "notears requires PyTorch; install with 'pip install demos-death[torch]'")
    n, d = X.shape
    Xt = torch.tensor(X, dtype=torch.float64)
    W = torch.zeros(d, d, dtype=torch.float64, requires_grad=True)
    optimizer = torch.optim.LBFGS([W], max_iter=100, history_size=50,
                                  line_search_fn="strong_wolfe")
    rho, alpha = 1.0, 0.0

    def dagness(w):
        return torch.trace(torch.matrix_exp(w * w)) - d

    for _ in range(20):
        def closure():
            optimizer.zero_grad()
            loss = 0.5 / n * torch.sum((Xt - Xt @ W) ** 2) \
                + lambda1 * torch.sum(torch.abs(W))
            hh = dagness(W)
            (loss + 0.5 * rho * hh ** 2 + alpha * hh).backward()
            return loss + 0.5 * rho * hh ** 2 + alpha * hh
        optimizer.step(closure)
        with torch.no_grad():
            h = float(dagness(W))
        if h <= h_tol:
            break
        alpha += rho * h
        rho = min(rho * 10, 1e16)

    Wn = W.detach().numpy()
    Wn[np.abs(Wn) < 0.10] = 0.0
    rows = []
    for i in range(d):
        for j in range(d):
            if Wn[i, j] != 0:
                rows.append({"from": i, "to": j, "weight": Wn[i, j]})
    return pd.DataFrame(rows)
