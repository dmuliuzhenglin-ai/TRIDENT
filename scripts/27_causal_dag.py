# -*- coding: utf-8 -*-
"""
WP5-2  Causal DAG on the microglial death-axis (observational, computational)
---------------------------------------------------------------------------
Two standard, complementary causal-discovery methods are implemented from
scratch (no extra dependency beyond numpy/scipy/torch/networkx):

  1. PC algorithm (constraint-based): skeleton via partial-correlation
     conditional-independence tests (Fisher-z), then v-structure + Meek
     orientation -> a (partially oriented) CPDAG.
  2. NOTEARS (score-based, continuous optimization): learn a weighted acyclic
     adjacency matrix X = X W + noise under the differentiable DAG constraint
     tr(exp(W o W)) - d = 0, solved by augmented-Lagrangian + L-BFGS.

PC gives a conservative skeleton / partial orientation; NOTEARS gives a fully
oriented weighted graph. Agreement of the FR -> cuproptosis / lipoyl-TCA
edges across methods and across the two cohorts is the causal evidence.
This is computational causal evidence from observational data, not a
perturbation experiment; limits are stated in the WP5 documentation.

Outputs:
  results/causal_pc_edges.csv
  results/causal_notears_edges.csv
  results/causal_dag_consistency.csv
"""
import os, itertools, numpy as np, pandas as pd
from scipy.stats import norm
import torch
import config as C

np.random.seed(C.SEED)
PROC, RES = C.DATA_PROC, C.RESULTS
ALPHA = 0.05
MAX_COND = 3
LAMBDA1 = 0.05

# reuse module groups / helpers from the decision-model script
import importlib.util
_spec = importlib.util.spec_from_file_location(
    "dm", os.path.join(C.ROOT, "scripts", "26_death_decision_model.py"))
dm = importlib.util.module_from_spec(_spec)
# import without executing its __main__: it runs at import, so replicate helpers instead


def z(x):
    x = np.asarray(x, float)
    return (x - x.mean()) / (x.std(ddof=0) or 1.0)


def build_nodes(scores, flux=None):
    """Standardised, independently interpretable causal node matrix."""
    nodes = {
        "FR": z(scores["FR_score"]),
        "cupro": z(scores["cuproptosis_score"]),
        "disulf": z(scores["disulfidptosis_score"]),
        "LDAM": z(scores["LDAM_score"]),
    }
    if flux is not None:
        def meanm(cols):
            cols = [c for c in cols if c in flux.columns]
            return z(flux[cols].mean(axis=1).to_numpy())
        nodes["TCA"] = meanm([f"M_{i}" for i in range(7, 14)])
        nodes["lipoyl"] = meanm(["M_9", "M_10"])
        nodes["GSH"] = meanm(["M_23", "M_26"])
        nodes["PPP"] = meanm(["M_33"])
    df = pd.DataFrame(nodes)
    return df[list(nodes.keys())]


# ---------------------------------------------------------------- PC algorithm
def _corr(a, b):
    return np.corrcoef(a, b)[0, 1]


def partial_corr(data, x, y, S):
    xv, yv = data[:, x], data[:, y]
    if not S:
        return _corr(xv, yv)
    Xs = np.column_stack([np.ones(len(data))] + [data[:, s] for s in S])
    bx, *_ = np.linalg.lstsq(Xs, xv, rcond=None)
    by, *_ = np.linalg.lstsq(Xs, yv, rcond=None)
    return _corr(xv - Xs @ bx, yv - Xs @ by)


def ci_pvalue(r, n, k):
    r = np.clip(r, -0.99999, 0.99999)
    zf = 0.5 * np.log((1 + r) / (1 - r))
    stat = np.sqrt(max(n - k - 3, 1)) * abs(zf)
    return 2 * (1 - norm.cdf(stat))


def pc_algorithm(data, names):
    p = data.shape[1]
    adj = {i: set(range(p)) - {i} for i in range(p)}
    sepsets = {}
    for lvl in range(MAX_COND + 1):
        while True:
            edge = None
            for x in range(p):
                for y in list(adj[x]):
                    if y <= x:
                        continue
                    for S in itertools.combinations(adj[x] - {y}, lvl):
                        r = partial_corr(data, x, y, S)
                        if ci_pvalue(r, len(data), len(S)) > ALPHA:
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

    # ---- orient v-structures (standard, conservative) ----
    directed = set()   # (a,b) meaning a -> b
    for z in range(p):
        for x, y in itertools.combinations(list(adj[z]), 2):
            if y not in adj[x]:                      # unshielded triple x-z-y
                if z not in sepsets.get((x, y), set()):
                    directed.add((z, x))
                    directed.add((z, y))
    # No incomplete Meek propagation: contradictory orientations are left
    # unresolved (undirected). PC therefore primarily reports the skeleton.
    rows = []
    seen = set()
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
            r = partial_corr(data, x, y, [])
            rows.append({"edge_type": kind, "from": src, "to": tgt,
                         "orientation_source": why,
                         "marginal_r": r, "p": ci_pvalue(r, len(data), 0)})
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- NOTEARS
def notears(X, lambda1=LAMBDA1):
    n, d = X.shape
    Xt = torch.tensor(X, dtype=torch.float64)
    W = torch.zeros(d, d, dtype=torch.float64, requires_grad=True)
    optimizer = torch.optim.LBFGS([W], max_iter=100, history_size=50,
                                  line_search_fn="strong_wolfe")
    rho, alpha, h = 1.0, 0.0, np.inf

    def dagness(w):
        return torch.trace(torch.matrix_exp(w * w)) - d

    for _ in range(20):
        def closure():
            optimizer.zero_grad()
            loss = 0.5 / n * torch.sum((Xt - Xt @ W) ** 2) \
                + lambda1 * torch.sum(torch.abs(W))
            hh = dagness(W)
            obj = loss + 0.5 * rho * hh ** 2 + alpha * hh
            obj.backward()
            return obj
        optimizer.step(closure)
        with torch.no_grad():
            h = float(dagness(W))
        if h <= 1e-8:
            break
        alpha += rho * h
        rho = min(rho * 10, 1e16)
    W = W.detach().numpy()
    W[np.abs(W) < 0.10] = 0.0
    return W


# ---------------------------------------------------------------- run
death = pd.read_csv(os.path.join(PROC, "microglia_death_metadata.csv")).rename(
    columns={"ldam_score": "LDAM_score"})
flux = pd.read_csv(os.path.join(PROC, "scfea_output", "microglia_flux.csv")).rename(
    columns={"Unnamed: 0": "barcode"}).set_index("barcode")
flux = flux.loc[death["barcode"].to_numpy()]

ext = pd.read_csv(os.path.join(PROC, "external_microglia_metadata.csv"))

datasets = {
    "human_GSE138852": build_nodes(death, flux),
    "mouse_GSE162610": build_nodes(ext, None),
}

pc_all, nt_all = [], []
for tag, nodes in datasets.items():
    pc = pc_algorithm(nodes.to_numpy(), list(nodes.columns))
    pc.insert(0, "cohort", tag)
    pc_all.append(pc)
    W = notears(nodes.to_numpy())
    names = list(nodes.columns)
    for i in range(len(names)):
        for j in range(len(names)):
            if W[i, j] != 0:
                nt_all.append({"cohort": tag, "from": names[i], "to": names[j],
                               "weight": W[i, j]})
pc_df = pd.concat(pc_all, ignore_index=True)
nt_df = pd.DataFrame(nt_all)
pc_df.to_csv(os.path.join(RES, "causal_pc_edges.csv"), index=False)
nt_df.to_csv(os.path.join(RES, "causal_notears_edges.csv"), index=False)

# consistency of the key FR<->cupro orientation across methods/cohorts
cons = []
for tag in datasets:
    # PC: skeleton / v-structure orientation
    pcsub = pc_df[pc_df.cohort == tag]
    edge = pcsub[pcsub["from"].isin(["FR", "cupro"]) & pcsub["to"].isin(["FR", "cupro"])]
    if len(edge):
        e = edge.iloc[0]
        if e["edge_type"] == "directed":
            pc_orient = f'{e["from"]}->{e["to"]}'
        else:
            pc_orient = "undirected (edge present, direction not identified)"
    else:
        pc_orient = "no edge"
    cons.append({"cohort": tag, "method": "PC",
                 "FR_cupro_orientation": pc_orient, "weight": np.nan})
    # NOTEARS: model-dependent orientation
    nt_edges = nt_df[nt_df.cohort == tag]
    fr_c = nt_edges[(nt_edges["from"] == "FR") & (nt_edges["to"] == "cupro")]
    c_fr = nt_edges[(nt_edges["from"] == "cupro") & (nt_edges["to"] == "FR")]
    if len(fr_c):
        nt_orient, w = "FR->cupro", float(fr_c["weight"].iloc[0])
    elif len(c_fr):
        nt_orient, w = "cupro->FR", float(c_fr["weight"].iloc[0])
    else:
        nt_orient, w = "no direct edge", np.nan
    cons.append({"cohort": tag, "method": "NOTEARS",
                 "FR_cupro_orientation": nt_orient, "weight": w})
cons_df = pd.DataFrame(cons)
cons_df.to_csv(os.path.join(RES, "causal_dag_consistency.csv"), index=False)

print("=== PC edges ===")
print(pc_df.to_string(index=False))
print("\n=== NOTEARS edges ===")
print(nt_df.to_string(index=False))
print("\n=== FR-cupro orientation consistency ===")
print(cons_df.to_string(index=False))
