# -*- coding: utf-8 -*-
"""
WP5-3  Pseudotime trajectory and the dynamics of death-mode probabilities
------------------------------------------------------------------------
Diffusion pseudotime (scanpy DPT) is built on microglial expression and the
decision-model death probabilities are mapped onto the trajectory, asking
*when* the FR -> cuproptosis / ferroptosis trade-off is established.

  - Mouse GSE162610 has real time labels (Uninjured/1/3/7 dpi), so pseudotime
    is validated against the known injury time and used as the primary axis.
  - Human GSE138852 (AD vs control) has no time label; pseudotime is rooted at
    control / low-LDAM microglia and treated as a state continuum, not clock.

A two-pass loader keeps memory bounded for the mouse cohort: pass 1 accumulates
gene detection statistics and selects HVGs; pass 2 reads only those genes.

Outputs:
  data/processed/trajectory_human.csv / trajectory_mouse.csv
  results/trajectory_pseudotime_validation.csv
  results/trajectory_binned_curves.csv
"""
import os, gc, numpy as np, pandas as pd, scanpy as sc, anndata as ad
import config as C

np.random.seed(C.SEED)
PROC, RES = C.DATA_PROC, C.RESULTS
N_HVG, N_BINS = 2500, 15
sc.settings.verbosity = 0


# ---------------------------------------------------------------- loaders
def load_human():
    C.require(C.GSE138852_COUNTS, "GSE138852 counts")
    counts = pd.read_csv(C.GSE138852_COUNTS, index_col=0)
    cov = pd.read_csv(C.GSE138852_COV)
    mg = cov.loc[cov["oupSample.cellType"] == "mg", "Unnamed: 0"].to_numpy()
    return counts[mg].T, cov.set_index("Unnamed: 0").loc[mg]


def load_mouse():
    base = C.GSE162610_DIR
    meta_file = os.path.join(base, "GSE162610_barcode_metadata.tsv.gz")
    C.require(meta_file, "GSE162610 barcode metadata")
    meta = pd.read_csv(meta_file, sep="\t", index_col=0)
    mg = set(meta.index[meta["celltype"] == "Microglia"])
    files = sorted(f for f in os.listdir(os.path.join(base, "extracted")))
    # pass 1: gene detection statistics
    tot, cells = pd.Series(dtype=float), pd.Series(dtype=float)
    for f in files:
        header = pd.read_csv(os.path.join(base, "extracted", f), sep="\t", nrows=0).columns
        keep = [b for b in header if b in mg]
        if not keep:
            continue
        df = pd.read_csv(os.path.join(base, "extracted", f), sep="\t",
                         index_col=0, usecols=keep)
        tot = tot.add(df.sum(axis=1), fill_value=0.0)
        cells = cells.add((df > 0).sum(axis=1), fill_value=0.0)
        del df
        gc.collect()
    keep_genes = cells[cells >= 20].sort_values(ascending=False).head(N_HVG).index
    # pass 2: build matrix on kept genes
    pieces = []
    for f in files:
        header = pd.read_csv(os.path.join(base, "extracted", f), sep="\t", nrows=0).columns
        keep = [b for b in header if b in mg]
        if not keep:
            continue
        df = pd.read_csv(os.path.join(base, "extracted", f), sep="\t",
                         index_col=0, usecols=keep)
        pieces.append(df.loc[df.index.intersection(keep_genes), keep])
    X = pd.concat(pieces, axis=1).fillna(0)
    X = X.loc[:, ~X.columns.duplicated()].T
    return X, meta.loc[X.index]


def build_adata(X, meta, root_mask, tag):
    Xarr = np.array(X.to_numpy(), dtype=np.float32, copy=True, order="C")
    adata = ad.AnnData(Xarr)
    adata.var_names = X.columns.astype(str)
    adata.obs_names = X.index.astype(str)
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=min(2000, adata.shape[1]))
    adata = adata[:, adata.var.highly_variable].copy()
    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata, n_comps=30)
    sc.pp.neighbors(adata, n_neighbors=15, n_pcs=30)
    sc.tl.diffmap(adata)
    # root = resting cell closest to the resting centroid in diffusion space
    # (avoids an edge-cell root that compresses all pseudotimes toward 1)
    coords = adata.obsm["X_diffmap"][:, 1:6]
    rm = root_mask.loc[adata.obs_names].to_numpy()
    centroid = coords[rm].mean(axis=0)
    cand = np.where(rm)[0]
    dist = np.linalg.norm(coords[rm] - centroid, axis=1)
    adata.uns["iroot"] = int(cand[np.argmin(dist)])
    sc.tl.dpt(adata, n_dcs=10)
    return adata


# decision probabilities to join
dm_h = pd.read_csv(os.path.join(PROC, "decision_model_human.csv"))
dm_m = pd.read_csv(os.path.join(PROC, "decision_model_external.csv"))

# ---------------------------------------------------------------- human
Xh, covh = load_human()
root_h = (covh["oupSample.batchCond"] == "ct")
ah = build_adata(Xh, covh, root_h, "human")
hout = pd.DataFrame({"barcode": ah.obs_names, "pseudotime": ah.obs["dpt_pseudotime"].to_numpy()})
hout = hout.merge(dm_h[["barcode", "P_cupro", "P_ferro", "P_disulf",
                        "FR_score", "cuproptosis_score", "LDAM_score", "condition"]],
                  on="barcode", how="left")
hout["cohort"] = "human_GSE138852"
hout.to_csv(os.path.join(PROC, "trajectory_human.csv"), index=False)

# ---------------------------------------------------------------- mouse
Xm, metam = load_mouse()
root_m = (metam["time"] == "Uninjured")
am = build_adata(Xm, metam, root_m, "mouse")
mout = pd.DataFrame({"barcode": am.obs_names, "pseudotime": am.obs["dpt_pseudotime"].to_numpy()})
mout = mout.merge(dm_m[["barcode", "P_cupro", "P_ferro", "P_disulf",
                        "FR_score", "cuproptosis_score", "LDAM_score", "time"]],
                  on="barcode", how="left")
mout["cohort"] = "mouse_GSE162610"
mout.to_csv(os.path.join(PROC, "trajectory_mouse.csv"), index=False)

# ---------------------------------------------------------------- validation
val_rows = []
# mouse: pseudotime vs real injury time
time_code = {"Uninjured": 0, "1dpi": 1, "3dpi": 3, "7dpi": 7}
mt = mout["time"].map(time_code)
val_rows.append({"cohort": "mouse_GSE162610", "check": "Spearman(pseudotime, real dpi)",
                 "value": mout["pseudotime"].corr(mt, method="spearman")})
# mean pseudotime per real time point
for t in ["Uninjured", "1dpi", "3dpi", "7dpi"]:
    val_rows.append({"cohort": "mouse_GSE162610", "check": f"median pseudotime [{t}]",
                     "value": mout.loc[mout.time == t, "pseudotime"].median()})
# human: pseudotime separation by condition
val_rows.append({"cohort": "human_GSE138852", "check": "median pseudotime [control]",
                 "value": hout.loc[hout.condition == "ct", "pseudotime"].median()})
val_rows.append({"cohort": "human_GSE138852", "check": "median pseudotime [AD]",
                 "value": hout.loc[hout.condition == "AD", "pseudotime"].median()})
val_df = pd.DataFrame(val_rows)
val_df.to_csv(os.path.join(RES, "trajectory_pseudotime_validation.csv"), index=False)

# binned curves along pseudotime
curve_rows = []
for tag, df in [("human_GSE138852", hout), ("mouse_GSE162610", mout)]:
    d = df.dropna(subset=["pseudotime"]).copy()
    d["bin"] = pd.qcut(d["pseudotime"].rank(method="first"), N_BINS, labels=False)
    for b, g in d.groupby("bin"):
        curve_rows.append({"cohort": tag, "bin": b,
                           "pseudotime": g["pseudotime"].mean(),
                           "P_cupro": g["P_cupro"].mean(),
                           "P_ferro": g["P_ferro"].mean(),
                           "P_disulf": g["P_disulf"].mean(),
                           "FR": g["FR_score"].mean(),
                           "cupro": g["cuproptosis_score"].mean(),
                           "LDAM": g["LDAM_score"].mean()})
curves = pd.DataFrame(curve_rows)
curves.to_csv(os.path.join(RES, "trajectory_binned_curves.csv"), index=False)

# reliable dynamics by KNOWN grouping (independent of pseudotime orientation)
dyn_rows = []
for t, g in mout.groupby("time"):
    dyn_rows.append({"cohort": "mouse_GSE162610", "group": t, "n": len(g),
                     "P_cupro": g.P_cupro.mean(), "P_ferro": g.P_ferro.mean(),
                     "P_disulf": g.P_disulf.mean(), "FR": g.FR_score.mean(),
                     "cupro": g.cuproptosis_score.mean(), "LDAM": g.LDAM_score.mean()})
for c, g in hout.groupby("condition"):
    dyn_rows.append({"cohort": "human_GSE138852", "group": c, "n": len(g),
                     "P_cupro": g.P_cupro.mean(), "P_ferro": g.P_ferro.mean(),
                     "P_disulf": g.P_disulf.mean(), "FR": g.FR_score.mean(),
                     "cupro": g.cuproptosis_score.mean(), "LDAM": g.LDAM_score.mean()})
dyn = pd.DataFrame(dyn_rows)
dyn.to_csv(os.path.join(RES, "trajectory_timepoint_dynamics.csv"), index=False)

print("=== pseudotime validation ===")
print(val_df.to_string(index=False))
print("\n=== dynamics by known grouping ===")
print(dyn.to_string(index=False))
print("\nSaved trajectory outputs.")
