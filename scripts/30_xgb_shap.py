# -*- coding: utf-8 -*-
"""
WP5-5  Interpretable machine learning: XGBoost + SHAP death-mode drivers
------------------------------------------------------------------------
Predict each cell's dominant death mode (cupro / disulf / ferro) from the
expression of the death-signature genes, then use SHAP to identify the driver
genes and their direction.

Critical design point: splits are grouped by biological sample (animal) so the
same animal never contributes cells to both training and test sets (guards
against pseudoreplication / leakage). The mouse cohort (19,817 microglia,
10 animals) is the primary, well-powered model; the 449 human microglia are
modelled separately with stratified CV and treated as a small-sample check.

Outputs:
  results/xgb_performance.csv          (fold metrics + confusion matrix)
  results/shap_global_importance.csv   (per-class and overall SHAP importance)
"""
import os, gc, numpy as np, pandas as pd
from scipy.stats import spearmanr
from sklearn.model_selection import GroupKFold, StratifiedKFold
from sklearn.metrics import f1_score, accuracy_score, confusion_matrix
from xgboost import XGBClassifier
import shap
import config as C

np.random.seed(C.SEED)
PROC, RES = C.DATA_PROC, C.RESULTS
DEATH_LABELS = ["cupro", "disulf", "ferro"]
LAB2ID = {d: i for i, d in enumerate(DEATH_LABELS)}


def geneset(path):
    return [x.strip().upper() for x in open(path) if x.strip()]


def h2m(g, exc={"G6PD": "G6pdx", "FTL": "Ftl1"}):
    g = g.strip().upper()
    if g in exc:
        return exc[g]
    return g[0].upper() + g[1:].lower() if len(g) > 1 else g


def load_mouse_matrix():
    base = C.GSE162610_DIR
    meta_file = os.path.join(base, "GSE162610_barcode_metadata.tsv.gz")
    C.require(meta_file, "GSE162610 barcode metadata")
    meta = pd.read_csv(meta_file, sep="\t", index_col=0)
    mg = set(meta.index[meta["celltype"] == "Microglia"])
    hg = (geneset(C.LDAM_GENESET)
          + geneset(os.path.join(C.DATA_REF, "genesets", "ferroptosis_resistance_geneset.txt"))
          + geneset(os.path.join(C.DATA_REF, "genesets", "cuproptosis_geneset.txt"))
          + geneset(os.path.join(C.DATA_REF, "genesets", "disulfidptosis_geneset.txt")))
    target = sorted(set(h2m(g) for g in hg))
    pieces = []
    for f in sorted(os.listdir(os.path.join(base, "extracted"))):
        header = pd.read_csv(os.path.join(base, "extracted", f), sep="\t", nrows=0).columns
        keep = [b for b in header if b in mg]
        if not keep:
            continue
        df = pd.read_csv(os.path.join(base, "extracted", f), sep="\t",
                         index_col=0, usecols=keep)
        pieces.append(df.loc[df.index.intersection(target), keep])
    counts = pd.concat(pieces, axis=1).fillna(0)
    counts = counts.loc[:, ~counts.columns.duplicated()]
    sub = meta.loc[counts.columns]
    lib = sub["nCount_RNA"].to_numpy(float)
    log = pd.DataFrame(np.log1p(np.divide(counts.to_numpy(float), lib,
                                          out=np.zeros_like(counts, dtype=float),
                                          where=lib > 0) * 1e4),
                       index=counts.index, columns=counts.columns)
    return log.T, sub["sample_id"]


def load_human_matrix():
    base = C.GSE138852_DIR
    C.require(C.GSE138852_COUNTS, "GSE138852 counts")
    counts = pd.read_csv(C.GSE138852_COUNTS, index_col=0)
    cov = pd.read_csv(C.GSE138852_COV).set_index("Unnamed: 0")
    mg = cov.index[cov["oupSample.cellType"] == "mg"]
    counts = counts[mg]
    lib = counts.sum(axis=0)
    log = np.log1p(counts.div(lib, axis=1) * 1e4)
    return log.T, None


def make_model():
    return XGBClassifier(objective="multi:softprob", num_class=3,
                         n_estimators=300, max_depth=4, learning_rate=0.05,
                         subsample=0.8, colsample_bytree=0.8,
                         eval_metric="mlogloss", random_state=C.SEED, n_jobs=-1)


# ---------------------------------------------------------------- mouse run
Xm, groups = load_mouse_matrix()
dm = pd.read_csv(os.path.join(PROC, "decision_model_external.csv")).set_index("barcode")
dm = dm.loc[Xm.index]
y = dm["dominant_death"].map(LAB2ID).to_numpy()
X = Xm.to_numpy()

perf_rows, oof = [], np.zeros(len(X), dtype=int)
gkf = GroupKFold(n_splits=5)
for k, (tr, te) in enumerate(gkf.split(X, y, groups.to_numpy()), 1):
    clf = make_model()
    clf.fit(X[tr], y[tr])
    pred = clf.predict(X[te])
    oof[te] = pred
    perf_rows.append({"cohort": "mouse", "fold": k,
                      "accuracy": accuracy_score(y[te], pred),
                      "macro_F1": f1_score(y[te], pred, average="macro")})
cm = confusion_matrix(y, oof)
for i in range(3):
    for j in range(3):
        perf_rows.append({"cohort": "mouse", "fold": f"confusion true={DEATH_LABELS[i]}",
                          "accuracy": np.nan, "macro_F1": np.nan,
                          "predicted": DEATH_LABELS[j], "count": cm[i, j]})

# final model on all mouse cells + SHAP
final = make_model()
final.fit(X, y)
explainer = shap.TreeExplainer(final)
sv = explainer.shap_values(X)
# normalise SHAP output to a 3-D array (n_cells, n_features, n_classes)
if isinstance(sv, list):
    sv = np.stack(sv, axis=2)
elif sv.ndim == 2:
    sv = sv[:, :, None]
features = list(Xm.columns)
shap_rows = []
for j, f in enumerate(features):
    for c in range(sv.shape[2]):
        shap_rows.append({"cohort": "mouse", "feature": f, "class": DEATH_LABELS[c],
                          "mean_abs_shap": np.abs(sv[:, j, c]).mean(),
                          "mean_signed_shap": sv[:, j, c].mean()})
overall = (pd.DataFrame(shap_rows).groupby("feature")["mean_abs_shap"]
           .sum().sort_values(ascending=False))
for r in shap_rows:
    r["overall_feature_rank"] = int(list(overall.index).index(r["feature"]) + 1)

# ---------------------------------------------------------------- human run
Xh, _ = load_human_matrix()
dh = pd.read_csv(os.path.join(PROC, "decision_model_human.csv")).set_index("barcode")
dh = dh.loc[Xh.index]
yh = dh["dominant_death"].map(LAB2ID).to_numpy()
Xharr = Xh.to_numpy()
skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=C.SEED)
oof_h = np.zeros(len(Xharr), dtype=int)
for tr, te in skf.split(Xharr, yh):
    clf = make_model()
    clf.fit(Xharr[tr], yh[tr])
    oof_h[te] = clf.predict(Xharr[te])
perf_rows.append({"cohort": "human", "fold": "all-CV",
                  "accuracy": accuracy_score(yh, oof_h),
                  "macro_F1": f1_score(yh, oof_h, average="macro")})

pd.DataFrame(perf_rows).to_csv(os.path.join(RES, "xgb_performance.csv"), index=False)
pd.DataFrame(shap_rows).to_csv(os.path.join(RES, "shap_global_importance.csv"), index=False)

print("=== XGBoost performance ===")
print(pd.DataFrame(perf_rows).to_string(index=False))
print("\n=== top 15 mouse SHAP drivers (overall) ===")
top = pd.DataFrame(shap_rows).groupby("feature")["mean_abs_shap"].mean() \
        .sort_values(ascending=False).head(15)
print(top.to_string())
print("\nSaved XGB performance and SHAP importance.")
