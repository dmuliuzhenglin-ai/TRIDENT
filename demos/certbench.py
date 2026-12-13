# -*- coding: utf-8 -*-
"""
certbench - Certification benchmark.
=====================================
FateMultiplicity (arXiv 2610.11185) reports a *negative result*: the label-free
Rashomon certified fate margin (the infimum of the decision margin over a set of
statistically admissible, heterogeneous models) discriminates misassignment far
worse (AUC 0.682) than the fitted model's own margin (0.965), because the lower
tail is unanchored - free to run to whichever admitted model disagrees most.

This module asks the direct follow-up on a simulation gold standard: does an
**anchored** structural certificate (the IPFA sharp LP box, whose deviations are
bounded by a calibrated L1 budget) avoid that loss? It compares three margins on
identical cells:

  * single      - the baseline model's own decision margin;
  * rashomon    - infimum of the decision margin over a heterogeneous, CV-admitted
                  ensemble (faithful reproduction of the FateMultiplicity FM);
  * structural  - sharp lower bound of the baseline fate minus the largest sharp
                  upper bound of the competing fates (geometrically anchored).

The two sources of uncertainty are deliberately separated: the Rashomon pool
spans heterogeneous model classes (model-class uncertainty), while the structural
budget is calibrated from homogeneous bootstrap refits of one anchor (anchor
sampling uncertainty). The experiment is falsifiable - if the structural margin
does not beat the Rashomon infimum, that is reported rather than assumed away.
"""
from __future__ import annotations
import numpy as np
import pandas as pd
from sklearn.model_selection import cross_val_score
from sklearn.linear_model import LogisticRegression
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis
from sklearn.naive_bayes import GaussianNB
from sklearn.neighbors import KNeighborsClassifier
from sklearn.tree import DecisionTreeClassifier
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import roc_auc_score

from .ipfa import structural_sharp_set
from .ambiguity import rho_from_bootstrap_anchors

_FATE = ("cupro", "disulf", "ferro")


# ------------------------------------------------------------- data generation
def make_goldstandard(n=600, K=3, d=12, sigma=3.0, seed=0, balance=None):
    """Gaussian-mixture single-cell gold standard with known terminal fates."""
    rng = np.random.default_rng(seed)
    centers = rng.normal(scale=2.5, size=(K, d))
    if balance is None:
        balance = np.ones(K) / K
    y = rng.choice(K, size=n, p=balance)
    X = centers[y] + rng.normal(scale=sigma, size=(n, d))
    return X, y, centers


def _logits(p, eps=1e-6):
    """Convert probabilities to centred logits (softmax is the inverse)."""
    p = np.clip(p, eps, 1.0 - eps)
    L = np.log(p)
    return L - L.mean(axis=1, keepdims=True)


def _decision_margin(prob, kstar):
    """m_i = p[k*] - max_{k != k*} p[k] (Eq. 4 of FateMultiplicity)."""
    n, K = prob.shape
    pk = prob[np.arange(n), kstar]
    other = prob.copy()
    other[np.arange(n), kstar] = -np.inf
    return pk - other.max(axis=1)


# ------------------------------------------------------------- model catalogue
def _model_specs():
    """Heterogeneous candidate (model class, hyperparameters) catalogue."""
    specs = [
        ("LDA", LinearDiscriminantAnalysis),
        ("LR_C0.02", lambda: LogisticRegression(C=0.02, max_iter=2000)),
        ("LR_C0.2", lambda: LogisticRegression(C=0.2, max_iter=2000)),
        ("LR_C2", lambda: LogisticRegression(C=2.0, max_iter=2000)),
        ("LR_C10", lambda: LogisticRegression(C=10.0, max_iter=2000)),
        ("GaussianNB", GaussianNB),
        ("KNN5", lambda: KNeighborsClassifier(n_neighbors=5)),
        ("KNN15", lambda: KNeighborsClassifier(n_neighbors=15)),
        ("Tree_d3", lambda: DecisionTreeClassifier(max_depth=3, random_state=0)),
        ("Tree_d8", lambda: DecisionTreeClassifier(max_depth=8, random_state=0)),
        ("RF", lambda: RandomForestClassifier(n_estimators=100, random_state=0)),
    ]
    return specs


def build_admitted_ensemble(X, y, tolerance=0.06, cv=5, seed=0):
    """Admit models whose CV accuracy is within ``tolerance`` of the LDA baseline.

    Returns (name -> fitted model) for the Rashomon-admitted configurations and
    the baseline CV accuracy. The non-inferiority gate mirrors the FateMultiplicity
    admissibility idea (statistically equivalent fit, potentially conflicting
    per-cell calls).
    """
    specs = _model_specs()
    cv_acc = {}
    for name, ctor in specs:
        cv_acc[name] = float(cross_val_score(
            ctor(), X, y, cv=cv, scoring="accuracy").mean())
    base_cv = cv_acc["LDA"]
    admitted = {}
    for name, ctor in specs:
        if cv_acc[name] >= base_cv - tolerance:
            admitted[name] = ctor().fit(X, y)
    return admitted, base_cv, cv_acc


def bootstrap_anchor_logits(X, y, Xte, n_boot=8, C=0.5, seed=0):
    """Homogeneous bootstrap refits of one anchor -> logits (for rho calibration)."""
    rng = np.random.default_rng(seed)
    n = len(y)
    logits = []
    for _ in range(n_boot):
        idx = rng.integers(0, n, size=n)
        mdl = LogisticRegression(C=C, max_iter=2000).fit(X[idx], y[idx])
        logits.append(_logits(mdl.predict_proba(Xte)))
    return np.stack(logits)


# ------------------------------------------------------------- one experiment
def run_certification_experiment(n=600, sigma=3.0, tolerance=0.06, seed=0,
                                 calib_confidence=0.9, rho=None, cv=5):
    X, y, _ = make_goldstandard(n=n, sigma=sigma, seed=seed)
    half = n // 2
    Xtr, ytr, Xte, yte = X[:half], y[:half], X[half:], y[half:]
    K = len(np.unique(y))

    admitted, base_cv, _ = build_admitted_ensemble(
        Xtr, ytr, tolerance=tolerance, cv=cv, seed=seed)
    baseline = admitted["LDA"]
    p0 = baseline.predict_proba(Xte)
    kstar = p0.argmax(axis=1)

    m_single = _decision_margin(p0, kstar)
    ens_margins = [m_single]
    for name, mdl in admitted.items():
        if name == "LDA":
            continue
        ens_margins.append(_decision_margin(mdl.predict_proba(Xte), kstar))
    m_rash = np.vstack(ens_margins).min(axis=0)  # FM infimum

    # structural box with an L1 budget calibrated from homogeneous anchor refits
    L0 = _logits(p0)
    boot_L = bootstrap_anchor_logits(Xtr, ytr, Xte, n_boot=8, seed=seed)
    if rho is None:
        rho_cal, _ = rho_from_bootstrap_anchors(
            boot_L, L_ref=L0, confidence=calib_confidence)
    else:
        rho_cal = float(rho)
    sharp = structural_sharp_set(L0, rho=rho_cal, enforce_order=False)
    lo = sharp[[f"sharp_lo_{x}" for x in _FATE[:K]]].to_numpy(float)
    hi = sharp[[f"sharp_hi_{x}" for x in _FATE[:K]]].to_numpy(float)
    lo_k = lo[np.arange(len(kstar)), kstar]
    hi_other = hi.copy()
    hi_other[np.arange(len(kstar)), kstar] = -np.inf
    m_struct = lo_k - hi_other.max(axis=1)

    error = (kstar != yte).astype(int)
    n_admitted = len(admitted)

    def _auc(margin):
        if len(np.unique(error)) < 2:
            return np.nan
        return float(roc_auc_score(error, -margin))  # small margin -> error

    return {
        "auc_single": _auc(m_single),
        "auc_rashomon": _auc(m_rash),
        "auc_structural": _auc(m_struct),
        "error_rate": float(error.mean()),
        "rho": float(rho_cal),
        "n_admitted": int(n_admitted),
        "baseline_cv": float(base_cv),
        "n_test": int(len(yte)),
        "margins": {"single": m_single, "rashomon": m_rash,
                    "structural": m_struct},
        "error_flag": error,
    }


# ------------------------------------------------------------- replicated study
def replicate_study(n_reps=50, n=600, sigma=3.0, tolerance=0.06,
                    calib_confidence=0.9, seed0=0):
    """Independent replications; returns per-rep AUC table and a summary."""
    rows = []
    for r in range(n_reps):
        res = run_certification_experiment(
            n=n, sigma=sigma, tolerance=tolerance, seed=seed0 + r,
            calib_confidence=calib_confidence)
        rows.append({k: res[k] for k in
                     ("auc_single", "auc_rashomon", "auc_structural",
                      "error_rate", "rho", "n_admitted")})
    df = pd.DataFrame(rows)
    return df, summarize_replicates(df)


def _boot_ci(diff, n_boot=2000, seed=0):
    rng = np.random.default_rng(seed)
    d = np.asarray(diff)
    d = d[~np.isnan(d)]
    if len(d) < 2:
        return (np.nan, np.nan)
    means = np.array([rng.choice(d, len(d), replace=True).mean()
                      for _ in range(n_boot)])
    return float(np.quantile(means, 0.025)), float(np.quantile(means, 0.975))


def summarize_replicates(df):
    """Mean (SD) AUCs plus paired differences with bootstrap 95% CIs."""
    summary = {}
    for c in ("auc_single", "auc_rashomon", "auc_structural"):
        summary[c] = {"mean": float(df[c].mean()),
                      "sd": float(df[c].std(ddof=1))}
    d_sr = df["auc_structural"] - df["auc_rashomon"]
    d_rs = df["auc_single"] - df["auc_rashomon"]
    d_sg = df["auc_single"] - df["auc_structural"]
    summary["paired"] = {
        "structural_minus_rashomon": {
            "mean": float(d_sr.mean()), "ci95": _boot_ci(d_sr)},
        "single_minus_rashomon": {
            "mean": float(d_rs.mean()), "ci95": _boot_ci(d_rs)},
        "single_minus_structural": {
            "mean": float(d_sg.mean()), "ci95": _boot_ci(d_sg)},
    }
    summary["mean_error_rate"] = float(df["error_rate"].mean())
    summary["mean_rho"] = float(df["rho"].mean())
    summary["mean_n_admitted"] = float(df["n_admitted"].mean())
    return summary


def rho_sensitivity(seed=0, rho_grid=None, **kw):
    """Structural AUC across an L1-budget grid (robustness to the budget choice)."""
    if rho_grid is None:
        rho_grid = (0.15, 0.30, 0.50, 0.75, 1.00)
    rows = []
    for r in rho_grid:
        res = run_certification_experiment(rho=float(r), seed=seed, **kw)
        rows.append({"rho": float(r),
                     "auc_structural": res["auc_structural"],
                     "auc_rashomon": res["auc_rashomon"],
                     "auc_single": res["auc_single"]})
    return pd.DataFrame(rows)


# ----------------------------------------------------- shared-confounding stress
def make_confounded_goldstandard(n=600, K=3, d=12, sigma=3.0,
                                 frac_hard=0.18, seed=0):
    """Gold standard with a latent subgroup carrying a *shared* systematic bias.

    The hard subgroup keeps its true label but its features are pushed toward the
    centre of the next fate, so every feature-trained model inherits the same
    error. The bias is constant across resampling (it lives in the conditional
    mean), which is exactly the structure resampling-based certificates cannot see.
    """
    rng = np.random.default_rng(seed)
    X, y, centers = make_goldstandard(n=n, K=K, d=d, sigma=sigma, seed=seed)
    hard = rng.choice(n, size=int(n * frac_hard), replace=False)
    for i in hard:
        wrong = (y[i] + 1) % K
        X[i] = centers[wrong] + rng.normal(scale=sigma * 0.4, size=d)
    return X, y, hard


def confounding_stress_test(n=600, sigma=3.0, frac_hard=0.18, tolerance=0.08,
                            rho_grid=None, seed=0, cv=4, calib_confidence=0.9):
    """Empirical companion to theorem T10: confident-but-wrong under shared bias.

    Fits the CV-admitted ensemble on a confounded gold standard and reports, over
    a budget grid, the fraction of errors that the structural certificate still
    endorses (``confident_wrong``) and the fraction of cells certified. The
    Rashomon infimum and the bootstrap-calibrated budget are returned so the
    resampling blind spot is visible directly: the bootstrap budget stays small
    while only a much wider (externally informed) budget removes confident errors.
    """
    X, y, _ = make_confounded_goldstandard(
        n=n, sigma=sigma, frac_hard=frac_hard, seed=seed)
    half = n // 2
    Xtr, ytr, Xte, yte = X[:half], y[:half], X[half:], y[half:]
    K = len(np.unique(y))

    admitted, _, _ = build_admitted_ensemble(
        Xtr, ytr, tolerance=tolerance, cv=cv)
    p0 = admitted["LDA"].predict_proba(Xte)
    kstar = p0.argmax(axis=1)
    err = (kstar != yte)

    ens_margins = [_decision_margin(p0, kstar)]
    for name, mdl in admitted.items():
        if name != "LDA":
            ens_margins.append(_decision_margin(mdl.predict_proba(Xte), kstar))
    fm = np.vstack(ens_margins).min(axis=0)
    rash_cw = float(((fm > 0) & err).sum() / max(err.sum(), 1))

    L0 = _logits(p0)
    boot_L = bootstrap_anchor_logits(Xtr, ytr, Xte, n_boot=8, seed=seed)
    rho_boot, _ = rho_from_bootstrap_anchors(
        boot_L, L_ref=L0, confidence=calib_confidence)

    if rho_grid is None:
        rho_grid = (0.30, 0.45, 0.60, 0.75, 0.90, 1.00)
    rows = []
    for rho in rho_grid:
        sharp = structural_sharp_set(L0, rho=float(rho), enforce_order=False)
        lo = sharp[[f"sharp_lo_{x}" for x in _FATE[:K]]].to_numpy(float)
        hi = sharp[[f"sharp_hi_{x}" for x in _FATE[:K]]].to_numpy(float)
        lo_k = lo[np.arange(len(kstar)), kstar]
        hi_other = hi.copy()
        hi_other[np.arange(len(kstar)), kstar] = -np.inf
        sm = lo_k - hi_other.max(axis=1)
        rows.append({
            "rho": float(rho),
            "confident_wrong": float(((sm > 0) & err).sum() / max(err.sum(), 1)),
            "certified_fraction": float((sm > 0).mean())})
    return {
        "stress_curve": pd.DataFrame(rows),
        "rashomon_confident_wrong": rash_cw,
        "rho_bootstrap": float(rho_boot),
        "error_rate": float(err.mean()),
        "error_flag": err.astype(int),
        "rashomon_margin": fm}
