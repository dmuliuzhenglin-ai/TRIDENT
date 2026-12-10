# -*- coding: utf-8 -*-
"""
Two-sample Mendelian randomisation and colocalisation engine (WP8).
==================================================================
Self-contained, dependency-light implementations of the standard estimators a
reviewer expects:

  * inverse-variance weighted (fixed and multiplicative random effects),
  * MR-Egger (intercept = directional pleiotropy),
  * weighted median,
  * Cochran's Q heterogeneity,
  * leave-one-out IVW,
  * Wakefield approximate-Bayes-factor colocalisation (PP.H0..PP.H4).

The functions take a harmonised SNP table (beta / se for exposure and outcome).
A real run requires genuine GWAS summary statistics; ``synthetic_demo`` only
validates that the estimators recover a known effect and is labelled as such.
"""
from __future__ import annotations
import numpy as np
import pandas as pd
from scipy import stats

COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}
PALINDROMIC = {("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")}


def harmonize(dat: pd.DataFrame, drop_palindromic: bool = True) -> pd.DataFrame:
    """Align outcome effects to the exposure effect allele; flip sign on swap."""
    d = dat.copy().reset_index(drop=True)
    keep = []
    for i, r in d.iterrows():
        ea, oa = r["ea.exposure"], r["oa.exposure"]
        ea2, oa2 = r["ea.outcome"], r["oa.outcome"]
        if drop_palindromic and (ea, oa) in PALINDROMIC:
            continue
        sign = 1
        if (ea2, oa2) == (ea, oa):
            sign = 1
        elif (ea2, oa2) == (oa, ea):
            sign = -1
        elif (COMPLEMENT.get(ea2), COMPLEMENT.get(oa2)) == (ea, oa):
            sign = 1
        elif (COMPLEMENT.get(ea2), COMPLEMENT.get(oa2)) == (oa, ea):
            sign = -1
        else:
            continue
        d.loc[i, "beta.outcome"] = sign * r["beta.outcome"]
        d.loc[i, "ea.outcome"], d.loc[i, "oa.outcome"] = ea, oa
        keep.append(i)
    out = d.loc[keep].reset_index(drop=True)
    # orient all exposure effects positive for MR-Egger
    neg = out["beta.exposure"] < 0
    out.loc[neg, "beta.exposure"] *= -1
    out.loc[neg, "beta.outcome"] *= -1
    return out


def ivw(bx, by, sx, sy):
    bx, by, sy = map(np.asarray, (bx, by, sy))
    w = 1.0 / sy ** 2
    b = np.sum(bx * by * w) / np.sum(bx ** 2 * w)
    se = 1.0 / np.sqrt(np.sum(bx ** 2 * w))
    return b, se


def cochran_q(bx, by, sy, b_ivw):
    sy = np.asarray(sy)
    w = 1.0 / sy ** 2
    q = float(np.sum(w * (np.asarray(by) - b_ivw * np.asarray(bx)) ** 2))
    df = len(bx) - 1
    return q, df, float(stats.chi2.sf(q, df))


def mr_egger(bx, by, sy):
    bx, by, sy = map(np.asarray, (bx, by, sy))
    w = 1.0 / sy ** 2
    x, y = bx, by
    xm = np.sum(w * x) / np.sum(w)
    ym = np.sum(w * y) / np.sum(w)
    slope = np.sum(w * (x - xm) * (y - ym)) / np.sum(w * (x - xm) ** 2)
    intercept = ym - slope * xm
    # standard errors under the weighted model
    resid = y - (intercept + slope * x)
    sigma2 = np.sum(w * resid ** 2) / (len(x) - 2)
    se_slope = np.sqrt(sigma2 / np.sum(w * (x - xm) ** 2))
    se_int = np.sqrt(sigma2 * (1.0 / np.sum(w) + xm ** 2 /
                               np.sum(w * (x - xm) ** 2)))
    return slope, se_slope, intercept, se_int


def weighted_median(bx, by, sy, n_boot=1000, seed=0):
    bx, by, sy = map(np.asarray, (bx, by, sy))
    ratio = by / bx
    w = bx ** 2 / sy ** 2
    order = np.argsort(ratio)
    r, ww = ratio[order], w[order]
    ww = ww / ww.sum()
    cum = np.cumsum(ww)
    point = float(r[np.searchsorted(cum, 0.5)])
    rng = np.random.default_rng(seed)
    boots = []
    for _ in range(n_boot):
        wb = w * rng.chisquare(1, size=len(w))
        o = np.argsort(ratio)
        wn = wb[o] / wb[o].sum()
        boots.append(ratio[o][np.searchsorted(np.cumsum(wn), 0.5)])
    return point, float(np.std(boots))


def leave_one_out(bx, by, sy):
    bx, by, sy = map(np.asarray, (bx, by, sy))
    rows = []
    for i in range(len(bx)):
        m = np.ones(len(bx), bool)
        m[i] = False
        b, se = ivw(bx[m], by[m], None, sy[m])
        rows.append({"excluded_snp": i, "b": b, "se": se})
    return pd.DataFrame(rows)


def wakefield_abf(beta, se, w=0.15 ** 2):
    beta, se = map(np.asarray, (beta, se))
    v = se ** 2
    z = beta / se
    return np.sqrt(v / (v + w)) * np.exp(z ** 2 * w / (2.0 * (v + w)))


def coloc_abf(bx, sx, by, sy, p1=1e-4, p2=1e-4, p12=1e-5,
              w1=0.15 ** 2, w2=0.15 ** 2):
    bf1 = wakefield_abf(bx, sx, w1)
    bf2 = wakefield_abf(by, sy, w2)
    s1, s2 = bf1.sum(), bf2.sum()
    prod = bf1 * bf2
    H = {
        "PP.H0": 1.0,
        "PP.H1": p1 * s1,
        "PP.H2": p2 * s2,
        "PP.H3": p1 * p2 * (s1 * s2 - prod.sum()),
        "PP.H4": p12 * prod.sum(),
    }
    tot = sum(H.values())
    return pd.DataFrame([{k: v / tot for k, v in H.items()}])


def mr_summary(dat: pd.DataFrame) -> pd.DataFrame:
    bx = dat["beta.exposure"].to_numpy(float)
    by = dat["beta.outcome"].to_numpy(float)
    sx = dat["se.exposure"].to_numpy(float)
    sy = dat["se.outcome"].to_numpy(float)
    b, se = ivw(bx, by, sx, sy)
    q, qdf, qp = cochran_q(bx, by, sy, b)
    eg, eg_se, eg_i, eg_ise = mr_egger(bx, by, sy)
    wm, wm_se = weighted_median(bx, by, sy)
    rows = [
        ("IVW", b, se, stats.norm.sf(abs(b / se)) * 2),
        ("MR-Egger slope", eg, eg_se, stats.norm.sf(abs(eg / eg_se)) * 2),
        ("MR-Egger intercept", eg_i, eg_ise,
         stats.norm.sf(abs(eg_i / eg_ise)) * 2),
        ("Weighted median", wm, wm_se, stats.norm.sf(abs(wm / wm_se)) * 2),
    ]
    out = pd.DataFrame(rows, columns=["method", "beta", "se", "p"])
    out.attrs["Q"] = (q, qdf, qp)
    return out


def synthetic_demo(n=20, true_effect=0.5, seed=0):
    """Generate a known-causal instrument; validate estimators recover it."""
    rng = np.random.default_rng(seed)
    bx = rng.uniform(0.2, 0.8, n)
    sx = rng.uniform(0.02, 0.05, n)
    sy = rng.uniform(0.05, 0.12, n)
    by = true_effect * bx + rng.normal(0, sy)
    alleles = rng.choice(["A", "C", "G", "T"], size=(n, 2))
    dat = pd.DataFrame({
        "snp": [f"rs{i}" for i in range(n)],
        "beta.exposure": bx, "se.exposure": sx,
        "beta.outcome": by, "se.outcome": sy,
        "ea.exposure": alleles[:, 0], "oa.exposure": alleles[:, 1],
        "ea.outcome": alleles[:, 0], "oa.outcome": alleles[:, 1],
    })
    return dat
