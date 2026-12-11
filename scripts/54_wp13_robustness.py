# -*- coding: utf-8 -*-
"""WP13: robustness & directionality pack for the real two-sample MR.

Five blocks, all from genuine OpenGWAS summary statistics:
  1. Steiger directionality (primary pairs) + reverse-direction MR (epilepsy -> metals)
  2. Statistical power / minimum detectable OR
  3. Fixed-effect meta-analysis across independent European-ancestry cohorts
  4. Multivariable MR (GIS iron panel) via weighted least squares
  5. Radial / standardised-residual outlier correction (PRESSO-like)
"""
import sys, os, json
_HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(_HERE)
sys.path.insert(0, _HERE)
sys.path.insert(0, os.path.join(ROOT, "demos"))
import _ogwas_client as og
import mendelian as mrd
import numpy as np, pandas as pd
from scipy import stats

R = os.path.join(ROOT, "results")
C13 = os.path.join(ROOT, "data", "processed", "wp13_endpoint_cache.json")
C12 = os.path.join(ROOT, "data", "processed", "wp12_endpoint_cache.json")
c13 = json.load(open(C13)) if os.path.exists(C13) else {}
c12 = json.load(open(C12)) if os.path.exists(C12) else {}

def save13():
    tmp = C13 + ".tmp"
    json.dump(c13, open(tmp, "w")); os.replace(tmp, C13)

def tophits_one(eid):
    k = "tophits|" + eid
    if k in c13: return c13[k]
    if k in c12: return c12[k]
    c13[k] = og.get_tophits(eid, clump=1, preclumped=0); save13(); return c13[k]

def assoc_one(oid, rsid):
    k = "assoc|" + oid + "|" + rsid
    if k in c13: return c13[k]
    if k in c12: return c12[k]
    c13[k] = og.get_associations(oid, [rsid], proxies=0); save13(); return c13[k]

est = pd.read_csv(os.path.join(R, "wp12_mr_estimates.csv"))
ivw_tab = est[est.method.isin(["IVW", "Wald ratio"])].copy()
diag = pd.read_csv(os.path.join(R, "wp12_mr_diagnostics.csv"))
gwinfo = json.load(open(os.path.join(ROOT, "data", "reference", "opengwas_gwasinfo.json")))

# ---------------------------------------------------------------
# Block 1a: Steiger directionality on the primary harmonised pairs
# ---------------------------------------------------------------
steiger_rows = []
harm_cache = {}
def harmonized_pair(eid, oid):
    """Rebuild harmonised table (with eaf) for a primary pair."""
    key = eid + "|" + oid
    if key in harm_cache: return harm_cache[key]
    th = {r["rsid"]: r for r in tophits_one(eid)}
    rows = []
    for rsid, er in th.items():
        got = assoc_one(oid, rsid)
        if not got or got[0]["rsid"] != rsid: continue
        rc = got[0]
        rows.append({"snp": rsid,
                     "beta.exposure": er["beta"], "se.exposure": er["se"],
                     "beta.outcome": rc["beta"], "se.outcome": rc["se"],
                     "ea.exposure": er["ea"], "oa.exposure": er["nea"],
                     "ea.outcome": rc["ea"], "oa.outcome": rc["nea"],
                     "eaf": rc.get("eaf") if rc.get("eaf") is not None else er.get("eaf")})
    if not rows:
        harm_cache[key] = None; return None
    h = mrd.harmonize(pd.DataFrame(rows))
    # carry eaf by rsid
    eafmap = {r["snp"]: r["eaf"] for r in rows}
    h["eaf"] = h["snp"].map(eafmap)
    harm_cache[key] = h; return h

for _, r in ivw_tab.iterrows():
    eid, oid = r["exposure_id"], r["outcome_id"]
    h = harmonized_pair(eid, oid)
    if h is None or h["eaf"].isna().any():
        steiger_rows.append({"exposure_id": eid, "outcome_id": oid, "n_snp": 0 if h is None else len(h),
                             "r2_exposure": np.nan, "r2_outcome": np.nan,
                             "correct_direction": None, "steiger_p": np.nan,
                             "note": "EAF unavailable" if h is not None else "no pair"})
        continue
    maf = np.minimum(h["eaf"].to_numpy(), 1 - h["eaf"].to_numpy())
    r2x = np.sum(2 * maf * (1 - maf) * h["beta.exposure"].to_numpy() ** 2)
    r2y = np.sum(2 * maf * (1 - maf) * h["beta.outcome"].to_numpy() ** 2)
    nx = gwinfo[eid].get("sample_size") or 0
    ny = gwinfo[oid].get("sample_size") or 0
    # Fisher-z comparison of the two summed correlations
    rx, ry = np.sqrt(max(r2x, 0)), np.sqrt(max(r2y, 0))
    neff = max(min(nx, ny), 2)
    z = (np.arctanh(min(rx, 0.999)) - np.arctanh(min(ry, 0.999))) * np.sqrt(neff - 3)
    sp = 2 * stats.norm.sf(abs(z))
    steiger_rows.append({"exposure_id": eid, "outcome_id": oid, "n_snp": len(h),
                         "r2_exposure": r2x, "r2_outcome": r2y,
                         "correct_direction": bool(r2x > r2y), "steiger_p": sp, "note": ""})
steiger = pd.DataFrame(steiger_rows)
steiger.to_csv(os.path.join(R, "wp13_steiger.csv"), index=False)

# ---------------------------------------------------------------
# Block 1b: reverse-direction MR (ILAE epilepsy -> metal biomarkers)
# ---------------------------------------------------------------
rev_rows = []
rev_exposure = "ieu-b-8"
th = {r["rsid"]: r for r in tophits_one(rev_exposure)}
for biomarker in ["ieu-a-1049", "ieu-a-1050", "ieu-a-1052", "ieu-a-1073"]:
    rows = []
    for rsid, er in th.items():
        got = assoc_one(biomarker, rsid)
        if not got or got[0]["rsid"] != rsid: continue
        rc = got[0]
        rows.append({"snp": rsid,
                     "beta.exposure": er["beta"], "se.exposure": er["se"],
                     "beta.outcome": rc["beta"], "se.outcome": rc["se"],
                     "ea.exposure": er["ea"], "oa.exposure": er["nea"],
                     "ea.outcome": rc["ea"], "oa.outcome": rc["nea"]})
    if not rows:
        rev_rows.append({"exposure": "Epilepsy (ILAE)", "outcome_id": biomarker,
                         "n_snp": 0, "beta": np.nan, "se": np.nan, "p": np.nan}); continue
    h = mrd.harmonize(pd.DataFrame(rows))
    bx = h["beta.exposure"].to_numpy(float); by = h["beta.outcome"].to_numpy(float)
    sx = h["se.exposure"].to_numpy(float); sy = h["se.outcome"].to_numpy(float)
    b, se = mrd.ivw(bx, by, sx, sy)
    rev_rows.append({"exposure": "Epilepsy (ILAE)", "outcome_id": biomarker, "n_snp": len(h),
                     "beta": b, "se": se, "p": 2 * stats.norm.sf(abs(b / se))})
reverse = pd.DataFrame(rev_rows)
reverse.to_csv(os.path.join(R, "wp13_reverse_mr.csv"), index=False)

# ---------------------------------------------------------------
# Block 2: power / minimum detectable OR
# ---------------------------------------------------------------
z80, za = stats.norm.ppf(0.8), stats.norm.ppf(0.975)
power_rows = []
for _, r in ivw_tab.iterrows():
    se = r["se"]
    mdb = (z80 + za) * se
    row = {"exposure_id": r["exposure_id"], "outcome_id": r["outcome_id"],
           "n_snp": r["n_snp"], "ivw_se": se,
           "min_detectable_beta": mdb, "min_detectable_OR": np.exp(mdb)}
    for orv in (1.1, 1.2, 1.5):
        bt = np.log(orv)
        row[f"power_OR{orv}"] = float(stats.norm.cdf(bt / se - za))
    power_rows.append(row)
power = pd.DataFrame(power_rows)
power.to_csv(os.path.join(R, "wp13_power.csv"), index=False)

# ---------------------------------------------------------------
# Block 3: fixed-effect meta across independent European cohorts
# ---------------------------------------------------------------
meta_groups = {
    "ieu-a-1049": ["ieu-b-8", "ebi-a-GCST90018840", "finn-b-G6_EPLEPSY"],
    "ieu-a-1050": ["ieu-b-8", "ebi-a-GCST90018840", "finn-b-G6_EPLEPSY"],
    "ieu-b-5115": ["finn-b-G6_EPLEPSY", "ebi-a-GCST90018840"],
}
meta_rows = []
for eid, oids in meta_groups.items():
    sub = ivw_tab[(ivw_tab.exposure_id == eid) & (ivw_tab.outcome_id.isin(oids))]
    b = sub["beta"].to_numpy(); se = sub["se"].to_numpy()
    w = 1 / se ** 2
    pb = float(np.sum(b * w) / np.sum(w)); pse = float(1 / np.sqrt(np.sum(w)))
    q = float(np.sum(w * (b - pb) ** 2)); qp = stats.chi2.sf(q, len(b) - 1)
    i2 = max(0, (q - (len(b) - 1)) / q) * 100 if q > 0 else 0
    meta_rows.append({"exposure_id": eid, "cohorts": "+".join(sub.outcome_id),
                      "n_cohorts": len(sub), "pooled_beta": pb, "pooled_se": pse,
                      "p": 2 * stats.norm.sf(abs(pb / pse)), "Q": q, "Q_p": qp,
                      "I2_percent": i2, "pooled_OR": np.exp(pb)})
meta = pd.DataFrame(meta_rows)
meta.to_csv(os.path.join(R, "wp13_meta.csv"), index=False)

# ---------------------------------------------------------------
# Block 4: multivariable MR (GIS iron panel) -> ILAE outcomes
# ---------------------------------------------------------------
mvmr_exposures = ["ieu-a-1049", "ieu-a-1050", "ieu-a-1051", "ieu-a-1052"]
# union of clumped instruments
union = sorted(set(rs for e in mvmr_exposures for rs in
                   {r["rsid"] for r in tophits_one(e)}))
mvmr_rows = []
for oid in ["ieu-b-8", "ieu-b-9", "ieu-b-10"]:
    # reference allele orientation from first exposure
    X, y, sy, used = [], [], [], []
    ref_allele = {}
    for rsid in union:
        # reference ea/nea
        e0 = None
        for e in mvmr_exposures:
            recs = {r["rsid"]: r for r in tophits_one(e)}
            if rsid in recs: e0 = recs[rsid]; break
        ref_allele[rsid] = (e0["ea"], e0["nea"])
        xrow = []; ok = True
        for e in mvmr_exposures:
            got = assoc_one(e, rsid)
            if not got or got[0]["rsid"] != rsid: ok = False; break
            rc = got[0]
            b = rc["beta"]
            if (rc["ea"], rc["nea"]) == (e0["nea"], e0["ea"]): b = -b
            elif (rc["ea"], rc["nea"]) not in ((e0["ea"], e0["nea"]),):
                # complement alignment
                if (mrd.COMPLEMENT.get(rc["ea"]), mrd.COMPLEMENT.get(rc["nea"])) == (e0["nea"], e0["ea"]): b = -b
                elif (mrd.COMPLEMENT.get(rc["ea"]), mrd.COMPLEMENT.get(rc["nea"])) != (e0["ea"], e0["nea"]): ok = False; break
            xrow.append(b)
        ogot = assoc_one(oid, rsid)
        if not ogot or ogot[0]["rsid"] != rsid: ok = False
        if not ok: continue
        orc = ogot[0]; by = orc["beta"]
        if (orc["ea"], orc["nea"]) == (e0["nea"], e0["ea"]): by = -by
        X.append(xrow); y.append(by); sy.append(orc["se"]); used.append(rsid)
    if len(used) < len(mvmr_exposures) + 1:
        mvmr_rows.append({"outcome_id": oid, "n_snp": len(used), "exposure_id": "",
                          "beta": np.nan, "se": np.nan, "p": np.nan,
                          "note": "insufficient shared instruments"}); continue
    X = np.array(X); y = np.array(y); W = np.diag(1 / np.array(sy) ** 2)
    XtWX = X.T @ W @ X
    cov = np.linalg.pinv(XtWX)
    bv = cov @ X.T @ W @ y
    cond = np.linalg.cond(XtWX)
    for k, e in enumerate(mvmr_exposures):
        mvmr_rows.append({"outcome_id": oid, "n_snp": len(used), "exposure_id": e,
                          "beta": bv[k], "se": np.sqrt(max(cov[k, k], 0)),
                          "p": 2 * stats.norm.sf(abs(bv[k] / np.sqrt(max(cov[k, k], 1e-12)))),
                          "note": f"matrix condition={cond:.1f}"})
mvmr = pd.DataFrame(mvmr_rows)
mvmr.to_csv(os.path.join(R, "wp13_mvmr.csv"), index=False)

# ---------------------------------------------------------------
# Block 5: radial / standardised-residual outlier correction
# ---------------------------------------------------------------
rad_rows = []
for _, r in ivw_tab.iterrows():
    eid, oid = r["exposure_id"], r["outcome_id"]
    h = harmonized_pair(eid, oid)
    if h is None or len(h) < 2: continue
    bx = h["beta.exposure"].to_numpy(float); by = h["beta.outcome"].to_numpy(float)
    sy = h["se.outcome"].to_numpy(float)
    b0, _ = mrd.ivw(bx, by, None, sy)
    zres = (by - b0 * bx) / sy
    zcrit = stats.norm.ppf(1 - 0.05 / (2 * len(h)))
    out = np.abs(zres) > zcrit
    keep = ~out
    b1, se1 = mrd.ivw(bx[keep], by[keep], None, sy[keep])
    rad_rows.append({"exposure_id": eid, "outcome_id": oid, "n_snp": len(h),
                     "outliers": ",".join(h["snp"].to_numpy()[out]) if out.any() else "",
                     "n_outliers": int(out.sum()), "corrected_beta": b1,
                     "corrected_se": se1,
                     "corrected_p": 2 * stats.norm.sf(abs(b1 / se1)),
                     "original_beta": b0})
radial = pd.DataFrame(rad_rows)
radial.to_csv(os.path.join(R, "wp13_radial.csv"), index=False)

print("Steiger rows:", len(steiger), "| reverse:", len(reverse), "| power:", len(power),
      "| meta:", len(meta), "| mvmr:", len(mvmr), "| radial:", len(radial))
print("\nDONE.")
