# -*- coding: utf-8 -*-
"""WP12: authenticated real two-sample MR against OpenGWAS (JWT).

Design
------
Exposures (systemic iron/copper biomarkers, independent discovery cohorts):
  GIS 2014 iron panel (ieu-a-1049 iron, 1050 ferritin, 1051 transferrin
  saturation, 1052 transferrin), Evans 2013 serum copper (ieu-a-1073), and
  large UK Biobank iron/ferritin (ukb-b-20447, ieu-b-5115).
Outcomes (independent epilepsy GWAS, no sample overlap with the GIS/Evans
  exposures): ILAE 2018 all/generalized/focal (ieu-b-8/9/10), Sakaue 2021
  European & East-Asian (ebi-a-GCST90018840/18620), FinnGen epilepsy and
  status epilepticus (finn-b-G6_EPLEPSY/STATUSEPI).

Instruments are obtained with real server-side LD clumping (clump=1,
preclumped=0, r2=0.001, kb=5000, EUR); outcome betas are direct per-SNP
lookups (no proxies). No beta/SE is fabricated; every estimate is computed
from the returned summary statistics by demos/mendelian.py.
"""
import sys, os, json, time
_HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(_HERE)
sys.path.insert(0, _HERE)
sys.path.insert(0, os.path.join(ROOT, "demos"))
import _ogwas_client as og
import mendelian as mrd
import numpy as np
import pandas as pd
from scipy import stats

CACHE_PATH = os.path.join(ROOT, "data", "processed", "wp12_endpoint_cache.json")
RESULTS = os.path.join(ROOT, "results")
os.makedirs(RESULTS, exist_ok=True)

EXP = {
    "ieu-a-1049": "Iron (GIS 2014)",
    "ieu-a-1050": "Ferritin (GIS 2014)",
    "ieu-a-1051": "Transferrin saturation (GIS 2014)",
    "ieu-a-1052": "Transferrin (GIS 2014)",
    "ieu-a-1073": "Serum copper (Evans 2013)",
    "ukb-b-20447": "Iron (UK Biobank)",
    "ieu-b-5115": "Ferritin (UK Biobank)",
}
OUT = {
    "ieu-b-8": "Epilepsy, all (ILAE 2018)",
    "ieu-b-9": "Generalized epilepsy (ILAE 2018)",
    "ieu-b-10": "Focal epilepsy (ILAE 2018)",
    "ebi-a-GCST90018840": "Epilepsy, European (Sakaue 2021)",
    "ebi-a-GCST90018620": "Epilepsy, East Asian (Sakaue 2021)",
    "finn-b-G6_EPLEPSY": "Epilepsy (FinnGen)",
    "finn-b-G6_STATUSEPI": "Status epilepticus (FinnGen)",
}

pairs = []
for e in ["ieu-a-1049", "ieu-a-1050", "ieu-a-1051", "ieu-a-1052", "ieu-a-1073"]:
    for o in ["ieu-b-8", "ieu-b-9", "ieu-b-10"]:
        pairs.append((e, o))
for e in ["ieu-a-1049", "ieu-a-1050"]:
    for o in ["ebi-a-GCST90018840", "ebi-a-GCST90018620",
              "finn-b-G6_EPLEPSY", "finn-b-G6_STATUSEPI"]:
        pairs.append((e, o))
for e in ["ukb-b-20447", "ieu-b-5115"]:
    for o in ["finn-b-G6_EPLEPSY", "ebi-a-GCST90018840"]:
        pairs.append((e, o))

# ---- disk cache (raw endpoint payloads) ----
if os.path.exists(CACHE_PATH):
    cache = json.load(open(CACHE_PATH))
else:
    cache = {}

def save_cache():
    tmp = CACHE_PATH + ".tmp"
    with open(tmp, "w") as f:
        json.dump(cache, f)
    os.replace(tmp, CACHE_PATH)

def cached_tophits(eid):
    k = "tophits|" + eid
    if k not in cache:
        cache[k] = og.get_tophits(eid, clump=1, preclumped=0)
        save_cache()
    return cache[k]

def cached_outcome_snp(oid, rsid):
    k = "assoc|" + oid + "|" + rsid
    if k not in cache:
        cache[k] = og.get_associations(oid, [rsid], proxies=0)
        save_cache()
    return cache[k]

def pval(b, se):
    return float(stats.norm.sf(abs(b / se)) * 2)

est_rows, het_rows, coloc_rows, loo_rows, inst_rows, diag_rows = [], [], [], [], [], []

for pi, (eid, oid) in enumerate(pairs, 1):
    print(f"[{pi}/{len(pairs)}] {EXP[eid]} -> {OUT[oid]}", flush=True)
    try:
        th = cached_tophits(eid)
    except Exception as e:
        print("  tophits failed:", e); continue
    exp_by_rsid = {r["rsid"]: r for r in th}
    frame_rows, present = [], 0
    for rsid, er in exp_by_rsid.items():
        rec = None
        try:
            got = cached_outcome_snp(oid, rsid)
            if got:
                rec = got[0]
        except Exception as ex:
            print("   outcome lookup failed", rsid, ex)
        inst_rows.append({
            "exposure_id": eid, "exposure": EXP[eid],
            "outcome_id": oid, "outcome": OUT[oid], "rsid": rsid,
            "present_in_outcome": int(rec is not None),
            "beta.exposure": er["beta"], "se.exposure": er["se"],
            "p.exposure": er["p"], "ea.exposure": er["ea"], "oa.exposure": er["nea"],
            "F": (er["beta"] / er["se"]) ** 2,
            "beta.outcome": rec["beta"] if rec else np.nan,
            "se.outcome": rec["se"] if rec else np.nan,
            "p.outcome": rec["p"] if rec else np.nan,
            "ea.outcome": rec["ea"] if rec else None,
            "oa.outcome": rec["nea"] if rec else None,
        })
        if rec is None or rec["rsid"] != rsid:
            continue
        present += 1
        frame_rows.append({
            "snp": rsid,
            "beta.exposure": er["beta"], "se.exposure": er["se"],
            "beta.outcome": rec["beta"], "se.outcome": rec["se"],
            "ea.exposure": er["ea"], "oa.exposure": er["nea"],
            "ea.outcome": rec["ea"], "oa.outcome": rec["nea"],
        })

    n_clumped = len(th)
    if not frame_rows:
        diag_rows.append({"exposure_id": eid, "outcome_id": oid,
                          "n_clumped": n_clumped, "n_present": 0, "n_harmonized": 0,
                          "mean_F": np.nan, "min_F": np.nan, "note": "no overlapping SNP"})
        print("  no overlapping SNP"); continue

    raw = pd.DataFrame(frame_rows)
    dat = mrd.harmonize(raw, drop_palindromic=True)
    n = len(dat)
    bx = dat["beta.exposure"].to_numpy(float)
    by = dat["beta.outcome"].to_numpy(float)
    sx = dat["se.exposure"].to_numpy(float)
    sy = dat["se.outcome"].to_numpy(float)
    Fs = (bx / sx) ** 2

    def add_est(method, b, se):
        est_rows.append({"exposure_id": eid, "exposure": EXP[eid],
                         "outcome_id": oid, "outcome": OUT[oid], "n_snp": n,
                         "method": method, "beta": b, "se": se, "p": pval(b, se),
                         "ci_low": b - 1.96 * se, "ci_high": b + 1.96 * se})

    b_ivw, se_ivw = mrd.ivw(bx, by, sx, sy)
    add_est("IVW" if n > 1 else "Wald ratio", b_ivw, se_ivw)

    if n >= 2:
        q, qdf, qp = mrd.cochran_q(bx, by, sy, b_ivw)
        het_rows.append({"exposure_id": eid, "outcome_id": oid, "n_snp": n,
                         "Q": q, "df": qdf, "p": qp})
        loo = mrd.leave_one_out(bx, by, sy)
        for _, lr in loo.iterrows():
            loo_rows.append({"exposure_id": eid, "outcome_id": oid,
                             "excluded_snp": dat["snp"].iloc[int(lr["excluded_snp"])],
                             "b": lr["b"], "se": lr["se"], "p": pval(lr["b"], lr["se"])})
        co = mrd.coloc_abf(bx, sx, by, sy)
        rec = co.iloc[0].to_dict()
        rec.update({"exposure_id": eid, "outcome_id": oid, "n_snp": n})
        coloc_rows.append(rec)

    if n >= 3:
        eg, egse, egi, egise = mrd.mr_egger(bx, by, sy)
        add_est("MR-Egger slope", eg, egse)
        add_est("MR-Egger intercept", egi, egise)
        wm, wmse = mrd.weighted_median(bx, by, sy)
        add_est("Weighted median", wm, wmse)

    note = "ok" if n >= 3 else ("single SNP" if n == 1 else "two SNPs; IVW only")
    diag_rows.append({"exposure_id": eid, "outcome_id": oid, "n_clumped": n_clumped,
                      "n_present": present, "n_harmonized": n,
                      "mean_F": float(np.mean(Fs)), "min_F": float(np.min(Fs)), "note": note})
    print(f"  n={n} IVW b={b_ivw:.4f} p={pval(b_ivw, se_ivw):.4g}")

# ---- write tables ----
def write(rows, name):
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(RESULTS, name), index=False)
    print("wrote", name, len(df))

write(est_rows, "wp12_mr_estimates.csv")
write(het_rows, "wp12_mr_heterogeneity.csv")
write(coloc_rows, "wp12_mr_coloc.csv")
write(loo_rows, "wp12_mr_leave_one_out.csv")
write(inst_rows, "wp12_mr_instruments.csv")
write(diag_rows, "wp12_mr_diagnostics.csv")
print("\nDONE.")
