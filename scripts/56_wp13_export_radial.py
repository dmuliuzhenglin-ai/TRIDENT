# -*- coding: utf-8 -*-
"""Export per-SNP standardized radial residuals for the one pair with an outlier."""
import sys, os
_HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(_HERE)
sys.path.insert(0, _HERE)
sys.path.insert(0, os.path.join(ROOT, "demos"))
import _ogwas_client as og
import mendelian as mrd
import numpy as np, pandas as pd
from scipy import stats

# reuse the harmonized builder from the main run by re-importing its cache logic
C13 = os.path.join(ROOT, "data", "processed", "wp13_endpoint_cache.json")
C12 = os.path.join(ROOT, "data", "processed", "wp12_endpoint_cache.json")
import json
c13 = json.load(open(C13)); c12 = json.load(open(C12))
def tophits_one(eid):
    k = "tophits|" + eid
    return c13.get(k) or c12.get(k)
def assoc_one(oid, rsid):
    k = "assoc|" + oid + "|" + rsid
    return c13.get(k) or c12.get(k)

eid, oid = "ieu-a-1052", "ieu-b-9"
th = {r["rsid"]: r for r in tophits_one(eid)}
rows = []
for rsid, er in th.items():
    got = assoc_one(oid, rsid)
    if not got or got[0]["rsid"] != rsid: continue
    rc = got[0]
    rows.append({"snp": rsid, "beta.exposure": er["beta"], "se.exposure": er["se"],
                 "beta.outcome": rc["beta"], "se.outcome": rc["se"],
                 "ea.exposure": er["ea"], "oa.exposure": er["nea"],
                 "ea.outcome": rc["ea"], "oa.outcome": rc["nea"]})
h = mrd.harmonize(pd.DataFrame(rows))
bx = h["beta.exposure"].to_numpy(float); by = h["beta.outcome"].to_numpy(float)
sy = h["se.outcome"].to_numpy(float)
b0, _ = mrd.ivw(bx, by, None, sy)
zres = (by - b0 * bx) / sy
zcrit = stats.norm.ppf(1 - 0.05 / (2 * len(h)))
out = pd.DataFrame({"snp": h["snp"], "z_residual": zres,
                    "critical": zcrit, "is_outlier": np.abs(zres) > zcrit})
outd = os.path.join(ROOT, "results", "wp13_figdata")
os.makedirs(outd, exist_ok=True)
out.to_csv(os.path.join(outd, "radial_residuals.csv"), index=False)
print(out.to_string(index=False, float_format=lambda x: f"{x:.4g}"))
