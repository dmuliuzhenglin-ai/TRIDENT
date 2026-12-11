# -*- coding: utf-8 -*-
"""Export tidy data for the WP12 R figure (forest, scatter, coloc, LOO)."""
import sys, os, json
_HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(_HERE)
sys.path.insert(0, _HERE)
sys.path.insert(0, os.path.join(ROOT, "demos"))
import _ogwas_client as og
import mendelian as mrd
import pandas as pd, numpy as np

OUTD = os.path.join(ROOT, "results", "wp12_figdata")
os.makedirs(OUTD, exist_ok=True)

est = pd.read_csv(os.path.join(ROOT, "results", "wp12_mr_estimates.csv"))
coloc = pd.read_csv(os.path.join(ROOT, "results", "wp12_mr_coloc.csv"))
loo = pd.read_csv(os.path.join(ROOT, "results", "wp12_mr_leave_one_out.csv"))

# A. forest: IVW/Wald only
forest = est[est.method.isin(["IVW", "Wald ratio"])].copy()
def cohort(o):
    return "ILAE" if "ILAE" in o else ("Sakaue" if "Sakaue" in o else "FinnGen")
forest["cohort"] = forest["outcome"].map(cohort)
forest["label"] = forest["exposure"] + " | " + forest["outcome"]
forest = forest.sort_values(["exposure", "outcome"])
forest.to_csv(os.path.join(OUTD, "forest.csv"), index=False)

# B. scatter: large ferritin (ieu-b-5115) -> Sakaue EUR (ebi-a-GCST90018840)
eid, oid = "ieu-b-5115", "ebi-a-GCST90018840"
th = {r["rsid"]: r for r in og.get_tophits(eid, clump=1, preclumped=0)}
rows = []
for rsid, er in th.items():
    got = og.get_associations(oid, [rsid], proxies=0)
    if got and got[0]["rsid"] == rsid:
        rc = got[0]
        rows.append({"snp": rsid,
                     "beta.exposure": er["beta"], "se.exposure": er["se"],
                     "beta.outcome": rc["beta"], "se.outcome": rc["se"],
                     "ea.exposure": er["ea"], "oa.exposure": er["nea"],
                     "ea.outcome": rc["ea"], "oa.outcome": rc["nea"]})
hdat = mrd.harmonize(pd.DataFrame(rows))
bx = hdat["beta.exposure"].to_numpy(float); by = hdat["beta.outcome"].to_numpy(float)
sx = hdat["se.exposure"].to_numpy(float); sy = hdat["se.outcome"].to_numpy(float)
b_ivw, _ = mrd.ivw(bx, by, sx, sy)
b_wm, _ = mrd.weighted_median(bx, by, sy)
eg, egse, egi, egise = mrd.mr_egger(bx, by, sy)
hdat.to_csv(os.path.join(OUTD, "scatter_points.csv"), index=False)
pd.DataFrame([{"ivw": b_ivw, "wm": b_wm, "egger_slope": eg,
               "egger_intercept": egi, "n": len(hdat)}]).to_csv(
    os.path.join(OUTD, "scatter_fits.csv"), index=False)

# C. coloc heatmap (PP.H4)
coloc.to_csv(os.path.join(OUTD, "coloc.csv"), index=False)

# D. LOO: transferrin (ieu-a-1052) -> ILAE all (ieu-b-8)
lood = loo[(loo.exposure_id == "ieu-a-1052") & (loo.outcome_id == "ieu-b-8")].copy()
lood.to_csv(os.path.join(OUTD, "loo.csv"), index=False)
# overall IVW reference for that pair
ref = est[(est.exposure_id == "ieu-a-1052") & (est.outcome_id == "ieu-b-8") &
          (est.method == "IVW")].iloc[0]
pd.DataFrame([{"overall_b": ref["beta"], "overall_lo": ref["ci_low"],
               "overall_hi": ref["ci_high"]}]).to_csv(
    os.path.join(OUTD, "loo_ref.csv"), index=False)

print("exported to", OUTD)
print("forest rows:", len(forest), "scatter n:", len(hdat), "coloc:", len(coloc),
      "loo:", len(lood))
