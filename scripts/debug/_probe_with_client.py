# -*- coding: utf-8 -*-
import sys, json
sys.path.insert(0, r"D:\LDAM_Metabolism\scripts")
import _ogwas_client as og

# real server-side clumping for iron (ieu-a-1049)
th = og.get_tophits("ieu-a-1049", clump=1, preclumped=0)
print("TOPHITS n:", len(th))
print("keys:", sorted(th[0].keys()))
r0 = th[0]
print("sample:", {k: r0.get(k) for k in
      ("rsid", "beta", "se", "p", "ea", "nea", "eaf", "id", "chr", "position")})
rsids = [r["rsid"] for r in th]
print("rsids:", rsids)

# independent outcome ILAE all epilepsy
asr = og.get_associations("ieu-b-8", rsids)
print("\nASSOCIATIONS n:", len(asr))
print("keys:", sorted(asr[0].keys()))
print("sample:", {k: asr[0].get(k) for k in
      ("rsid", "beta", "se", "p", "ea", "nea", "eaf", "id", "mr_keep",
       "data_source.exposure", "data_source.outcome")})
# how many matched
print("matched rsids:", sorted(set(r["rsid"] for r in asr) & set(rsids)))
