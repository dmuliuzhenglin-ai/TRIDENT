# -*- coding: utf-8 -*-
import sys
sys.path.insert(0, r"D:\LDAM_Metabolism\scripts")
import _ogwas_client as og

# reverse-direction exposures: epilepsy tophits
for eid in ["ieu-b-8", "ieu-b-9", "ieu-b-10", "finn-b-G6_EPLEPSY"]:
    th = og.get_tophits(eid, clump=1, preclumped=0)
    neaf = sum(1 for r in th if r.get("eaf") is not None)
    print(f"{eid:<20} n={len(th):>3} with_eaf={neaf}")
    if th:
        print("   sample:", {k: th[0].get(k) for k in
              ("rsid", "beta", "se", "eaf", "ea", "nea")})

# check eaf in a primary exposure tophit and its outcome association
th = og.get_tophits("ieu-a-1049", clump=1, preclumped=0)
print("\niron exposure tophit eaf:", [r.get("eaf") for r in th])
a = og.get_associations("ieu-b-8", ["rs1800562"], proxies=0)
print("outcome assoc rs1800562 eaf:", a[0].get("eaf") if a else None)
