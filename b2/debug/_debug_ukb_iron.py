# -*- coding: utf-8 -*-
import sys
sys.path.insert(0, r"D:\LDAM_Metabolism\scripts")
import _ogwas_client as og

# 1. preclumped=1
a = og.get_tophits("ukb-b-20447", clump=1, preclumped=1)
print("preclumped=1 n:", len(a))
# 2. real clump, preclumped=0
b = og.get_tophits("ukb-b-20447", clump=1, preclumped=0)
print("clump=1 preclumped=0 n:", len(b))
# 3. no clumping at all (clump=0) -> raw significant hits
c = og.get_tophits("ukb-b-20447", clump=0, preclumped=0)
print("clump=0 raw n:", len(c))
if c:
    print("raw rsids:", [r["rsid"] for r in c[:15]])
    print("min p:", min(r["p"] for r in c))
