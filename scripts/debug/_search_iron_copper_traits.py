# -*- coding: utf-8 -*-
import json
with open(r"D:\LDAM_Metabolism\data\reference\opengwas_gwasinfo.json") as f:
    info = json.load(f)

# prot-c naming samples
print("=== prot-c samples ===")
for k in [k for k in info if k.startswith("prot-c-")][:8]:
    print(k, "|", info[k].get("trait"), "| N", info[k].get("sample_size"))

# global iron/copper/transferrin biomarker search
print("\n=== iron / transferrin / copper biomarkers ===")
kw = ["iron", "ferritin", "transferrin", "copper", "cupr", "ceruloplasmin"]
for k, d in info.items():
    t = str(d.get("trait", "")).lower()
    if any(w in t for w in kw) and d.get("category") in ("Continuous", "Risk factor", "NA"):
        print(f"{k:<22} N={str(d.get('sample_size')):>8} {d.get('trait')[:55]}")
