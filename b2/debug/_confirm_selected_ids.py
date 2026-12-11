# -*- coding: utf-8 -*-
import json
info = json.load(open(r"D:\LDAM_Metabolism\data\reference\opengwas_gwasinfo.json"))
ids = ["ieu-a-1049", "ieu-a-1050", "ieu-a-1051", "ieu-a-1052",
       "ieu-a-1073", "ieu-a-1074", "ukb-b-20447", "ieu-b-5115",
       "ieu-b-8", "ieu-b-9", "ieu-b-10",
       "ebi-a-GCST90018840", "ebi-a-GCST90018620",
       "finn-b-G6_EPLEPSY", "finn-b-G6_STATUSEPI",
       "finn-b-G6_FOCAL_EPI", "finn-b-G6_GENERAL_EPI"]
for i in ids:
    d = info.get(i)
    if not d:
        print(i, "NOT FOUND"); continue
    print(f"{i:<22} {d.get('trait')[:42]:<42} N={str(d.get('sample_size')):>8} "
          f"unit={d.get('unit')} ncase={d.get('ncase')} build={d.get('build')}")
# search finn-b epilepsy subtypes
print("\n-- finn-b G6 epilepsy-like --")
for k, d in info.items():
    if k.startswith("finn-b-G6"):
        print(k, "|", d.get("trait"), "| ncase", d.get("ncase"))
