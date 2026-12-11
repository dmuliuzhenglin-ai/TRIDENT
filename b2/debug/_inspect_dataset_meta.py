# -*- coding: utf-8 -*-
import json
with open(r"D:\LDAM_Metabolism\data\reference\opengwas_gwasinfo.json") as f:
    info = json.load(f)

def dump(ids):
    for did in ids:
        if did not in info:
            print(did, "NOT FOUND"); continue
        d = info[did]
        print(f"\n{did}: {d.get('trait')}")
        for k in ("author", "year", "category", "subcategory", "population",
                  "build", "n", "ncase", "ncontrol", "sample_size", "nsnp",
                  "group_name", "sex", "mr", "pmid", "doi"):
            print(f"   {k}: {d.get(k)}")

dump(["ieu-b-8", "ieu-b-9", "ieu-b-10", "ebi-a-GCST90018840",
      "ebi-a-GCST90018620", "finn-b-G6_EPLEPSY", "finn-b-G6_STATUSEPI",
      "ieu-a-1050", "ieu-b-5115", "ukb-b-20447"])

# search pQTL (prot-a) for anchor genes
print("\n\n=== anchor-gene pQTL (prot-a/prot-c) ===")
anchors = ["FDX1", "NFE2L2", "GPX4", "SLC7A11", "DLAT", "DLST",
           "LIAS", "NLRP3", "SLC3A2", "GCLC"]
for did, d in info.items():
    if did.startswith(("prot-a-", "prot-c-")):
        t = str(d.get("trait", ""))
        for a in anchors:
            if t.lower().startswith(a.lower() + " ") or t.lower() == a.lower():
                print(f"{did:<18} {t[:50]} N={d.get('sample_size')}")

# what categories exist for eQTL / molecular
print("\n=== categories containing 'qtl' or 'expression' ===")
cats = {}
for did, d in info.items():
    c = str(d.get("category", ""))
    if "qtl" in c.lower() or "expression" in c.lower():
        cats[c] = cats.get(c, 0) + 1
for c, n in sorted(cats.items(), key=lambda x: -x[1]):
    print(f"{n:>6}  {c}")
