# -*- coding: utf-8 -*-
import json, re
with open(r"D:\LDAM_Metabolism\data\reference\opengwas_gwasinfo.json") as f:
    info = json.load(f)

# distinct categories
cats = {}
for d in info.values():
    c = str(d.get("category"))
    cats[c] = cats.get(c, 0) + 1
print("=== categories ===")
for c, n in sorted(cats.items(), key=lambda x: -x[1]):
    print(f"{n:>6}  {c}")

# sample prot-a records
print("\n=== sample prot-a records ===")
pa = [k for k in info if k.startswith("prot-a-")][:5]
for k in pa:
    print(k, "|", info[k].get("trait"), "| N", info[k].get("sample_size"))

# loose substring search for anchor proteins
print("\n=== loose anchor search across prot-* ===")
anchors = ["FDX1", "NFE2L2", "GPX4", "SLC7A11", "DLAT", "DLST", "LIAS",
           "NLRP3", "SLC3A2", "GCLC"]
for a in anchors:
    hits = [(k, d) for k, d in info.items()
            if k.startswith("prot-") and a.lower() in str(d.get("trait", "")).lower()]
    for k, d in hits[:4]:
        print(f"{a:<8} {k:<16} {str(d.get('trait'))[:46]} N={d.get('sample_size')}")
    if not hits:
        print(f"{a:<8} -- no prot-* hit")

# search any id/trait for eQTL-like batches
print("\n=== id prefixes (batch families) ===")
pref = {}
for k in info:
    p = re.split(r"-\d", k)[0]
    pref[p] = pref.get(p, 0) + 1
for p, n in sorted(pref.items(), key=lambda x: -x[1])[:30]:
    print(f"{n:>6}  {p}")
