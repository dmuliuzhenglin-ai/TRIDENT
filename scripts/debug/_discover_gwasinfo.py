# -*- coding: utf-8 -*-
"""Fetch OpenGWAS gwasinfo catalog and locate relevant datasets."""
import ssl, json, urllib.request, os, time
ctx = ssl.create_default_context(); ctx.check_hostname = False
ctx.verify_mode = ssl.CERT_NONE
with open(os.environ["OPENGWAS_JWT_PATH"]) as f:
    token = f.read().strip()
url = "https://gwas-api.mrcieu.ac.uk/gwasinfo"
req = urllib.request.Request(url, headers={"Authorization": "Bearer " + token,
                                           "Accept": "application/json",
                                           "User-Agent": "Mozilla/5.0"})
t0 = time.time()
with urllib.request.urlopen(req, context=ctx, timeout=300) as r:
    raw = r.read()
print("gwasinfo bytes:", len(raw), "in", round(time.time()-t0,1), "s")
info = json.loads(raw.decode("utf-8"))
print("datasets:", len(info))
print("sample record keys:", list(next(iter(info.values())).keys()))
cat = os.path.join(r"D:\LDAM_Metabolism\data\reference", "opengwas_gwasinfo.json")
with open(cat, "w") as f:
    json.dump(info, f)
print("saved catalog:", cat)

def show(kw, field="trait", limit=25):
    print(f"\n### '{kw}'")
    n = 0
    for did, d in info.items():
        text = " ".join(str(d.get(k, "")) for k in
                        ("trait", "description", "category", "subcategory",
                         "population", "consortium", "id")).lower()
        if kw.lower() in text:
            print(f"{did:<24} N={str(d.get('n')):>9} {str(d.get('trait'))[:62]}")
            n += 1
            if n >= limit:
                break
    print("(shown", n, ")")

for kw in ["epilep", "seizure", "iron", "ferritin", "expression", "protein"]:
    show(kw)
