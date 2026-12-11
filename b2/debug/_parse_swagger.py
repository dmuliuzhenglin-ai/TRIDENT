# -*- coding: utf-8 -*-
import ssl, json, urllib.request
ctx = ssl.create_default_context(); ctx.check_hostname = False
ctx.verify_mode = ssl.CERT_NONE
with open(os.environ["OPENGWAS_JWT_PATH"]) as f:
    token = f.read().strip()
url = "https://gwas-api.mrcieu.ac.uk/swagger.json"
req = urllib.request.Request(url, headers={"Authorization": "Bearer " + token,
                                            "User-Agent": "Mozilla/5.0"})
with urllib.request.urlopen(req, context=ctx, timeout=60) as r:
    spec = json.loads(r.read().decode())
with open(r"D:\LDAM_Metabolism\data\reference\opengwas_swagger.json", "w") as f:
    json.dump(spec, f)
print("basePath:", spec.get("basePath"))
for p, methods in spec["paths"].items():
    if any(w in p for w in ("tophits", "association", "ld", "gwasinfo", "user", "variant")):
        for m, info in methods.items():
            params = [(x.get("name"), x.get("in"), x.get("required")) for x in info.get("parameters", [])]
            print(f"\n{m.upper()} {p}")
            for nm, loc, reqd in params:
                print(f"    param {nm} ({loc}) required={reqd}")
