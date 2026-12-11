# -*- coding: utf-8 -*-
import ssl, json, urllib.request
ctx = ssl.create_default_context(); ctx.check_hostname = False
ctx.verify_mode = ssl.CERT_NONE
with open(os.environ["OPENGWAS_JWT_PATH"]) as f:
    token = f.read().strip()

def get(url):
    req = urllib.request.Request(url, headers={"Authorization": "Bearer " + token,
                                               "Accept": "application/json",
                                               "User-Agent": "Mozilla/5.0"})
    try:
        with urllib.request.urlopen(req, context=ctx, timeout=60) as r:
            return r.status, r.read().decode("utf-8", "replace")
    except urllib.error.HTTPError as e:
        return e.code, e.read(200).decode("utf-8", "replace")
    except Exception as e:
        return None, repr(e)

specs = ["https://gwas-api.mrcieu.ac.uk/openapi.json",
         "https://api.opengwas.io/openapi.json",
         "https://api.opengwas.io/api/openapi.json"]
for s in specs:
    st, body = get(s)
    print("\n", s, "->", st, "bytes", len(body) if st==200 else body)
    if st == 200:
        spec = json.loads(body)
        for p, methods in spec["paths"].items():
            if any(w in p for w in ("tophits", "association", "gwasinfo", "ld", "user")):
                print("  ", ",".join(m.upper() for m in methods), p)
        break
