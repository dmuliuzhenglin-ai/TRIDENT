# -*- coding: utf-8 -*-
import ssl, json, urllib.request
ctx = ssl.create_default_context(); ctx.check_hostname = False
ctx.verify_mode = ssl.CERT_NONE
with open(os.environ["OPENGWAS_JWT_PATH"]) as f:
    token = f.read().strip()
BASE = "https://gwas-api.mrcieu.ac.uk"

def call(path, method="GET", payload=None):
    url = BASE + path
    data = None
    h = {"Authorization": "Bearer " + token, "Accept": "application/json",
         "User-Agent": "Mozilla/5.0"}
    if payload is not None:
        data = json.dumps(payload).encode()
        h["Content-Type"] = "application/json"
    req = urllib.request.Request(url, data=data, headers=h, method=method)
    try:
        with urllib.request.urlopen(req, context=ctx, timeout=120) as r:
            return r.status, r.read().decode("utf-8", "replace"), dict(r.headers)
    except urllib.error.HTTPError as e:
        return e.code, e.read(800).decode("utf-8", "replace"), {}

# 1. tophits (preclumped) for iron (ieu-a-1049)
st, body, hdr = call("/tophits/ieu-a-1049?clump=1&pval=5e-8")
print("TOPHITS status:", st)
th = json.loads(body)
print("n tophits:", len(th))
print("keys:", list(th[0].keys()))
print("first:", {k: th[0].get(k) for k in
      ("rsid", "beta", "se", "p", "ea", "nea", "eaf", "id", "chr", "position",
       "allele1", "allele2")})
rsids = [r["rsid"] for r in th]
print("rsids:", rsids[:12])

# 2. associations from independent outcome (ieu-b-8) for those rsids
import urllib.parse
path2 = "/associations/" + urllib.parse.quote("ieu-b-8") + "/" + urllib.parse.quote(",".join(rsids))
st2, body2, _ = call(path2)
print("\nASSOCIATIONS status:", st2)
asr = json.loads(body2)
print("n associations:", len(asr))
print("keys:", list(asr[0].keys()))
print("first:", {k: asr[0].get(k) for k in
      ("rsid", "beta", "se", "p", "ea", "nea", "id", "target_a1", "target_a2")})
