# -*- coding: utf-8 -*-
import ssl, json, urllib.request, time, os
ctx = ssl.create_default_context(); ctx.check_hostname = False
ctx.verify_mode = ssl.CERT_NONE
def get(url, tries=4):
    last = None
    for k in range(tries):
        try:
            r = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0",
                                                     "Accept": "application/json"})
            with urllib.request.urlopen(r, context=ctx, timeout=120) as x:
                return x.status, x.read()
        except Exception as e:
            last = e; time.sleep(2 + 2 * k)
    return None, repr(last).encode()

url = ("https://gtexportal.org/api/v2/association/eqtl?geneId=ENSG00000137714.2"
       "&tissueSiteDetailId=Brain_Cortex&datasetId=gtex_v8")
st, raw = get(url)
print("status:", st, "bytes:", len(raw) if isinstance(raw, bytes) else raw)
if st == 200:
    j = json.loads(raw.decode("utf-8"))
    eq = j.get("data", [])
    print("eQTL records:", len(eq))
    if eq:
        print("keys:", list(eq[0].keys()))
        sig = [e for e in eq if e.get("pValue", 1) < 5e-8]
        print("genome-wide significant (p<5e-8):", len(sig))
        for e in sorted(eq, key=lambda z: z.get("pValue", 1))[:5]:
            print({k: e.get(k) for k in ("variantId", "snpId", "nes", "pValue",
                                         "errorMessage", "tissueSiteDetailId")})
