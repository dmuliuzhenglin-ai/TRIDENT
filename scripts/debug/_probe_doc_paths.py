# -*- coding: utf-8 -*-
import ssl, json, urllib.request
ctx = ssl.create_default_context(); ctx.check_hostname = False
ctx.verify_mode = ssl.CERT_NONE
with open(os.environ["OPENGWAS_JWT_PATH"]) as f:
    token = f.read().strip()
def get(url):
    req = urllib.request.Request(url, headers={"Authorization": "Bearer " + token,
                                               "User-Agent": "Mozilla/5.0"})
    try:
        with urllib.request.urlopen(req, context=ctx, timeout=30) as r:
            return r.status, r.headers.get("Content-Type"), r.read(200)
    except urllib.error.HTTPError as e:
        return e.code, e.headers.get("Content-Type"), b""
    except Exception as e:
        return None, "", repr(e).encode()
paths = ["/docs", "/api/docs", "/apidocs", "/swagger", "/swagger-ui",
         "/apispec_1.json", "/swagger.json", "/api/v1/openapi.json",
         "/api/spec", "/api/swagger.json"]
for base in ["https://gwas-api.mrcieu.ac.uk", "https://api.opengwas.io"]:
    print("\n###", base)
    for p in paths:
        st, ct, _ = get(base + p)
        if st and st != 404:
            print(f"  {st}  {p}  {ct}")
