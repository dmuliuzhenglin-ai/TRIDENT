# -*- coding: utf-8 -*-
import ssl, json, urllib.request, urllib.parse
ctx = ssl.create_default_context(); ctx.check_hostname = False
ctx.verify_mode = ssl.CERT_NONE
token = open(os.environ["OPENGWAS_JWT_PATH"]).read().strip()

class NoRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, *a, **k):
        return None
opener = urllib.request.build_opener(NoRedirect, urllib.request.HTTPSHandler(context=ctx))

for base in ["https://gwas-api.mrcieu.ac.uk/api", "https://api.opengwas.io/api"]:
    qs = "?" + urllib.parse.urlencode([("id", "ieu-a-1049"), ("pval", 5e-8),
                                       ("clump", 1), ("preclumped", 0)])
    url = base + "/tophits" + qs
    req = urllib.request.Request(url, data=b"", method="POST",
        headers={"Authorization": "Bearer " + token, "Content-Type": "application/json",
                 "User-Agent": "Mozilla/5.0"})
    try:
        r = opener.open(req, timeout=60)
        print(base, "->", r.status, "no redirect")
    except urllib.error.HTTPError as e:
        print(base, "->", e.code, "Location:", e.headers.get("Location"))
