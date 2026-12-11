# -*- coding: utf-8 -*-
"""Probe token-free sources: GWAS Catalog epilepsy studies + FinnGen file sizes."""
import ssl, json, urllib.request
ctx = ssl.create_default_context(); ctx.check_hostname = False
ctx.verify_mode = ssl.CERT_NONE

def req(url, method="GET"):
    r = urllib.request.Request(url, method=method,
                               headers={"User-Agent": "Mozilla/5.0"})
    try:
        with urllib.request.urlopen(r, context=ctx, timeout=40) as x:
            return x.status, x.read(1500).decode("utf-8", "replace"), dict(x.headers)
    except urllib.error.HTTPError as e:
        return e.code, e.read(300).decode("utf-8", "replace"), dict(e.headers)
    except Exception as e:
        return None, repr(e), {}

# 1. GWAS Catalog: epilepsy associations / studies
url = ("https://www.ebi.ac.uk/gwas/rest/api/efoTraits/search/findByEfoUri"
       "?uri=http://www.ebi.ac.uk/efo/EFO_0000474")
st, body, _ = req(url)
print("GWAS Catalog trait lookup:", st)

# 2. GWAS Catalog full summary stats listing (harmonised) via studies search
url2 = ("https://www.ebi.ac.uk/gwas/rest/api/studies/search/findByPublicationId"
        "?publicationId=30082884")
st2, body2, _ = req(url2)
print("ILAE study lookup:", st2, body2[:200].replace("\n", " "))

# 3. FinnGen R10 bucket HEAD (epilepsy G6_EPLEPSY)
candidates = [
 "https://storage.googleapis.com/finngen-public-data-r10/summary_stats/release/finngen_R10_G6_EPLEPSY.gz",
 "https://r10.finngen.fi/",
]
for u in candidates:
    st, body, hdr = req(u, method="HEAD")
    print("\nHEAD", u)
    print("status:", st, "content-length:", hdr.get("Content-Length"),
          "type:", hdr.get("Content-Type"))
