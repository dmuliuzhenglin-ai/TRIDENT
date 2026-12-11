# -*- coding: utf-8 -*-
import ssl, json, urllib.request
ctx = ssl.create_default_context(); ctx.check_hostname = False
ctx.verify_mode = ssl.CERT_NONE
def get(url):
    r = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0",
                                             "Accept": "application/json"})
    try:
        with urllib.request.urlopen(r, context=ctx, timeout=60) as x:
            return x.status, x.read(4000).decode("utf-8", "replace")
    except urllib.error.HTTPError as e:
        return e.code, e.read(800).decode("utf-8", "replace")
    except Exception as e:
        return None, repr(e)

# 1. gene reference lookup by symbol
st, body = get("https://gtexportal.org/api/v2/reference/gene?geneId=FDX1&datasetId=gtex_v8")
print("GENE lookup:", st); print(body[:600])

# 2. eQTL for FDX1 in Brain_Cortex (need gencode id; try symbol first)
st2, body2 = get("https://gtexportal.org/api/v2/association/eqtl?geneId=FDX1"
                  "&tissueSiteDetailId=Brain_Cortex&datasetId=gtex_v8")
print("\nEQTL lookup:", st2); print(body2[:1200])
