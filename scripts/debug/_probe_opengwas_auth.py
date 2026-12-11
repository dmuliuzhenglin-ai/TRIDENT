# -*- coding: utf-8 -*-
"""Probe OpenGWAS auth state and token-free reachability."""
import ssl, json, urllib.request
ctx = ssl.create_default_context()
ctx.check_hostname = False
ctx.verify_mode = ssl.CERT_NONE

def get(url, headers=None):
    req = urllib.request.Request(url, headers=headers or {})
    try:
        with urllib.request.urlopen(req, context=ctx, timeout=30) as r:
            body = r.read(600).decode("utf-8", "replace")
            return r.status, dict(r.headers), body
    except urllib.error.HTTPError as e:
        return e.code, dict(e.headers), e.read(600).decode("utf-8", "replace")
    except Exception as e:
        return None, {}, repr(e)

for url in ["https://gwas-api.mrcieu.ac.uk/",
            "https://gwas-api.mrcieu.ac.uk/gwasinfo",
            "https://gwas-api.mrcieu.ac.uk/api/v1/gwasinfo"]:
    st, hdr, body = get(url)
    print("\nURL:", url)
    print("status:", st)
    print("www-authenticate:", hdr.get("WWW-Authenticate"))
    print("body:", body[:300])
