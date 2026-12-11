# -*- coding: utf-8 -*-
import ssl, urllib.request
ctx = ssl.create_default_context(); ctx.check_hostname = False
ctx.verify_mode = ssl.CERT_NONE
url = "https://storage.googleapis.com/finngen-public-data-r10/?max-keys=10"
r = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
try:
    with urllib.request.urlopen(r, context=ctx, timeout=40) as x:
        print(x.status); print(x.read(2000).decode("utf-8", "replace"))
except urllib.error.HTTPError as e:
    print(e.code, e.read(1000).decode("utf-8", "replace"))
