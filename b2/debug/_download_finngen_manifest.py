# -*- coding: utf-8 -*-
import ssl, urllib.request, time, os
ctx = ssl.create_default_context(); ctx.check_hostname = False
ctx.verify_mode = ssl.CERT_NONE
dest = r"D:\LDAM_Metabolism\data\raw\finngen\R10_manifest.tsv"
os.makedirs(os.path.dirname(dest), exist_ok=True)
url = "https://storage.googleapis.com/finngen-public-data-r10/summary_stats/R10_manifest.tsv"
t0 = time.time()
r = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
with urllib.request.urlopen(r, context=ctx, timeout=60) as x, open(dest, "wb") as f:
    f.write(x.read())
print("manifest bytes:", os.path.getsize(dest), "in", round(time.time()-t0,1), "s")
