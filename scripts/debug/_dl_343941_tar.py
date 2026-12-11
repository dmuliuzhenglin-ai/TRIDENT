# -*- coding: utf-8 -*-
import ssl, os, urllib.request
ctx = ssl._create_unverified_context()
url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE343nnn/GSE343941/suppl/GSE343941_RAW.tar"
outdir = r"D:\LDAM_Metabolism\data\raw\GSE343941"
os.makedirs(outdir, exist_ok=True)
out = os.path.join(outdir, "GSE343941_RAW.tar")
req = urllib.request.Request(url)
with urllib.request.urlopen(req, timeout=300, context=ctx) as r, open(out, "wb") as w:
    while True:
        chunk = r.read(1 << 20)
        if not chunk:
            break
        w.write(chunk)
print("done", os.path.getsize(out))
