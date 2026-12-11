# -*- coding: utf-8 -*-
import ssl, os, urllib.request
ctx = ssl._create_unverified_context()
jobs = {
    r"D:\LDAM_Metabolism\data\raw\GSE343704":
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE343nnn/GSE343704/suppl/GSE343704_RNAseq_FPKM_matrix.txt.gz",
}
for d, url in jobs.items():
    os.makedirs(d, exist_ok=True)
    out = os.path.join(d, os.path.basename(url))
    if not os.path.exists(out):
        with urllib.request.urlopen(url, timeout=120, context=ctx) as r, open(out, "wb") as f:
            f.write(r.read())
    print(out, os.path.getsize(out))
