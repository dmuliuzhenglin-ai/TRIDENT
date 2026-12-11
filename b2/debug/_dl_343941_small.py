# -*- coding: utf-8 -*-
import ssl, os, urllib.request
ctx = ssl._create_unverified_context()
base = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE343nnn/GSE343941/suppl/"
outdir = r"D:\LDAM_Metabolism\data\raw\GSE343941"
os.makedirs(outdir, exist_ok=True)
files = ["GSM9965253_pers_barcodes.tsv.gz", "GSM9965253_pers_features.tsv.gz",
         "GSM9965254_pers_dsf_barcodes.tsv.gz",
         "GSM9965254_pers_dsf_features.tsv.gz",
         "GSM9965255_pers_elesc_barcodes.tsv.gz",
         "GSM9965255_pers_elesc_features.tsv.gz"]
for f in files:
    out = os.path.join(outdir, f)
    if not os.path.exists(out):
        with urllib.request.urlopen(base + f, timeout=60, context=ctx) as r, open(out, "wb") as w:
            w.write(r.read())
    print(f, os.path.getsize(out))
