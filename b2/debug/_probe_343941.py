# -*- coding: utf-8 -*-
import ssl, urllib.request
ctx = ssl._create_unverified_context()
base = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE343nnn/GSE343941/suppl/"
for f in ["filelist.txt"]:
    d = urllib.request.urlopen(base + f, timeout=30, context=ctx).read().decode()
    print(d)
