# -*- coding: utf-8 -*-
import ssl, urllib.request, re
ctx = ssl.create_default_context(); ctx.check_hostname = False
ctx.verify_mode = ssl.CERT_NONE
out = []
marker = ""
while True:
    url = ("https://storage.googleapis.com/finngen-public-data-r10/"
           "?prefix=coding/full/G6_&max-keys=100" +
           ("&marker=" + urllib.parse.quote(marker) if marker else ""))
    r = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(r, context=ctx, timeout=40) as x:
        body = x.read().decode("utf-8", "replace")
    for it in re.findall(r"<Contents>(.*?)</Contents>", body, re.S):
        key = re.search(r"<Key>(.*?)</Key>", it).group(1)
        size = int(re.search(r"<Size>(.*?)</Size>", it).group(1))
        out.append((key, size))
    if "<IsTruncated>true</IsTruncated>" in body:
        marker = re.search(r"<NextMarker>(.*?)</NextMarker>", body).group(1)
    else:
        break
for key, size in out:
    if any(t in key for t in ("EPL", "EPI", "SEIZ", "CONV", "FOC", "GEN")):
        print(f"{size:>12,}  {key}")
print("\ntotal G6 coding files:", len(out))
