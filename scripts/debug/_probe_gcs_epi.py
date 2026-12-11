# -*- coding: utf-8 -*-
import ssl, urllib.request, re
ctx = ssl.create_default_context(); ctx.check_hostname = False
ctx.verify_mode = ssl.CERT_NONE
for prefix in ["coding/full/G6_EPI", "coding/full/G6_FOC", "coding/full/G6_GEN"]:
    url = ("https://storage.googleapis.com/finngen-public-data-r10/"
           f"?prefix={urllib.parse.quote(prefix)}&max-keys=40")
    r = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(r, context=ctx, timeout=40) as x:
        body = x.read().decode("utf-8", "replace")
    items = re.findall(r"<Contents>(.*?)</Contents>", body, re.S)
    print(f"\n=== {prefix} ({len(items)}) ===")
    for it in items:
        key = re.search(r"<Key>(.*?)</Key>", it).group(1)
        size = int(re.search(r"<Size>(.*?)</Size>", it).group(1))
        print(f"{size:>12,}  {key}")
