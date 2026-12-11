# -*- coding: utf-8 -*-
"""List FinnGen public GCS bucket objects (epilepsy) via XML API."""
import ssl, urllib.request
ctx = ssl.create_default_context(); ctx.check_hostname = False
ctx.verify_mode = ssl.CERT_NONE
for prefix in ["summary_stats/release/finngen_R10_G6", "summary_stats/release/"]:
    url = ("https://storage.googleapis.com/finngen-public-data-r10/"
           f"?prefix={urllib.parse.quote(prefix)}&max-keys=20")
    r = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(r, context=ctx, timeout=40) as x:
        body = x.read().decode("utf-8", "replace")
    import re
    items = re.findall(r"<Contents>(.*?)</Contents>", body, re.S)
    print(f"\n=== prefix {prefix} ({len(items)} shown) ===")
    for it in items[:20]:
        key = re.search(r"<Key>(.*?)</Key>", it).group(1)
        size = int(re.search(r"<Size>(.*?)</Size>", it).group(1))
        print(f"{size:>12,}  {key}")
