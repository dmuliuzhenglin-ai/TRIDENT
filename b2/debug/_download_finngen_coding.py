# -*- coding: utf-8 -*-
import ssl, urllib.request, time, os
ctx = ssl.create_default_context(); ctx.check_hostname = False
ctx.verify_mode = ssl.CERT_NONE
dest_dir = r"D:\LDAM_Metabolism\data\raw\finngen"
os.makedirs(dest_dir, exist_ok=True)
base = "https://storage.googleapis.com/finngen-public-data-r10/coding/full/"
for name in ["G6_EPLEPSY.gz", "G6_STATUSEPI.gz"]:
    dest = os.path.join(dest_dir, name)
    if os.path.exists(dest):
        print("exists", name, os.path.getsize(dest)); continue
    t0 = time.time()
    r = urllib.request.Request(base + name, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(r, context=ctx, timeout=120) as x, open(dest, "wb") as f:
        total = 0
        while True:
            chunk = x.read(1 << 16)
            if not chunk:
                break
            f.write(chunk); total += len(chunk)
    dt = time.time() - t0
    print(f"downloaded {name}: {total} bytes in {dt:.1f}s ({total/1024/1024/dt:.2f} MB/s)")
