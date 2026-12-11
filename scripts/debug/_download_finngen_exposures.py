# -*- coding: utf-8 -*-
import ssl, urllib.request, time, os
ctx = ssl.create_default_context(); ctx.check_hostname = False
ctx.verify_mode = ssl.CERT_NONE
dest_dir = r"D:\LDAM_Metabolism\data\raw\finngen"
os.makedirs(dest_dir, exist_ok=True)
base = "https://storage.googleapis.com/finngen-public-data-r10/coding/full/"
exposures = ["D3_ANAEMIA_IRONDEF", "E4_MINERAL_MET", "T2D",
             "NAFLD", "M13_GOUT", "E4_METABOLIA", "FE", "GE"]
for name in exposures:
    fn = name + ".gz"
    dest = os.path.join(dest_dir, fn)
    if os.path.exists(dest) and os.path.getsize(dest) > 0:
        print("exists", fn, os.path.getsize(dest)); continue
    t0 = time.time()
    r = urllib.request.Request(base + fn, headers={"User-Agent": "Mozilla/5.0"})
    try:
        with urllib.request.urlopen(r, context=ctx, timeout=120) as x, open(dest, "wb") as f:
            total = 0
            while True:
                chunk = x.read(1 << 16)
                if not chunk:
                    break
                f.write(chunk); total += len(chunk)
        print(f"got {fn}: {total} in {time.time()-t0:.1f}s")
    except Exception as e:
        print("FAIL", fn, repr(e))
