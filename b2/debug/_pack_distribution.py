# -*- coding: utf-8 -*-
"""Assemble a clean, distributable TRIDENT bundle (sources + wheel/sdist + web demo)."""
import os, zipfile

ROOT = "D:/LDAM_Metabolism"
files = [
    "release/pyproject.toml", "release/LICENSE", "release/README.md",
    "release/PUBLISH_GUIDE.md", "release/demo_data.json",
]
files += [f"release/demos/{f}" for f in os.listdir(f"{ROOT}/release/demos") if f.endswith(".py")]
files += [f"release/dist/{f}" for f in os.listdir(f"{ROOT}/release/dist")]
files.append("web_demo/TRIDENT_web_demo.html")

out = f"{ROOT}/TRIDENT_full_distribution.zip"
if os.path.exists(out):
    os.remove(out)
with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as z:
    for f in files:
        z.write(f"{ROOT}/{f}", f"TRIDENT/{f}")

with zipfile.ZipFile(out) as z:
    for n in z.namelist():
        print(n)
print("bundle size:", os.path.getsize(out))
