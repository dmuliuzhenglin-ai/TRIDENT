import pandas as pd, re, os
BASE = r"C:\Users\19367\Doubao\chats\2026-12-08\new-chat"
p2 = pd.read_csv(os.path.join(BASE, r"a1_data\PXD068312\20240412_EVO_EVO_MVL_FAIMS_2CV_Endurance15_44min_P0705_DDA_TMTPro_Proteins.txt"),
                 sep="\t", low_memory=False)
found = [c for c in p2.columns if c.startswith("Found in Sample")]
print("n Found-in-Sample cols:", len(found))
mapping = {}
for c in found:
    m = re.search(r"\[(S\d+)\]\s+\w+:\s*(\d+)([CN])", c)
    if m:
        mapping[m.group(1)] = m.group(2) + m.group(3)
for k in sorted(mapping, key=lambda x: int(x[1:])):
    print(k, "->", mapping[k])
# abundance ratio columns count
ab = [c for c in p2.columns if c.startswith("Abundance Ratio")]
print("\nn abundance ratios:", len(ab))
# tally C vs N
from collections import Counter
print(Counter(v[-1] for v in mapping.values()))
print("patient numbers:", sorted(set(v[:-1] for v in mapping.values())))
