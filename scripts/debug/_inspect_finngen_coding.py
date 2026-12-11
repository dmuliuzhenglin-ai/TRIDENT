# -*- coding: utf-8 -*-
import gzip, csv, os
p = r"D:\LDAM_Metabolism\data\raw\finngen\G6_EPLEPSY.gz"
with gzip.open(p, "rt", encoding="utf-8", newline="") as f:
    rdr = csv.reader(f, delimiter="\t")
    header = next(rdr)
    print("COLUMNS (%d):" % len(header))
    for i, c in enumerate(header):
        print(" ", i, c)
    rows = []
    for i, row in enumerate(rdr):
        rows.append(row)
        if i < 3:
            print("\nSAMPLE ROW:", row)
print("\nN rows:", len(rows))

# find gene column
gcol = None
for cand in ("gene", "Gene", "SYMBOL", "gene_symbol", "most_severe_gene"):
    if cand in header:
        gcol = header.index(cand); break
print("gene col:", header[gcol] if gcol is not None else None)
anchors = {"FDX1", "NFE2L2", "GPX4", "SLC7A11", "DLAT", "DLST", "LIAS", "SLC3A2", "NLRP3"}
if gcol is not None:
    hits = [r for r in rows if r[gcol] in anchors]
    print("\nanchor-gene coding variants:", len(hits))
    for r in hits[:15]:
        print(dict(zip(header, r)))
