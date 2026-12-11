# -*- coding: utf-8 -*-
"""Verify human->mouse symbol mapping coverage against the GSE162610 universe."""
import os
import pandas as pd
import config as C

BASE = r"C:/Users/19367/Doubao/chats/2026-12-08/new-chat/a2_data/GSE162610"
EX = os.path.join(BASE, "extracted")

# mouse gene universe across the 10 matrices (read first field of each line)
import gzip
universe = set()
for f in os.listdir(EX):
    with gzip.open(os.path.join(EX, f), "rt") as fh:
        fh.readline()  # header
        for line in fh:
            gene = line.split("\t", 1)[0].strip().strip('"')
            if gene:
                universe.add(gene)
print("mouse universe size:", len(universe))

# Known human->mouse symbol exceptions that the simple capitalise rule gets wrong.
EXCEPTIONS = {
    # human UPPER : mouse symbol
    "NFE2L2": "Nfe2l2",   # capitalise rule already gives this
    "CDKN2A": "Cdkn2a",
    "NLRP3": "Nlrp3",
    "G6PD": "G6pd",
    "ACTB": "Actb",
    "RAC1": "Rac1",
    "RAC2": "Rac2",
}


def h2m(g: str) -> str:
    g = g.strip().upper()
    if g in EXCEPTIONS:
        return EXCEPTIONS[g]
    if len(g) <= 1:
        return g
    return g[0].upper() + g[1:].lower()


GENESETS = {
    "cuproptosis": os.path.join(C.DATA_REF, "genesets", "cuproptosis_geneset.txt"),
    "disulfidptosis": os.path.join(C.DATA_REF, "genesets", "disulfidptosis_geneset.txt"),
    "FR": os.path.join(C.DATA_REF, "genesets", "ferroptosis_resistance_geneset.txt"),
    "LDAM": C.LDAM_GENESET,
}

for name, path in GENESETS.items():
    genes = [x.strip().upper() for x in open(path) if x.strip()]
    genes = list(dict.fromkeys(genes))
    mapped = [(h, h2m(h)) for h in genes]
    found = {h: m for h, m in mapped if m in universe}
    missing = [(h, m) for h, m in mapped if m not in universe]
    print(f"\n=== {name}: {len(found)}/{len(genes)} mapped ===")
    if missing:
        print("  MISSING (human -> guessed mouse):", missing)
    else:
        print("  all genes mapped successfully")
