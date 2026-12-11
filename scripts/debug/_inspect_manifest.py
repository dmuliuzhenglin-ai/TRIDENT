# -*- coding: utf-8 -*-
import pandas as pd
p = r"D:\LDAM_Metabolism\data\raw\finngen\R10_manifest.tsv"
df = pd.read_csv(p, sep="\t")
print("columns:", list(df.columns))
print("total phenotypes:", len(df))
namecol = "phenotype" if "phenotype" in df.columns else df.columns[0]
def col(c):
    return c if c in df.columns else None
kw = ["IRON", "ANEMIA", "FERRI", "DIABET", "LIPID", "CHOLEST", "METAB",
      "GOUT", "COPPER", "LIVER", "GLUTATH", "OBES", "HOMOCYST", "THYROID",
      "EPI", "SEIZ", "STATUS", "INFLAMM", "OXID"]
text = df.astype(str).apply(lambda r: " ".join(r).upper(), axis=1)
seen = set()
for k in kw:
    sub = df[text.str.contains(k)]
    for _, r in sub.iterrows():
        phen = r[namecol]
        if phen in seen:
            continue
        seen.add(phen)
        defn = r.get("longname") or r.get("phenotype_longname") or ""
        print(f"{phen:<28} {str(defn)[:70]}")
