# -*- coding: utf-8 -*-
import pandas as pd
p = r"D:\LDAM_Metabolism\data\raw\finngen\R10_manifest.tsv"
df = pd.read_csv(p, sep="\t")
targets = ["iron", "mineral", "type 2 diabetes", "fatty liver", "gout",
           "sphingolipid", "metabolic disorder", "epilepsy", "status epilepticus",
           "focal epilepsy", "generalized epilepsy", "lipid storage"]
low = df["phenotype"].str.lower()
for t in targets:
    sub = df[low.str.contains(t, na=False)]
    print(f"\n### {t}")
    for _, r in sub.iterrows():
        print(f"{r['phenocode']:<22} cases={r['num_cases']:<8} {r['phenotype'][:60]}")
