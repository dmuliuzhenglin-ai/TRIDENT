# -*- coding: utf-8 -*-
"""WP7 driver: DGIdb drug-target repositioning against the core death genes."""
import os, sys, pandas as pd
import config as C
from demos.drugreposition import (drug_reposition_table, actionable_drugs,
                                  named_mechanism_drugs, approved_priority,
                                  coverage_summary)

GSET = os.path.join(C.DATA, "reference", "genesets")

def load_genes(fn):
    with open(os.path.join(GSET, fn), encoding="utf-8") as f:
        return [x.strip() for x in f if x.strip()]

cupro = load_genes("cuproptosis_geneset.txt")
fr = load_genes("ferroptosis_resistance_geneset.txt")
disulf = load_genes("disulfidptosis_geneset.txt")

gene_role = {}
for g in cupro:
    gene_role[g] = "cuproptosis"
for g in fr:
    gene_role[g] = "ferroptosis_resistance"
for g in disulf:
    gene_role[g] = "disulfidptosis"

table = drug_reposition_table(gene_role)
table.to_csv(os.path.join(C.RESULTS, "wp7_dgidb_all_interactions.csv"),
             index=False)
named = named_mechanism_drugs(table)
named.to_csv(os.path.join(C.RESULTS, "wp7_dgidb_named_mechanism.csv"),
             index=False)
key_genes = ["GPX4", "SLC7A11", "NFE2L2", "GLS", "NLRP3", "G6PD", "RAC1",
             "ATP7B", "GCLC", "GSS", "SLC40A1", "CDKN2A"]
priority = approved_priority(table, key_genes)
priority.to_csv(os.path.join(C.RESULTS, "wp7_dgidb_approved_priority.csv"),
                index=False)
action = actionable_drugs(table)
action.to_csv(os.path.join(C.RESULTS, "wp7_dgidb_actionable.csv"), index=False)
cov = coverage_summary(table, list(gene_role))
cov.to_csv(os.path.join(C.RESULTS, "wp7_dgidb_coverage.csv"), index=False)

print("unique genes queried:", len(gene_role))
print("total interactions:", len(table))
print("named-mechanism entries:", len(named))
print("approved priority entries:", len(priority))
print("\n=== Named-mechanism candidates (interpretable) ===")
print(named[["gene","drug","approved","interaction_types","sources",
             "evidence_score"]].to_string(index=False))
print("\n=== Approved drugs on key genes (repurposing) ===")
print(priority[["gene","pathway_role","drug","sources",
                "evidence_score"]].head(30).to_string(index=False))
print("\nuncovered genes:", cov.loc[~cov["in_dgidb"], "gene"].tolist())
