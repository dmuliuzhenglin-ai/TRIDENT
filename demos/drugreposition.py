# -*- coding: utf-8 -*-
"""
Drug-target repositioning for TRIDENT via the DGIdb GraphQL API (WP7).
====================================================================
Maps the FR / cuproptosis / disulfidptosis core genes to known drug
interactions and ranks repurposing candidates. DGIdb aggregates curated and
high-throughput sources (Drug Repurposing Hub, GuideToPharmacology, DTC,
PRISM, ...); untyped high-throughput links are weaker than named inhibitor
claims, so the interaction type and source are retained rather than hidden.
"""
from __future__ import annotations
import json
import urllib.request
import pandas as pd

ENDPOINT = "https://dgidb.org/api/graphql"

_QUERY = """
query($names: [String!]!) {
  genes(names: $names) {
    nodes {
      name
      interactions {
        interactionTypes { type }
        interactionScore evidenceScore
        drug { name conceptId approved }
        sources { sourceDbName }
      }
    }
  }
}
"""


def query_dgidb(genes, endpoint=ENDPOINT, timeout=40):
    """Return the raw gene nodes for a list of gene symbols."""
    body = json.dumps({"query": _QUERY,
                       "variables": {"names": list(genes)}}).encode()
    req = urllib.request.Request(
        endpoint, data=body, headers={"Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        payload = json.load(r)
    if "errors" in payload:
        raise RuntimeError(payload["errors"])
    return payload["data"]["genes"]["nodes"]


def drug_reposition_table(gene_role: dict, endpoint=ENDPOINT) -> pd.DataFrame:
    """Flatten DGIdb interactions into one row per gene-drug interaction."""
    nodes = query_dgidb(list(gene_role), endpoint=endpoint)
    rows = []
    for node in nodes:
        gene = node["name"]
        for it in node["interactions"]:
            rows.append({
                "gene": gene, "pathway_role": gene_role.get(gene, ""),
                "drug": it["drug"]["name"],
                "drug_concept_id": it["drug"]["conceptId"],
                "approved": bool(it["drug"]["approved"]),
                "interaction_types": ";".join(
                    sorted({t["type"] for t in it["interactionTypes"]})),
                "sources": ";".join(
                    sorted({s["sourceDbName"] for s in it["sources"]})),
                "interaction_score": it["interactionScore"],
                "evidence_score": it["evidenceScore"],
            })
    df = pd.DataFrame(rows)
    if len(df):
        df = df.sort_values(
            ["approved", "evidence_score", "interaction_score"],
            ascending=False).reset_index(drop=True)
    return df


def named_mechanism_drugs(df: pd.DataFrame) -> pd.DataFrame:
    """Interactions carrying an explicit mechanism (inhibitor/activator/...)."""
    if not len(df):
        return df
    typed = df["interaction_types"].fillna("").str.len() > 0
    return df[typed].reset_index(drop=True)


def approved_priority(df: pd.DataFrame, key_genes) -> pd.DataFrame:
    """Approved drugs acting on the high-priority genes, deduplicated."""
    if not len(df):
        return df
    sub = df[df["approved"] & df["gene"].isin(key_genes)].copy()
    return sub.drop_duplicates(subset=["gene", "drug"]).reset_index(drop=True)


def actionable_drugs(df: pd.DataFrame) -> pd.DataFrame:
    """Interpretable/repurposable set: approved OR carrying a named mechanism."""
    if not len(df):
        return df
    typed = df["interaction_types"].fillna("").str.len() > 0
    return df[df["approved"] | typed].reset_index(drop=True)


def coverage_summary(df: pd.DataFrame, all_genes) -> pd.DataFrame:
    """Per-gene DGIdb coverage so uncovered targets are explicit."""
    covered = set(df["gene"]) if len(df) else set()
    return pd.DataFrame({
        "gene": list(all_genes),
        "n_interactions": [int((df["gene"] == g).sum()) if len(df) else 0
                           for g in all_genes],
        "in_dgidb": [g in covered for g in all_genes],
    })
