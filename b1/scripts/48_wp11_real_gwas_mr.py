# -*- coding: utf-8 -*-
"""
WP11: real-GWAS two-sample MR using FinnGen R10 coding-variant summary files.
==============================================================================
Exposure and outcome files share the SAME fixed universe of coding-region
variants (GRCh38, forward strand, effect on the ALT allele), so instruments
selected from an exposure file are guaranteed present in the outcome file and
alleles are unambiguous (no rsid/liftover needed).

Honest scope:
  * exposure and outcome come from the SAME FinnGen cohort -> participant
    overlap (not an independent two-sample design); estimates can be biased
    toward the observational association.
  * independent loci are approximated by distance pruning (1 Mb, keep lowest
    p) because no LD reference / clumping service is available offline.
  * only coding-region variants are available (the full ~750 MB files are not
    downloaded), so this is a coding-variant MR.
No beta/SE is fabricated: every number is read from the FinnGen files.
"""
import os, gzip, sys
import numpy as np
import pandas as pd

# Portable repo root (this script lives in <ROOT>/scripts); add it so the
# in-repo demos package can be imported.
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
FG = os.path.join(ROOT, "data", "raw", "finngen")
RES = os.path.join(ROOT, "results")
os.makedirs(RES, exist_ok=True)

EXPOSURES = {
    "D3_ANAEMIA_IRONDEF": "Iron deficiency anaemia",
    "E4_MINERAL_MET": "Disorders of mineral metabolism",
    "T2D": "Type 2 diabetes",
    "NAFLD": "Nonalcoholic fatty liver disease",
    "M13_GOUT": "Gout",
    "E4_METABOLIA": "Metabolic disorders",
}
OUTCOMES = {
    "G6_EPLEPSY": "Epilepsy",
    "G6_STATUSEPI": "Status epilepticus",
    "FE": "Focal epilepsy",
    "GE": "Generalized epilepsy",
}
P_THRESH = 5e-8
WINDOW = 1_000_000  # bp distance-pruning window


def load_coding(code):
    """Read a FinnGen coding/full file into numeric association rows."""
    path = os.path.join(FG, code + ".gz")
    if not os.path.exists(path):
        raise FileNotFoundError(path)
    df = pd.read_csv(path, sep="\t", dtype={"#chrom": str}, low_memory=False)
    df = df.rename(columns={"#chrom": "chrom"})
    for c in ("beta_add", "sebeta_add", "pval_add", "af_alt_add"):
        df[c] = pd.to_numeric(df[c], errors="coerce")
    df = df.dropna(subset=["beta_add", "sebeta_add", "pval_add"])
    df["pos"] = pd.to_numeric(df["pos"], errors="coerce").astype("Int64")
    df = df.dropna(subset=["pos"])
    df["key"] = list(zip(df["chrom"], df["pos"].astype(int),
                         df["ref"], df["alt"]))
    keep = ["chrom", "pos", "ref", "alt", "beta_add", "sebeta_add",
            "pval_add", "af_alt_add", "key"]
    return df[keep].reset_index(drop=True)


def distance_prune(sig, window=WINDOW):
    """Greedy distance-based independent-locus approximation (same chrom)."""
    s = sig.sort_values("pval_add").reset_index(drop=True)
    kept = []
    for _, r in s.iterrows():
        clash = any(k["chrom"] == r["chrom"] and
                    abs(int(k["pos"]) - int(r["pos"])) <= window for k in kept)
        if not clash:
            kept.append(r)
    return pd.DataFrame(kept).reset_index(drop=True)


def build_harmonized(instr, out_df):
    """Join instruments to outcome and build the engine's harmonized table."""
    # plain dict keyed by the tuple -> avoids pandas tuple/.loc ambiguity
    omap = {k: rec for k, rec in
            zip(out_df["key"], out_df.to_dict("records"))}
    rows = []
    for _, r in instr.iterrows():
        if r["key"] not in omap:
            continue
        o = omap[r["key"]]
        rows.append({
            "snp": "{chrom}:{pos}:{ref}:{alt}".format(**r),
            "beta.exposure": r["beta_add"], "se.exposure": r["sebeta_add"],
            "beta.outcome": o["beta_add"], "se.outcome": o["sebeta_add"],
            "ea.exposure": r["alt"], "oa.exposure": r["ref"],
            "ea.outcome": o["alt"], "oa.outcome": o["ref"],
            "p.exposure": r["pval_add"], "p.outcome": o["pval_add"],
            "eaf.exposure": r["af_alt_add"],
        })
    dat = pd.DataFrame(rows)
    # identical GRCh38 forward strand -> palindromic alignment is unambiguous
    from demos.mendelian import harmonize
    return harmonize(dat, drop_palindromic=False)


def main():
    est_rows, q_rows, coloc_rows, loo_rows, diag_rows, inst_rows = [], [], [], [], [], []
    loaded = {}
    for code in list(EXPOSURES) + list(OUTCOMES):
        try:
            loaded[code] = load_coding(code)
        except Exception as e:
            print("missing/unreadable:", code, repr(e))

    for exp, exp_name in EXPOSURES.items():
        if exp not in loaded:
            continue
        exdf = loaded[exp]
        sig = exdf[exdf["pval_add"] < P_THRESH]
        instr = distance_prune(sig) if len(sig) else sig
        n_sig, n_instr = len(sig), len(instr)
        for out, out_name in OUTCOMES.items():
            if out not in loaded:
                continue
            try:
                h = build_harmonized(instr, loaded[out])
            except Exception as e:
                print("harmonize fail", exp, out, repr(e)); continue
            n = len(h)
            z2 = ((h["beta.exposure"] / h["se.exposure"]) ** 2
                  ).mean() if n else np.nan
            diag_rows.append({"exposure": exp, "outcome": out,
                              "n_gws_coding": n_sig, "n_instruments": n_instr,
                              "n_harmonized": n, "mean_z2_proxy": z2})
            if n == 0:
                print(f"{exp} -> {out}: no usable instruments")
                continue
            import warnings
            from demos.mendelian import mr_summary, coloc_abf, leave_one_out
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                summ = mr_summary(h)
            q, qdf, qp = summ.attrs["Q"]
            # with <3 instruments Egger/weighted-median are degenerate;
            # report only the IVW (single-SNP Wald ratio when n == 1)
            allowed = ["IVW"] if n < 3 else list(summ["method"])
            for _, r in summ[summ["method"].isin(allowed)].iterrows():
                est_rows.append({"exposure": exp, "exposure_name": exp_name,
                                 "outcome": out, "outcome_name": out_name,
                                 "n_snps": n, "method": r["method"],
                                 "beta": r["beta"], "se": r["se"], "p": r["p"]})
            if n >= 2:  # df = n-1; df 0 for a single SNP is not meaningful
                q_rows.append({"exposure": exp, "outcome": out, "n_snps": n,
                               "Q": q, "df": qdf, "p_heterogeneity": qp})
            hh = h.copy()
            hh["exposure"], hh["outcome"] = exp, out
            inst_rows.append(hh)
            try:
                coloc = coloc_abf(h["beta.exposure"], h["se.exposure"],
                                  h["beta.outcome"], h["se.outcome"])
                d = coloc.iloc[0].to_dict()
                d.update({"exposure": exp, "outcome": out})
                coloc_rows.append(d)
            except Exception as e:
                print("coloc fail", exp, out, repr(e))
            if n >= 3:
                loo = leave_one_out(h["beta.exposure"], h["beta.outcome"],
                                    h["se.outcome"])
                loo["exposure"], loo["outcome"] = exp, out
                loo_rows.append(loo)
            print(f"{exp} -> {out}: n={n} IVW done")

    pd.DataFrame(est_rows).to_csv(
        os.path.join(RES, "wp11_mr_real_estimates.csv"), index=False)
    pd.DataFrame(q_rows).to_csv(
        os.path.join(RES, "wp11_mr_real_heterogeneity.csv"), index=False)
    pd.DataFrame(coloc_rows).to_csv(
        os.path.join(RES, "wp11_mr_real_coloc.csv"), index=False)
    if loo_rows:
        pd.concat(loo_rows, ignore_index=True).to_csv(
            os.path.join(RES, "wp11_mr_real_leave_one_out.csv"), index=False)
    pd.DataFrame(diag_rows).to_csv(
        os.path.join(RES, "wp11_mr_real_diagnostics.csv"), index=False)
    if inst_rows:
        pd.concat(inst_rows, ignore_index=True).to_csv(
            os.path.join(RES, "wp11_mr_real_instruments.csv"), index=False)
    print("\nSaved WP11 real-GWAS MR tables to", RES)


if __name__ == "__main__":
    main()
