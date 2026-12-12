# -*- coding: utf-8 -*-
"""Command-line interface for DeMoS.

Examples
--------
# cells x genes CSV; raw counts are CP10k+log1p transformed automatically
python -m demos decide --input expr.csv --raw --output decision.csv

# already log-transformed expression
python -m demos decide --input expr_log.csv --output decision.csv

# add the default counterfactual interventions alongside the decision
python -m demos decide --input expr.csv --raw --interventions --output decision.csv
"""
from __future__ import annotations
import argparse
import numpy as np
import pandas as pd

from .signatures import DEFAULT_SIGNATURES, score_signatures, cp10k_log1p
from .model import DeathDecision
from .intervene import DEFAULT_EXECUTION, counterfactual
from .ipfa import structural_sharp_set, minimal_identifying_experiment


def _load_signatures(sig_dir):
    if not sig_dir:
        return DEFAULT_SIGNATURES
    import os
    sig = {}
    for f in os.listdir(sig_dir):
        if f.endswith(".txt"):
            sig[f.replace(".txt", "")] = [x.strip() for x in
                                          open(os.path.join(sig_dir, f)) if x.strip()]
    return sig


def main(argv=None):
    ap = argparse.ArgumentParser(prog="demos", description="Death-Mode decision System")
    sub = ap.add_subparsers(dest="command", required=True)
    d = sub.add_parser("decide", help="fit the death-mode decision model")
    d.add_argument("--input", required=True, help="CSV cells x genes")
    d.add_argument("--output", required=True, help="output decision CSV")
    d.add_argument("--raw", action="store_true", help="input is raw counts")
    d.add_argument("--signatures", default=None, help="directory of *.txt gene sets")
    d.add_argument("--interventions", action="store_true",
                   help="also run default in-silico interventions")
    d.add_argument("--ipfa", action="store_true",
                   help="append IPFA sharp partial-identification intervals")
    d.add_argument("--voi", action="store_true",
                   help="write the M6 value-of-information experiment table")
    d.add_argument("--rho", type=float, default=0.30,
                   help="IPFA structural ambiguity budget (L1 mass)")
    args = ap.parse_args(argv)

    expr = pd.read_csv(args.input, index_col=0)
    if args.raw:
        expr = cp10k_log1p(expr)
    sig = _load_signatures(args.signatures)
    scored = score_signatures(expr, sig).rename(columns=lambda c: c)
    # DeathDecision expects the four canonical score columns
    rename = {"FR_score": "FR_score", "cupro_score": "cuproptosis_score",
              "disulf_score": "disulfidptosis_score"}
    model_input = scored.rename(columns=rename)
    if "LDAM_score" not in model_input:
        model_input["LDAM_score"] = 0.0
    model = DeathDecision()
    result = model.fit(model_input)
    Lbase = model.liabilities()

    if args.ipfa:
        sharp = structural_sharp_set(Lbase, rho=args.rho)
        for c in [c for c in sharp.columns if c.startswith("sharp_")]:
            result[c] = sharp[c].to_numpy()

    result.to_csv(args.output, index=False)
    print(f"saved decision for {len(result)} cells -> {args.output}")

    if args.interventions:
        frames = []
        for name, exec_ in DEFAULT_EXECUTION.items():
            cf = counterfactual(Lbase, exec_)
            cf["intervention"] = name
            frames.append(cf)
        int_out = args.output.replace(".csv", "_interventions.csv")
        pd.concat(frames).to_csv(int_out, index=False)
        print(f"saved in-silico interventions -> {int_out}")

    if args.voi:
        tab, rec = minimal_identifying_experiment(Lbase, rho=args.rho)
        voi_out = args.output.replace(".csv", "_voi.csv")
        tab.to_csv(voi_out, index=False)
        print(f"saved value-of-information table -> {voi_out}")
        print(f"recommended minimal experiment: {rec['intervention']} "
              f"(identified {rec['identified_fraction']:.3f}, "
              f"cost {rec['cost']:.0f})")


if __name__ == "__main__":
    main()
