# -*- coding: utf-8 -*-
"""Command-line interface for TRIDENT.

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
    ap = argparse.ArgumentParser(prog="demos", description="TRIple Death-mode Estimation and Testing")
    sub = ap.add_subparsers(dest="command", required=True)
    d = sub.add_parser("decide", help="fit the death-mode decision model")
    d.add_argument("--input", required=True, help="CSV cells x genes")
    d.add_argument("--output", required=True, help="output decision CSV")
    d.add_argument("--raw", action="store_true", help="input is raw counts")
    d.add_argument("--signatures", default=None, help="directory of *.txt gene sets")
    d.add_argument("--interventions", action="store_true",
                   help="also run default in-silico interventions")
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
    result.to_csv(args.output, index=False)
    print(f"saved decision for {len(result)} cells -> {args.output}")

    if args.interventions:
        Lbase = model.liabilities()
        frames = []
        for name, exec_ in DEFAULT_EXECUTION.items():
            cf = counterfactual(Lbase, exec_)
            cf["intervention"] = name
            frames.append(cf)
        int_out = args.output.replace(".csv", "_interventions.csv")
        pd.concat(frames).to_csv(int_out, index=False)
        print(f"saved in-silico interventions -> {int_out}")


if __name__ == "__main__":
    main()
