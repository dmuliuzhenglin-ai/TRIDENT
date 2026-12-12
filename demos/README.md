# DeMoS — Death-Mode decision System

A constraint-based, interpretable, **fully computational** framework that converts
single-cell expression (and, optionally, metabolic fluxes) into a per-cell
**death-mode decision**: the relative probability of **cuproptosis, disulfidptosis
and ferroptosis**, together with **counterfactual in-silico perturbations** and
observational **causal-discovery** helpers. No wet-lab experiment is required.

## Why DeMoS

General single-cell metabolic methods (e.g. MetroSCREEN, SiCNet, MINIE) infer
*metabolic state*; copper–iron "crosstalk" papers are mostly textual review
frameworks. DeMoS addresses the unanswered, computable question:

> **Given a cell's metabolic configuration, which regulated death mode is it
> driven toward — and how does a perturbation re-route that choice?**

It is a quantitative, testable model rather than a narrative framework.

## Method overview

1. **Mechanistic axes.** Death-signature scores use the same CP10k + log1p +
   signature-mean recipe; when metabolic fluxes are available, TCA / lipoylation,
   glutathione and pentose-phosphate axes are added.
2. **Liabilities with necessary-condition gates.** Each death mode has an additive
   liability built from its known biochemical drivers; logistic gates encode
   necessary conditions (e.g. cuproptosis requires active TCA; disulfidptosis
   requires SLC7A11 expression). Standardisation parameters are fixed at baseline.
3. **Decision.** Liabilities give (a) absolute susceptibility `sigmoid(L)` and
   (b) a death-mode choice distribution `softmax(L)` that sums to one.
4. **Counterfactual interventions.** Mechanistic execution coefficients emulate
   FDX1 knock-down, copper chelation, SLC7A11 / GPX4 inhibition and GSH
   supplementation, reporting probability shifts, switching fractions and
   dose-response curves.
5. **Causal discovery.** PC (constraint-based skeleton / v-structures) and
   NOTEARS (continuous acyclic graph) are bundled for observational direction
   analysis.

## Installation

DeMoS is pure Python. The numerical stack is typically already present:

```bash
pip install numpy pandas scipy torch
# then run from the directory containing the `demos/` package (no build step)
```

## Quick start — Python API

```python
import pandas as pd, demos

# cells x genes; raw counts are normalised automatically
expr = pd.read_csv("expression.csv", index_col=0)
expr_log = demos.cp10k_log1p(expr)
scored = demos.score_signatures(expr_log, demos.DEFAULT_SIGNATURES)

model = demos.DeathDecision()
result = model.fit(scored.rename(columns={"cupro_score": "cuproptosis_score",
                                         "disulf_score": "disulfidptosis_score"}))
result[["P_cupro", "P_disulf", "P_ferro", "dominant_death"]].head()

# in-silico copper chelation
cf = demos.counterfactual(model.liabilities(),
                          demos.DEFAULT_EXECUTION["copper_chelation"])
```

## Quick start — CLI

```bash
python -m demos decide --input expression.csv --raw \
    --interventions --output decision.csv
```

## Scope and limits

- **Measurement hierarchy matters.** Bulk tissue and mixed spatial spots reflect
  cell composition (e.g. neuron loss in sclerotic hippocampus); intracellular
  death-mode coupling is established on **purified single-cell data**.
- Observational causal discovery identifies robust conditional dependencies;
  edge *direction* can remain non-identifiable without intervention. Such edges
  are reported as undirected and treated as testable predictions.
- Two-sample Mendelian randomisation / colocalisation requires external GWAS
  and eQTL resources not bundled here; it is documented as a future extension.

## Citation

Please cite the accompanying manuscript (citation to be added on publication).
