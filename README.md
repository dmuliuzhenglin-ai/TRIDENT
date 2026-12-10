# TRIDENT — TRIple Death-mode Estimation and Testing

TRIDENT is a **fully computational, interpretable** framework that turns single-cell
expression (and, optionally, inferred metabolic fluxes) into a per-cell
**death-mode decision**: the relative susceptibility to **cuproptosis,
disulfidptosis and ferroptosis**, together with counterfactual in-silico
perturbations, observational causal-discovery helpers, distribution-free
uncertainty quantification and two-sample Mendelian randomization. No wet-lab
experiment is required.

The accompanying study applies TRIDENT to lipid-droplet-accumulating microglia
(LDAM) across human and mouse datasets and reports an intracellular association
between ferroptosis defence and cuproptosis susceptibility. Causal direction is
not identifiable from the cross-sectional data and is stated as a testable
prediction; population-genetic Mendelian randomization does not support a causal
effect of circulating iron or copper on epilepsy.

## Repository layout

```
.
├── demos/            Core, importable Python package (the TRIDENT system)
├── scripts/          Numbered pipeline that reproduces the manuscript analyses
│   └── debug/        One-off probes and exploratory scripts (kept for the record)
├── examples/
│   ├── DeMoS_web_demo.html   Zero-backend interactive demo (open in a browser)
│   └── demo_data.json        Small example data for the demo
├── pyproject.toml    Package metadata and build configuration
├── requirements.txt  Pinned numerical dependencies
└── LICENSE           MIT
```

## Installation

The package is pure Python. Install the numerical stack and the package:

```bash
pip install -r requirements.txt
pip install -e .
```

This also exposes a command-line entry point:

```bash
python -m demos decide --input expression.csv --raw --interventions --output decision.csv
```

## Quick start (Python API)

```python
import pandas as pd, demos

expr = pd.read_csv("expression.csv", index_col=0)        # cells x genes, raw counts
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

## Reproducing the manuscript

The numbered scripts in `scripts/` follow the work-package order (WP1–WP13).
They are written against the local project layout in `scripts/config.py`:

1. Download the public datasets listed in the manuscript's Table 1.
2. Adjust the paths in `scripts/config.py` to point at your local copies.
3. Run the scripts in numeric order; `run_all.ps1` chains the pipeline on Windows.
4. Publication vector figures are produced by the `.R` scripts using `ggplot2`.

The `scripts/debug/` files are one-off probes. They are not part of the core
package and are retained only to document how endpoints and data sources were
investigated.

## Credentials and privacy

The authenticated OpenGWAS routes require a personal JSON Web Token. **No token
is stored in this repository.** Scripts read the token from the path given by the
`OPENGWAS_JWT_PATH` environment variable instead of a hard-coded location:

```powershell
$env:OPENGWAS_JWT_PATH = "C:\path\to\your\opengwas_jwt.txt"
```

## Interactive web demo

`examples/DeMoS_web_demo.html` is a static, zero-backend page that runs entirely
in the browser. Open it directly, or host it for free on GitHub Pages. No server
or login is needed.

## Scope and limits

- Bulk tissue and mixed spatial spots reflect cell-type composition; intracellular
  death-mode coupling is established on purified single-cell data.
- Observational causal discovery identifies conditional dependencies; edge
  direction can remain non-identifiable without intervention and is reported as
  undirected.
- The three custom estimators (random-set partial-identification allocation,
  structural trade-off parameter, stoichiometrically-constrained optimal
  transport) are specific to this mechanistic setting; they do not introduce new
  probability theory.
- Null and negative findings are reported rather than tuned away.

## Citation

Citation details for the accompanying manuscript will be added on publication.

## License

Released under the MIT License. See [LICENSE](LICENSE).

<!--
PLACEHOLDERS TO REPLACE BEFORE PUBLIC ARCHIVING:
- add the Zenodo/figshare archive DOI once the repository is snapshotted
- add the manuscript citation above
-->
