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
│   ├── config.py     Single source of all paths (env-var / location inferred)
│   ├── run_all.ps1   End-to-end Windows driver
│   └── debug/        One-off probes and exploratory scripts (kept for the record)
├── data/reference/genesets/  Curated signature gene lists (small text files)
├── docs/             Documentation page
├── examples/
│   ├── TRIDENT_web_demo.html  Zero-backend interactive demo (open in a browser)
│   └── demo_data.json        Small example data for the demo
├── pyproject.toml          Package metadata and build configuration
├── requirements.txt        Minimal dependencies for the core package
├── requirements-repro.txt  Full dependencies for the scripts/ pipeline
└── LICENSE           MIT
```

## Installation

The package is pure Python. For the core `demos` package and its command-line
entry point, install the minimal numerical stack:

```bash
pip install -r requirements.txt
pip install -e .
```

To run the **full manuscript pipeline** under `scripts/` (single-cell analysis,
gradient boosting, SHAP and figure generation), install the extended set
instead:

```bash
pip install -r requirements-repro.txt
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

The numbered scripts in `scripts/` follow the work-package order (WP1–WP13) and
resolve every path through `scripts/config.py`. The repository root is **not**
hard-coded: it is taken from the `LDAM_ROOT` environment variable if set, and
otherwise inferred from the location of `config.py`. No script needs editing.

1. Install the full dependencies with `pip install -r requirements-repro.txt`
   and the package with `pip install -e .` (the R figures additionally need a
   working R with `ggplot2`).
2. Acquire the public datasets below and place them in the standard
   `data/raw/<accession>` folders (or set `LDAM_ROOT` to your checkout).
3. Run the scripts in numeric order; `run_all.ps1` chains the whole pipeline on
   Windows and exports `LDAM_ROOT` automatically.
4. Publication vector figures are produced by the `.R` scripts using `ggplot2`.

If a required dataset is absent, a script prints an explicit `[skip]` message
with the expected path and exits cleanly instead of crashing, so the end-to-end
driver can continue with the steps that do not need that dataset.

The `scripts/debug/` files are one-off probes. They are not part of the core
package and are retained only to document how endpoints and data sources were
investigated.

## Data acquisition

Large third-party matrices are not stored in version control. Download each from
its public source and place it under the target path relative to the repository
root. The small, curated signature gene lists under `data/reference/genesets/`
are included in the repository.

| Dataset | Target folder | Source |
| --- | --- | --- |
| GSE138852, human AD brain scRNA | `data/raw/GSE138852` | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE138852 |
| GSE162610, mouse spinal-cord injury scRNA | `data/raw/GSE162610` | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE162610 |
| GSE301260, rat status epilepticus Visium | `data/raw/GSE301260` | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE301260 |
| GSE288888, human TLE hippocampus Visium | `data/raw/GSE288888` | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE288888 |
| PXD064519, human TLE LFQ proteome | `data/raw/PXD064519` | https://www.ebi.ac.uk/pride/archive/projects/PXD064519 |
| PXD068312, TMT proteome | `data/raw/PXD068312` | https://www.ebi.ac.uk/pride/archive/projects/PXD068312 |
| FinnGen R10, epilepsy / status epilepticus | `data/raw/finngen` | https://r10.finngen.fi/ |
| scFEA flux-inference tool | `data/reference/tools/scFEA-master` | https://github.com/changwn/scFEA |

## Credentials and privacy

The authenticated OpenGWAS routes require a personal JSON Web Token. **No token
is stored in this repository.** Scripts read the token from the path given by the
`OPENGWAS_JWT_PATH` environment variable instead of a hard-coded location:

```powershell
$env:OPENGWAS_JWT_PATH = "C:\path\to\your\opengwas_jwt.txt"
```

## Interactive web demo

`examples/TRIDENT_web_demo.html` is a static, zero-backend page that runs entirely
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

The archived code snapshot is permanently deposited on Zenodo and can be cited
as:

> Zhenglin Liu. dmuliuzhenglin-ai/TRIDENT: v0.6.1. Zenodo.
> https://doi.org/10.5281/zenodo.25049967

Citation details for the accompanying manuscript will be added on publication.

## License

Released under the MIT License. See [LICENSE](LICENSE).
