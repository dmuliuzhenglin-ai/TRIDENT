# ipfaR

R interface to **IPFA (Identifiability-aware Partial Fate Allocation)**. The
scientific core is the Python package `demos`; this package calls it through
[reticulate](https://rstudio.github.io/reticulate/), so native R objects
(matrices convert to numpy, pandas DataFrames convert to R `data.frame`s)
move between languages without rewriting the algorithms.

**Version 0.5.0** adds an optional pure-R LP backend (`lpSolveAPI`) for the M3
sharp set and M4 global allocation, dual-verified against the default
Python/HiGHS solver (M3 extrema agree to `3e-16`; M4 optimum/feasibility to
`5e-15`). **0.4.0** added the T10-b external-information rescue study
(matched negative-control anchoring, mismatched-control failure case,
independent-cohort budget floor and oracle ceiling). 0.3.0 completed the R
surface for the certification benchmark, the T10 shared-confounding stress
test, real-cohort certification and cross-cohort anchoring, and bundled an
example matrix plus a vignette.

## Installation

1. Install the Python core once:

```r
install.packages("reticulate")      # if not already installed
install_ipfa()                      # installs the matching Python core
```

If `demos` is a local checkout rather than an installed package, point R at
its parent directory before loading:

```r
options(ipfa.pythonpath = "D:/LDAM_Metabolism")
```

2. Install this package from source:

```r
# shell:  R CMD INSTALL ipfaR
# or R:
install.packages("path/to/ipfaR", repos = NULL, type = "source")
```

A getting-started vignette is included:

```r
browseVignettes("ipfaR")
```

## Quick start — single-cell containers

The same `ipfa()` call works on a base matrix, a **Seurat** object, a
**SingleCellExperiment** or a **SpatialExperiment**:

```r
library(ipfaR)

res <- ipfa(seurat_obj, layer = "data",
            label_col = "condition", group_col = "sample",
            rho = 0.30, alpha = 0.10)
res

ipfaSharp(res)        # anchor probabilities + sharp lo/hi intervals
ipfaConformal(res)    # calibration table, Q, target/empirical coverage
ipfaGlobal(res)       # mass-consistent reconciliation + diagnostics
ipfaVoi(res)          # experiment ranking + recommendation
ipfaFates(res)        # fate labels
```

Save vector ggplot output:

```r
ggsave("ipfa_width.pdf", autoplot(res, type = "width"),
       width = 7, height = 6)
```

## Robust decisions and calibrated ambiguity

```r
sharp <- ipfaSharp(res)

rd  <- robust_decision(sharp, use_regret = TRUE)          # minimax action/loss
crc <- conformal_risk_control(sharp, y = y, alpha = 0.1) # risk control
rho <- bootstrap_counts_rho(counts, n_boot = 100)        # data-driven budget
```

Pseudotime commitment windows, structural falsification tests, conditional /
adaptive conformal and sequential value of information are also exported:
`commitment_interval`, `bootstrap_commitment`, `permutation_structure_test`,
`falsification_frontier`, `mondrian_conformal`, `weighted_conformal`,
`adaptive_conformal`, `sequential_experiment_plan`, `policy_comparison`.

## Certification benchmark and T10 stress test

Controlled Gaussian gold standards compare the single-model margin, the
label-free Rashomon infimum and the L1-anchored structural margin:

```r
one <- certbench_run(n = 600, cv = 5)
one$auc_single; one$auc_rashomon; one$auc_structural

rep <- certbench_replicate(n_reps = 50)
rep$summary$paired$structural_minus_rashomon

st <- certbench_stress(n = 600, cv = 4)   # shared constant-bias (T10)
st$stress_curve
st$rho_bootstrap
```

Related: `certbench_goldstandard`, `certbench_confounded`,
`certbench_admitted`, `certbench_summary`, `certbench_rho_sensitivity`.

### T10-b external-information rescue

A shared constant bias is invisible to bootstrap refits. A matched
negative-control moment estimates and removes the offset for the affected
batch/condition; a deliberately mismatched control shows what happens when
the shared-bias assumption fails:

```r
one <- rescue_study(n = 800, logit_shift = 2.2, rho_work = 0.6)
one$curves
one$nc_recovery_cos

rep <- rescue_replicates(n_reps = 30)
rep$summary$paired$nc_minus_uncorrected_cer
```

Related: `rescue_replicates`, `rescue_evaluate_curve`,
`negative_control_offset`, `rescue_constant_offset`.

## Real cohorts and external anchoring

```r
counts <- load_gene_by_cell_csv("gene_by_cell.csv")
L      <- anchor_logits(counts)
cert   <- certify_logits(L, rho_grid = c(0.3, 0.5, 0.7, 0.9))
cert$per_rho

condition_consistency(cert, rho = 0.3, labels = condition,
                      label_col = "condition")

# an independent cohort's non-identification rate sets a budget floor (T10-b)
cross_cohort_anchor(cert$per_rho,
                    external_fraction = 0.507,
                    external_label = "mouse-uninjured")
```

Score-only cohorts use `anchor_logits_from_scores()`; metadata alignment uses
`align_labels()`.

## LP backends

The M3 and M4 linear programs default to the Python/SciPy HiGHS solver. An
optional pure-R backend via
[`lpSolveAPI`](https://cran.r-project.org/package=lpSolveAPI) is available when
the Python runtime is absent or as an independent solver cross-check:

```r
sharp_hi <- structural_sharp_set(L, rho = 0.6, solver = "highs")    # default
sharp_r  <- structural_sharp_set(L, rho = 0.6, solver = "lpsolve")  # pure R
alloc_r  <- global_consistent_allocation(sharp_hi, solver = "lpsolve")
```

Both backends return the same M3 extrema and the same M4 optimal objective and
feasibility. The M4 allocation vector can differ between optimal vertices
because the total-L1 solution is degenerate; that is expected, not numerical
disagreement. The reproducible comparison is in
`scripts/run_lpsolve_dual_check.R` (`results/lpsolve_dual_check.csv`).

## Other helpers

`specification_report`, `estimate_density_ratio`, `zero_one_loss`,
`structural_sharp_set_lpsolve`, `global_allocation_lpsolve`,
`structural_sharp_set`, `conformalize_sharp`, `global_consistent_allocation`,
`minimal_identifying_experiment`, `install_ipfa`.

## License

MIT. See `LICENSE`.
