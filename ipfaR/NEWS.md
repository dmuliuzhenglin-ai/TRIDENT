# ipfaR 0.5.0

* Added an optional **pure-R LP backend** for the M3 sharp identified set and
  M4 global allocation via \pkg{lpSolveAPI}:
  `structural_sharp_set_lpsolve` and `global_allocation_lpsolve`. The existing
  `structural_sharp_set()` and `global_consistent_allocation()` gain a
  `solver = c("highs", "lpsolve")` argument; the default remains the
  Python/SciPy HiGHS path, so existing numerical output is unchanged.
* Dual-solver verification over five seeds, two anchor regimes and five
  budgets: M3 per-cell extrema agree to within `3.3e-16`, and M4 optimal L1
  objective/feasibility to within `5.3e-15`. The M4 allocation vector can
  differ between solvers under L1 optimum degeneracy while attaining the same
  objective; this is reported rather than treated as an error. See
  `scripts/run_lpsolve_dual_check.R` and `results/lpsolve_dual_check.csv`.
* testthat coverage for the native backend and HiGHS cross-check (35
  expectations; Python-dependent comparisons skip when the Python core is
  unavailable).

# ipfaR 0.4.0

* Added the T10-b external-information rescue interface:
  `rescue_study`, `rescue_replicates`, `rescue_evaluate_curve`,
  `rescue_constant_offset` and `negative_control_offset`. These quantify how a
  matched negative-control moment anchors the lower bound that passive
  bootstrap/Rashomon certificates miss, include a mismatched control as an
  identification-assumption failure, and report an independent-cohort
  ambiguity floor plus an oracle ceiling.
* Testthat coverage for the rescue wrappers.

# ipfaR 0.3.0

* Added R wrappers for the **certbench** certification-discrimination
  benchmark and the **T10** shared-confounding stress test:
  `certbench_goldstandard`, `certbench_confounded`, `certbench_admitted`,
  `certbench_run`, `certbench_replicate`, `certbench_summary`,
  `certbench_rho_sensitivity`, `certbench_stress`.
* Added real-cohort certification and external anchoring wrappers:
  `load_gene_by_cell_csv`, `align_labels`, `anchor_logits`,
  `anchor_logits_from_scores`, `certify_logits`, `real_certification`,
  `condition_consistency`, `cross_cohort_anchor`.
* Exposed previously missing helpers: `specification_report`,
  `estimate_density_ratio`, `zero_one_loss`.
* Added a bundled example count matrix under `inst/extdata` and a getting
  started vignette.
* Added testthat coverage for the new interfaces.

# ipfaR 0.2.0

* Robust Gamma-minimax / minimax-regret decisions and conformal risk control.
* Data-driven ambiguity calibration (`bootstrap_counts_rho`,
  `rho_from_bootstrap_anchors`).
* Pseudotime commitment intervals and bootstrap uncertainty.
* Four advanced layers: differentiable sharp layer, falsification tests,
  conditional/adaptive conformal, and sequential value of information.
* S4 `IpfaResult` methods for matrices, Seurat, SingleCellExperiment and
  SpatialExperiment, with ggplot2 plotting.
