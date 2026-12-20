# -*- R -*-
# R wrappers for the certification-discrimination benchmark (certbench) and
# the T10 shared-confounding stress test (Python module 'certbench').
#
# These functions reproduce the label-free Rashomon comparison of
# Bhupatiraju & Bhupatiraju (arXiv:2610.11185) against the anchored structural
# sharp certificate on controlled Gaussian gold standards.

.cb_int <- function(x) if (is.null(x)) NULL else as.integer(x)

#' Simulated Gaussian-mixture gold standard with known terminal fates.
#'
#' @param n Number of cells.
#' @param K Number of fates.
#' @param d Number of features.
#' @param sigma Within-fate noise scale.
#' @param seed Random seed.
#' @return A list with \code{X} (n x d), \code{y} (0-based integer labels) and
#'   \code{centers} (K x d).
#' @export
certbench_goldstandard <- function(n = 600L, K = 3L, d = 12L,
                                   sigma = 3.0, seed = 0L) {
  mod <- .get_mod()
  out <- mod$make_goldstandard(
    n = as.integer(n), K = as.integer(K), d = as.integer(d),
    sigma = sigma, seed = as.integer(seed))
  list(X = reticulate::py_to_r(out[[0]]),
       y = reticulate::py_to_r(out[[1]]),
       centers = reticulate::py_to_r(out[[2]]))
}

#' Confounded gold standard with a shared constant-bias hard subgroup (T10).
#'
#' @param frac_hard Fraction of cells pushed toward an incorrect fate centre.
#' @inheritParams certbench_goldstandard
#' @return A list with \code{X}, \code{y} and \code{hard} (indices of the
#'   confounded subgroup).
#' @export
certbench_confounded <- function(n = 600L, K = 3L, d = 12L, sigma = 3.0,
                                 frac_hard = 0.18, seed = 0L) {
  mod <- .get_mod()
  out <- mod$make_confounded_goldstandard(
    n = as.integer(n), K = as.integer(K), d = as.integer(d), sigma = sigma,
    frac_hard = frac_hard, seed = as.integer(seed))
  list(X = reticulate::py_to_r(out[[0]]),
       y = reticulate::py_to_r(out[[1]]),
       hard = reticulate::py_to_r(out[[2]]))
}

#' Cross-validated non-inferiority admission of heterogeneous classifiers.
#'
#' Models whose CV accuracy is within \code{tolerance} of the LDA baseline are
#' admitted to the Rashomon pool. Fitted model objects remain Python objects;
#' this function is primarily used internally by \code{\link{certbench_run}}.
#'
#' @param X Training features.
#' @param y 0-based training labels.
#' @param tolerance Allowed CV-accuracy gap below the baseline.
#' @param cv Number of cross-validation folds.
#' @param seed Random seed.
#' @return A list with \code{models} (Python dict of fitted estimators),
#'   \code{baseline_cv} and \code{cv_accuracy} (named R list).
#' @export
certbench_admitted <- function(X, y, tolerance = 0.06, cv = 5L, seed = 0L) {
  mod <- .get_mod()
  out <- mod$build_admitted_ensemble(
    X, as.integer(y), tolerance = tolerance, cv = as.integer(cv),
    seed = as.integer(seed))
  list(models = out[[0]],
       baseline_cv = reticulate::py_to_r(out[[1]]),
       cv_accuracy = reticulate::py_to_r(out[[2]]))
}

#' Run one certification comparison (single / Rashomon / structural margins).
#'
#' @param calib_confidence Coverage used to calibrate rho from homogeneous
#'   bootstrap anchor refits.
#' @param rho Optional fixed L1 budget; when \code{NULL} it is calibrated.
#' @inheritParams certbench_admitted
#' @inheritParams certbench_goldstandard
#' @return A list of AUCs, error rate, calibrated \code{rho}, admitted-model
#'   count, test labels and the three per-cell margin vectors.
#' @export
certbench_run <- function(n = 600L, sigma = 3.0, tolerance = 0.06,
                          seed = 0L, calib_confidence = 0.9,
                          rho = NULL, cv = 5L) {
  mod <- .get_mod()
  out <- mod$run_certification_experiment(
    n = as.integer(n), sigma = sigma, tolerance = tolerance,
    seed = as.integer(seed), calib_confidence = calib_confidence,
    rho = rho, cv = as.integer(cv))
  reticulate::py_to_r(out)
}

#' Replicate the certification comparison and summarise paired differences.
#'
#' @param n_reps Number of independent replications.
#' @param seed0 Seed of the first replication (incremented per replicate).
#' @inheritParams certbench_run
#' @return A list with \code{replicates} (per-replicate data.frame) and
#'   \code{summary} (means, SDs and paired bootstrap 95\% CIs).
#' @export
certbench_replicate <- function(n_reps = 50L, n = 600L, sigma = 3.0,
                                tolerance = 0.06, calib_confidence = 0.9,
                                seed0 = 0L) {
  mod <- .get_mod()
  out <- mod$replicate_study(
    n_reps = as.integer(n_reps), n = as.integer(n), sigma = sigma,
    tolerance = tolerance, calib_confidence = calib_confidence,
    seed0 = as.integer(seed0))
  list(replicates = reticulate::py_to_r(out[[0]]),
       summary = reticulate::py_to_r(out[[1]]))
}

#' Summarise a per-replicate certification table.
#'
#' @param df data.frame returned as \code{replicates} by
#'   \code{\link{certbench_replicate}}.
#' @return Nested list of AUC means/SDs and paired-difference bootstrap CIs.
#' @export
certbench_summary <- function(df) {
  mod <- .get_mod()
  reticulate::py_to_r(mod$summarize_replicates(df))
}

#' Structural AUC sensitivity across an L1-budget grid.
#'
#' @param rho_grid Numeric budgets; \code{NULL} uses
#'   \code{c(0.15, 0.30, 0.50, 0.75, 1.00)}.
#' @inheritParams certbench_run
#' @return data.frame with one row per budget and the three AUC columns.
#' @export
certbench_rho_sensitivity <- function(seed = 0L, rho_grid = NULL,
                                      n = 600L, sigma = 3.0,
                                      tolerance = 0.06,
                                      calib_confidence = 0.9, cv = 5L) {
  mod <- .get_mod()
  reticulate::py_to_r(mod$rho_sensitivity(
    seed = as.integer(seed), rho_grid = rho_grid,
    n = as.integer(n), sigma = sigma, tolerance = tolerance,
    calib_confidence = calib_confidence, cv = as.integer(cv)))
}

#' T10 shared-confounding stress test.
#'
#' On a confounded gold standard, reports the fraction of errors the structural
#' certificate still endorses (\code{confident_wrong}) and the certified
#' fraction over a budget grid, together with the Rashomon confident-wrong
#' rate and the passive bootstrap budget.
#'
#' @param frac_hard Fraction carrying the shared constant bias.
#' @param rho_grid Budgets to scan; \code{NULL} uses
#'   \code{c(0.30, 0.45, 0.60, 0.75, 0.90, 1.00)}.
#' @inheritParams certbench_admitted
#' @inheritParams certbench_goldstandard
#' @return A list with \code{stress_curve}, \code{rashomon_confident_wrong},
#'   \code{rho_bootstrap}, \code{error_rate}, \code{error_flag} and
#'   \code{rashomon_margin}.
#' @export
certbench_stress <- function(n = 600L, sigma = 3.0, frac_hard = 0.18,
                             tolerance = 0.08, rho_grid = NULL, seed = 0L,
                             cv = 4L, calib_confidence = 0.9) {
  mod <- .get_mod()
  out <- mod$confounding_stress_test(
    n = as.integer(n), sigma = sigma, frac_hard = frac_hard,
    tolerance = tolerance, rho_grid = rho_grid, seed = as.integer(seed),
    cv = as.integer(cv), calib_confidence = calib_confidence)
  reticulate::py_to_r(out)
}
