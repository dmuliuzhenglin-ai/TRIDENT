# -*- R -*-
# Smaller public Python helpers not covered by the thematic wrapper files:
# the full specification-report workflow, density-ratio estimation for
# covariate shift, and the canonical 0-1 loss matrix.

#' Full structural-assumption criticism report for a raw count matrix.
#'
#' Runs the permutation structure test, anchor calibration diagnostics and
#' falsification-frontier summary in one call.
#'
#' @param counts Cell-by-gene raw-count data.frame.
#' @param signatures Optional signature mapping; \code{NULL} uses built-ins.
#' @param n_perm Number of permutations.
#' @param rho Working L1 budget.
#' @param order_margin Mechanistic ordering margin.
#' @param seed Random seed.
#' @return A (possibly nested) list of report tables and statistics.
#' @export
specification_report <- function(counts, signatures = NULL, n_perm = 200L,
                                 rho = 0.30, order_margin = 0.5, seed = 0L) {
  mod <- .get_mod()
  reticulate::py_to_r(mod$specification_report(
    counts, signatures = signatures, n_perm = as.integer(n_perm),
    rho = rho, order_margin = order_margin, seed = as.integer(seed)))
}

#' Estimate the test/calibration covariate density ratio p_test(x)/p_cal(x).
#'
#' A probabilistic classifier (test = 1, calibration = 0) supplies odds that
#' estimate the importance weights used by weighted conformal prediction.
#'
#' @param X_cal Calibration feature matrix.
#' @param X_test Test feature matrix.
#' @return Numeric vector of weights for the calibration rows.
#' @export
estimate_density_ratio <- function(X_cal, X_test) {
  mod <- .get_mod()
  reticulate::py_to_r(mod$estimate_density_ratio(X_cal, X_test))
}

#' Canonical K x K 0-1 loss matrix (0 on the diagonal, 1 elsewhere).
#'
#' @param K Number of fates.
#' @return Numeric matrix usable as \code{loss_matrix} in
#'   \code{\link{robust_decision}} and \code{\link{conformal_risk_control}}.
#' @export
zero_one_loss <- function(K = 3L) {
  mod <- .get_mod()
  reticulate::py_to_r(mod$zero_one_loss(as.integer(K)))
}
