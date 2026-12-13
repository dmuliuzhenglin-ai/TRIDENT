# -*- R -*-
# User-facing R wrappers around the IPFA decision layer and data-driven
# ambiguity calibration (Python modules 'decision' and 'ambiguity').

#' Gamma-minimax (or minimax-regret) robust decision from a sharp identified set.
#'
#' @param sharp Data.frame returned by \code{structural_sharp_set}.
#' @param loss_matrix Optional K x K (or A x K) cost matrix; defaults to 0-1 loss.
#' @param use_regret Logical, minimax-regret instead of absolute Gamma-minimax.
#' @param abstain_threshold Optional numeric; flag abstention when the best
#'   worst-case loss still exceeds it.
#' @return R data.frame of the chosen action, worst-case loss and anchor agreement.
#' @export
robust_decision <- function(sharp, loss_matrix = NULL, use_regret = FALSE,
                            abstain_threshold = NULL) {
  mod <- .get_mod()
  reticulate::py_to_r(mod$robust_decision(
    sharp, loss_matrix = loss_matrix, use_regret = use_regret,
    abstain_threshold = abstain_threshold))
}

#' Conformal risk control of the robust decision (finite-sample risk bound).
#'
#' @param y Integer vector of true fate labels (0-based).
#' @param groups Optional grouping vector for group split.
#' @param alpha Allowable expected-loss level.
#' @param calib_frac Fraction of groups used for calibration.
#' @param seed Random seed.
#' @inheritParams robust_decision
#' @return R data.frame of test decisions; the Python attributes carry the
#'   empirical risk and calibration quantile.
#' @export
conformal_risk_control <- function(sharp, y, groups = NULL,
                                   loss_matrix = NULL, alpha = 0.1,
                                   calib_frac = 0.5, seed = 0L) {
  mod <- .get_mod()
  reticulate::py_to_r(mod$conformal_risk_control(
    sharp, y, groups = groups, loss_matrix = loss_matrix, alpha = alpha,
    calib_frac = calib_frac, seed = as.integer(seed)))
}

#' Estimate the L1 ambiguity budget from bootstrap anchor liabilities.
#'
#' @param L_boot B x n x K array of liabilities rerun on B bootstrap replicates.
#' @param L_ref Optional n x K reference liabilities; defaults to the mean.
#' @param confidence Probability mass of the anchor L1 error covered by rho.
#' @return A list with \code{rho} and the per-cell \code{table}.
#' @export
rho_from_bootstrap_anchors <- function(L_boot, L_ref = NULL,
                                       confidence = 0.9) {
  mod <- .get_mod()
  res <- mod$rho_from_bootstrap_anchors(
    L_boot, L_ref = L_ref, confidence = confidence)
  list(rho = reticulate::py_to_r(res[[0]]),
       table = reticulate::py_to_r(res[[1]]))
}

#' Data-driven rho from raw counts (multinomial sequencing-noise bootstrap).
#'
#' @param counts Data.frame of raw counts (cells x genes).
#' @param signatures Optional Python signature mapping; defaults to built-ins.
#' @param n_boot Number of bootstrap replicates.
#' @param confidence Confidence level for the anchor L1 error quantile.
#' @param seed Random seed.
#' @return A list with \code{rho} and the per-cell \code{table}.
#' @export
bootstrap_counts_rho <- function(counts, signatures = NULL, n_boot = 100L,
                                 confidence = 0.9, seed = 0L) {
  mod <- .get_mod()
  res <- mod$bootstrap_counts_rho(
    counts, signatures = signatures, n_boot = as.integer(n_boot),
    confidence = confidence, seed = as.integer(seed))
  list(rho = reticulate::py_to_r(res[[0]]),
       table = reticulate::py_to_r(res[[1]]))
}
