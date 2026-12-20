# -*- R -*-
# R wrappers for the T10-b external-information rescue study
# (Python module 'rescue').
#
# The shared-constant-bias impossibility of theorem T10 cannot be resolved by
# resampling alone. These functions quantify which external moments can anchor
# the biased lower bound: a matched negative-control offset, an independent
# cohort's ambiguity floor, and an oracle ceiling used only as a benchmark.

#' A centered constant logit displacement vector.
#'
#' @param K Number of fates.
#' @param strength Euclidean norm of the offset in centered-logit units.
#' @param seed Random seed.
#' @return Numeric vector of length \code{K} summing to zero.
#' @export
rescue_constant_offset <- function(K = 3L, strength = 1.2, seed = 0L) {
  mod <- .get_mod()
  reticulate::py_to_r(
    mod$constant_offset(as.integer(K), strength = strength,
                        seed = as.integer(seed)))
}

#' Estimate a shared bias offset as a difference of mean logits.
#'
#' @param control_logits_obs Logits of reference-condition cells measured under
#'   the deployment bias (n_ctrl x K).
#' @param reference_logits Training-time logits of the same reference fate.
#' @return Numeric offset vector (length K).
#' @export
negative_control_offset <- function(control_logits_obs, reference_logits) {
  mod <- .get_mod()
  reticulate::py_to_r(
    mod$negative_control_offset(control_logits_obs, reference_logits))
}

#' Certify a logit matrix over a rho grid (rescue-study evaluator).
#'
#' @param L Cell-by-fate logit/liability matrix.
#' @param y 0-based true labels (scoring only).
#' @param rho_grid Numeric budget grid.
#' @param order_margin Mechanistic ordering margin.
#' @return A list with \code{curve} (data.frame) and \code{kstar}.
#' @export
rescue_evaluate_curve <- function(L, y, rho_grid = c(0.30, 0.45, 0.60, 0.75, 0.90),
                                  order_margin = 0.5) {
  mod <- .get_mod()
  out <- mod$evaluate_curve(
    L, as.integer(y), rho_grid = rho_grid, order_margin = order_margin)
  list(curve = reticulate::py_to_r(out[[0]]),
       kstar = reticulate::py_to_r(out[[1]]))
}

#' Run one T10-b external-information rescue comparison.
#'
#' Simulates a shared deployment logit bias and compares the uncorrected
#' anchor, a matched negative-control moment correction, a mismatched control
#' (identification failure), an oracle ceiling, the passive bootstrap budget
#' and an independent-cohort budget floor. Test labels are used only for
#' scoring; rho is never selected from them.
#'
#' @param n Total simulated cells (half train / half deployment test).
#' @param sigma Within-fate noise scale.
#' @param frac_exposed Fraction of the deployment batch carrying the shift;
#'   \code{1} (default) is a whole biased batch, smaller values model a known
#'   exposed condition whose members are corrected as a group.
#' @param logit_shift Offset norm along the training discriminant axis.
#' @param n_control Number of negative-control reference cells.
#' @param rho_work Working budget for the external-floor point.
#' @param rho_grid Numeric budget grid.
#' @param external_sigma Optional noise scale for a more ambiguous external
#'   cohort; \code{NULL} matches the main cohort difficulty.
#' @param external_shared_bias Whether the external cohort shares the bias.
#' @param external_frac_exposed Exposed fraction in that external cohort.
#' @param tolerance CV non-inferiority tolerance for the admitted ensemble.
#' @param cv Cross-validation folds.
#' @param calib_confidence Bootstrap-budget coverage.
#' @param seed Random seed.
#' @param order_margin Mechanistic ordering margin.
#' @param compute_external Whether to evaluate the independent-cohort floor
#'   (default \code{TRUE}; set \code{FALSE} to skip its LP in bulk loops).
#' @return A named list of data.frames (\code{curves}, \code{operating_points},
#'   \code{external_curve}) and scalar/vector diagnostics. When
#'   \code{compute_external = FALSE}, \code{external_curve} is \code{NULL} and
#'   \code{rho_floor} equals \code{rho_work}.
#' @export
rescue_study <- function(n = 800L, sigma = 3.0, frac_exposed = 1.0,
                         logit_shift = 2.2, n_control = 150L, rho_work = 0.60,
                         rho_grid = c(0.30, 0.45, 0.60, 0.75, 0.90),
                         external_sigma = NULL, external_shared_bias = FALSE,
                         external_frac_exposed = 0.0, tolerance = 0.08,
                         cv = 4L, calib_confidence = 0.9, seed = 0L,
                         order_margin = 0.5, compute_external = TRUE) {
  mod <- .get_mod()
  out <- mod$rescue_study(
    n = as.integer(n), sigma = sigma, frac_exposed = frac_exposed,
    logit_shift = logit_shift, n_control = as.integer(n_control),
    rho_work = rho_work, rho_grid = rho_grid,
    external_sigma = external_sigma,
    external_shared_bias = external_shared_bias,
    external_frac_exposed = external_frac_exposed,
    tolerance = tolerance, cv = as.integer(cv),
    calib_confidence = calib_confidence, seed = as.integer(seed),
    order_margin = order_margin, compute_external = compute_external)
  reticulate::py_to_r(out)
}

#' Replicate the rescue comparison and summarise paired differences.
#'
#' @param n_reps Number of independent seeds.
#' @param rho_grid Optional rho grid; leave \code{NULL} (default) to evaluate
#'   only \code{rho_work}, which is the fast paired-inference path.
#' @param compute_external Whether to fit the independent external cohort for
#'   every replicate (default \code{FALSE}; the external floor is normally
#'   reported from a dedicated representative run).
#' @inheritParams rescue_study
#' @return A list with \code{replicates} (data.frame) and \code{summary}
#'   (nested list of means and paired bootstrap 95\% CIs).
#' @export
rescue_replicates <- function(n_reps = 20L, n = 500L, sigma = 3.0,
                             frac_exposed = 1.0, logit_shift = 2.2,
                             rho_work = 0.60, seed0 = 0L,
                             external_sigma = NULL, n_control = 150L,
                             cv = 4L, tolerance = 0.08,
                             order_margin = 0.5, rho_grid = NULL,
                             compute_external = FALSE) {
  mod <- .get_mod()
  args <- list(
    n_reps = as.integer(n_reps), n = as.integer(n), sigma = sigma,
    frac_exposed = frac_exposed, logit_shift = logit_shift,
    rho_work = rho_work, seed0 = as.integer(seed0),
    external_sigma = external_sigma, n_control = as.integer(n_control),
    cv = as.integer(cv), tolerance = tolerance,
    order_margin = order_margin, compute_external = compute_external)
  if (!is.null(rho_grid)) args$rho_grid <- rho_grid
  out <- do.call(mod$rescue_replicates, args)
  list(replicates = reticulate::py_to_r(out[[0]]),
       summary = reticulate::py_to_r(out[[1]]))
}
