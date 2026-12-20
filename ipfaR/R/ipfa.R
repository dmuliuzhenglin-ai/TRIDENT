# -*- R -*-
# User-facing wrappers around the Python IPFA (package 'demos').
# Matrices/vectors convert to numpy; pandas DataFrames convert to R data.frames.

#' Install the Python IPFA core (package 'demos-death').
#'
#' @param method,conda Passed to \code{reticulate::py_install}.
#' @param package Python distribution name on PyPI.
#' @export
install_ipfa <- function(method = "auto", conda = "auto",
                         package = "demos-death") {
  reticulate::py_install(package, method = method, conda = conda, pip = TRUE)
}

#' Fit the full IPFA pipeline (M2 anchor -> M3 sharp set -> M5 conformal).
#'
#' @param L n x K matrix of latent liabilities.
#' @param y Optional integer vector of true fate labels (0-based).
#' @param groups Optional grouping vector for group conformal.
#' @param rho Structural ambiguity budget (L1 mass).
#' @param alpha Miscoverage level.
#' @param order_margin Liability gap threshold for structural ordering.
#' @param calib_frac Fraction of groups used for calibration.
#' @param seed Random seed.
#' @return A list with \code{sharp}, \code{conformal},
#'   \code{lo_expanded} and \code{hi_expanded}.
#' @export
ipfa_fit <- function(L, y = NULL, groups = NULL, rho = 0.30, alpha = 0.1,
                     order_margin = 0.5, calib_frac = 0.5, seed = 0L) {
  mod <- .get_mod()
  res <- mod$ipfa_fit(
    L, y, groups,
    rho = rho, alpha = alpha, order_margin = order_margin,
    calib_frac = calib_frac, seed = as.integer(seed))
  list(sharp = reticulate::py_to_r(res$sharp),
       conformal = reticulate::py_to_r(res$conformal),
       lo_expanded = reticulate::py_to_r(res$lo_expanded),
       hi_expanded = reticulate::py_to_r(res$hi_expanded))
}

#' M3: structural sharp identified set (exact LP extrema).
#' @inheritParams ipfa_fit
#' @param solver LP backend: \code{"highs"} (default, Python/SciPy via
#'   reticulate) or \code{"lpsolve"} (native R via \pkg{lpSolveAPI}, no Python
#'   solver). Both solve the same polytope and are dual-verified; see
#'   \code{\link{structural_sharp_set_lpsolve}}.
#' @return R data.frame of anchor probabilities and sharp intervals.
#' @export
structural_sharp_set <- function(L, rho = 0.30, order_margin = 0.5,
                                 solver = c("highs", "lpsolve")) {
  solver <- match.arg(solver)
  if (solver == "lpsolve") {
    return(structural_sharp_set_lpsolve(
      L, rho = rho, order_margin = order_margin))
  }
  mod <- .get_mod()
  reticulate::py_to_r(
    mod$structural_sharp_set(L, rho = rho, order_margin = order_margin))
}

#' M5: end-to-end conformal calibration of the partial-identification box.
#' @param sharp Data.frame returned by \code{structural_sharp_set}.
#' @inheritParams ipfa_fit
#' @return A list with the calibration table and expanded lower/upper boxes.
#' @export
conformalize_sharp <- function(sharp, y = NULL, groups = NULL, alpha = 0.1,
                               calib_frac = 0.5, seed = 0L) {
  mod <- .get_mod()
  res <- mod$conformalize_sharp(
    sharp, y, groups, alpha = alpha,
    calib_frac = calib_frac, seed = as.integer(seed))
  # Python returns a tuple (table, lo, hi)
  list(table = reticulate::py_to_r(res[[0]]),
       lo_expanded = reticulate::py_to_r(res[[1]]),
       hi_expanded = reticulate::py_to_r(res[[2]]))
}

#' M4: globally mass-consistent allocation within the per-cell sharp boxes.
#' @param global_pi Optional target population fate shares.
#' @param tol Tolerance on the global share constraint.
#' @param solver LP backend: \code{"highs"} (default, Python/SciPy) or
#'   \code{"lpsolve"} (native R); see
#'   \code{\link{global_allocation_lpsolve}}.
#' @return A list with the reconciled matrix and diagnostics.
#' @export
global_consistent_allocation <- function(sharp, global_pi = NULL, tol = 0.02,
                                         solver = c("highs", "lpsolve")) {
  solver <- match.arg(solver)
  if (solver == "lpsolve") {
    return(global_allocation_lpsolve(sharp, global_pi = global_pi, tol = tol))
  }
  mod <- .get_mod()
  res <- mod$global_consistent_allocation(sharp, global_pi, tol)
  list(P_global = reticulate::py_to_r(res[[0]]),
       diagnostics = reticulate::py_to_r(res[[1]]))
}

#' M6: value-of-information minimum identifying experiment.
#' @param execution_table Optional named list of execution coefficient vectors.
#' @param costs Optional named list of intervention costs.
#' @return A list with the ranked table and the recommendation.
#' @export
minimal_identifying_experiment <- function(L, execution_table = NULL,
                                          costs = NULL, rho = 0.30) {
  mod <- .get_mod()
  res <- mod$minimal_identifying_experiment(
    L, execution_table, costs, rho = rho)
  list(table = reticulate::py_to_r(res[[0]]),
       recommendation = reticulate::py_to_r(res[[1]]))
}
