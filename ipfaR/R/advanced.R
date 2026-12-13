# -*- R -*-
# R wrappers for the four advanced IPFA methodological layers:
# falsification/specification testing, conditional & adaptive conformal,
# sequential active learning, and the differentiable sharp layer.

# --------------------------------------------------------------- specification
#' Finite-sample permutation test that the fate structure is non-random.
#' @param counts Data.frame of raw counts (cells x genes).
#' @param n_perm Number of within-library gene permutations.
#' @return R list with the observed statistic, null mean and permutation p-value.
#' @export
permutation_structure_test <- function(counts, n_perm = 200L, seed = 0L) {
  mod <- .get_mod()
  reticulate::py_to_r(mod$permutation_structure_test(
    counts, n_perm = as.integer(n_perm), seed = as.integer(seed)))
}

#' Per-constraint-family health diagnostics for one sharp fit.
#' @param L n x K matrix of latent liabilities.
#' @return R list of LP failures, nesting, width and identification diagnostics.
#' @export
constraint_diagnostics <- function(L, rho = 0.30, order_margin = 0.5) {
  mod <- .get_mod()
  reticulate::py_to_r(mod$constraint_diagnostics(
    L, rho = rho, order_margin = order_margin))
}

#' Smallest budget under which the anchor is no longer refuted.
#' @param L Reference liabilities.
#' @param L_boot Bootstrap liabilities (B x n x K); required to locate rho*.
#' @return R list with rho* and the budget-coverage frontier data.frame.
#' @export
falsification_frontier <- function(L, L_boot = NULL, confidence = 0.9) {
  mod <- .get_mod()
  reticulate::py_to_r(mod$falsification_frontier(
    L, L_boot = L_boot, confidence = confidence))
}

#' Mean width and identified fraction across a budget x margin grid.
#' @return R data.frame sensitivity surface.
#' @export
sensitivity_surface <- function(L, rho_grid = NULL, margin_grid = NULL) {
  mod <- .get_mod()
  reticulate::py_to_r(mod$sensitivity_surface(
    L, rho_grid = rho_grid, margin_grid = margin_grid))
}

# --------------------------------------------------------------- conditional CP
#' Per-group (Mondrian) calibrated conformal coverage on sharp boxes.
#' @param y Integer 0-based labels.
#' @param groups Group assignment of the same length as y.
#' @return R data.frame of per-group quantile and empirical coverage.
#' @export
mondrian_conformal <- function(sharp, y, groups, alpha = 0.1) {
  mod <- .get_mod()
  reticulate::py_to_r(mod$mondrian_conformal(
    sharp, as.integer(y), as.character(groups), alpha = alpha))
}

#' Covariate-shift weighted conformal quantile on the sharp box.
#' @param ratios Optional importance weights (test/cal density ratio).
#' @return R list with the weighted quantile and calibration coverage.
#' @export
weighted_conformal <- function(sharp, y, X_cal = NULL, X_test = NULL,
                               alpha = 0.1, ratios = NULL) {
  mod <- .get_mod()
  reticulate::py_to_r(mod$weighted_conformal(
    sharp, as.integer(y), X_cal = X_cal, X_test = X_test,
    alpha = alpha, ratios = ratios))
}

#' Adaptive Conformal Inference over a time-ordered list of (sharp, label) pairs.
#' @param sharp_list List of one-row sharp data.frames in temporal order.
#' @param y_list Integer labels corresponding to each sharp box.
#' @return R data.frame of per-step alpha, quantile and coverage.
#' @export
adaptive_conformal <- function(sharp_list, y_list, target = 0.1,
                               gamma = 0.05) {
  mod <- .get_mod()
  reticulate::py_to_r(mod$adaptive_conformal(
    sharp_list, as.integer(y_list), target = target, gamma = gamma))
}

# --------------------------------------------------------------- sequential AL
#' Greedy cost-aware sequential experiment schedule.
#' @param horizon Number of interventions to schedule.
#' @return R data.frame schedule with cumulative cost and identified fraction.
#' @export
sequential_experiment_plan <- function(L, execution_table = NULL, costs = NULL,
                                      horizon = 3L, rho = 0.30, seed = 0L) {
  mod <- .get_mod()
  reticulate::py_to_r(mod$sequential_experiment_plan(
    L, execution_table = execution_table, costs = costs,
    horizon = as.integer(horizon), rho = rho, seed = as.integer(seed)))
}

#' Random-order schedule with the same horizon for comparison.
#' @return R data.frame schedule.
#' @export
random_experiment_plan <- function(L, execution_table = NULL, costs = NULL,
                                  horizon = 3L, rho = 0.30, seed = 0L) {
  mod <- .get_mod()
  reticulate::py_to_r(mod$random_experiment_plan(
    L, execution_table = execution_table, costs = costs,
    horizon = as.integer(horizon), rho = rho, seed = as.integer(seed)))
}

#' Greedy versus average random policy at equal horizon.
#' @return R list of final identification, cost and advantage.
#' @export
policy_comparison <- function(L, execution_table = NULL, costs = NULL,
                              horizon = 3L, rho = 0.30,
                              n_random = 20L, seed = 0L) {
  mod <- .get_mod()
  reticulate::py_to_r(mod$policy_comparison(
    L, execution_table = execution_table, costs = costs,
    horizon = as.integer(horizon), rho = rho,
    n_random = as.integer(n_random), seed = as.integer(seed)))
}

# --------------------------------------------------------------- differentiable
#' Construct the differentiable soft sharp layer (PyTorch).
#' @param n_features Number of input feature columns.
#' @return Python DifferentiableSharpLayer object; call its fit/predict_box.
#' @export
dsharp_layer <- function(n_features, hidden = 16L, rho = 0.30,
                         sharpness = 12.0, seed = 0L) {
  mod <- .get_mod()
  mod$DifferentiableSharpLayer(
    as.integer(n_features), hidden = as.integer(hidden), rho = rho,
    sharpness = sharpness, seed = as.integer(seed))
}
