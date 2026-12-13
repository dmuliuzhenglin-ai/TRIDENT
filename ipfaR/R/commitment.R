# -*- R -*-
# R wrappers around the IPFA trajectory layer (partial-ID commitment intervals).

#' Lightweight PCA pseudotime scaled to [0, 1] (no scanpy required).
#' @param L n x K matrix of latent liabilities.
#' @param root Which end of the first principal component is the origin ("min"/"max").
#' @return Numeric pseudotime vector of length n.
#' @export
infer_pseudotime <- function(L, root = "min") {
  mod <- .get_mod()
  reticulate::py_to_r(mod$infer_pseudotime(L, root = root))
}

#' Point and partial-ID interval of each fate's commitment time.
#' @param sharp Data.frame returned by \code{structural_sharp_set}.
#' @param pseudotime Numeric pseudotime vector (same axis for every bootstrap).
#' @param sharp_boot Optional list of bootstrap sharp data.frames.
#' @param confidence Quantile level defining [t_lo, t_hi].
#' @return R data.frame with the point and identified commitment interval per fate.
#' @export
commitment_interval <- function(sharp, pseudotime, sharp_boot = NULL,
                                confidence = 0.9) {
  mod <- .get_mod()
  reticulate::py_to_r(mod$commitment_interval(
    sharp, pseudotime, sharp_boot = sharp_boot, confidence = confidence))
}

#' Partial-ID commitment intervals from multinomial bootstrap counts.
#' @param counts Data.frame of raw counts (cells x genes).
#' @param pseudotime Optional numeric pseudotime; inferred when NULL.
#' @param n_boot Number of bootstrap replicates.
#' @param rho Structural ambiguity budget (L1 mass).
#' @inheritParams commitment_interval
#' @return R data.frame of commitment point and interval per fate.
#' @export
bootstrap_commitment <- function(counts, pseudotime = NULL, n_boot = 50L,
                                 confidence = 0.9, rho = 0.30, seed = 0L) {
  mod <- .get_mod()
  reticulate::py_to_r(mod$bootstrap_commitment(
    counts, pseudotime = pseudotime, n_boot = as.integer(n_boot),
    confidence = confidence, rho = rho, seed = as.integer(seed)))
}
