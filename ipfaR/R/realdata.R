# -*- R -*-
# R wrappers for structural certification on real public cohorts and
# cross-cohort external anchoring (Python module 'realdata').
#
# These routines test external consistency with independently fixed condition
# labels; without an experimental per-cell death-fate ground truth they do not
# claim fate-prediction accuracy.

#' Read a gene-by-cell count CSV and transpose it to cell-by-gene.
#'
#' @param path File path; first column holds gene names, first row barcodes.
#' @return data.frame with cells as rows and genes as columns, rownames =
#'   barcodes.
#' @export
load_gene_by_cell_csv <- function(path) {
  mod <- .get_mod()
  reticulate::py_to_r(mod$load_gene_by_cell_csv(as.character(path)))
}

#' Align a metadata table to count rows on shared barcodes.
#'
#' @param counts Cell-by-gene data.frame (or its rownames).
#' @param metadata data.frame containing a barcode column and labels.
#' @param barcode_col Name of the barcode column in \code{metadata}.
#' @param label_cols Character vector of label columns to retain.
#' @return A list with \code{barcodes} (shared order) and \code{labels}.
#' @export
align_labels <- function(counts, metadata, barcode_col = "barcode",
                         label_cols = NULL) {
  mod <- .get_mod()
  out <- mod$align_labels(
    counts, metadata, barcode_col = barcode_col, label_cols = label_cols)
  list(barcodes = reticulate::py_to_r(out[[0]]),
       labels = reticulate::py_to_r(out[[1]]))
}

#' Reproduce the M1 liability anchor from raw counts.
#'
#' @param counts Cell-by-gene raw-count data.frame.
#' @param signatures Optional signature mapping; \code{NULL} uses built-ins.
#' @return n x K numeric matrix of liabilities.
#' @export
anchor_logits <- function(counts, signatures = NULL) {
  mod <- .get_mod()
  reticulate::py_to_r(mod$anchor_logits(counts, signatures = signatures))
}

#' Build the anchor directly from retained death-score columns.
#'
#' Used when only cuproptosis/disulfidptosis/FR/LDAM scores (not raw counts)
#' are available, e.g. the mouse GSE162610 cohort.
#'
#' @param scores data.frame with columns
#'   \code{cuproptosis_score}, \code{disulfidptosis_score}, \code{FR_score},
#'   \code{LDAM_score}.
#' @return n x K numeric matrix of liabilities.
#' @export
anchor_logits_from_scores <- function(scores) {
  mod <- .get_mod()
  reticulate::py_to_r(mod$anchor_logits_from_scores(scores))
}

#' Certify dominant-fate margins over a budget grid from liabilities.
#'
#' The per-rho summary is converted to R immediately; the per-rho sharp boxes
#' are retained as an opaque Python object so they can be passed unchanged to
#' \code{\link{condition_consistency}} (avoiding key/type loss across the
#' language boundary).
#'
#' @param L n x K liability matrix.
#' @param rho_grid Numeric budgets; \code{NULL} uses
#'   \code{c(0.30, 0.50, 0.70, 0.90)}.
#' @param order_margin Mechanistic ordering margin.
#' @param enforce_order Whether to hard-enforce fate ordering constraints.
#' @return A list with \code{per_rho} (summary data.frame), \code{boxes}
#'   (internal object for \code{condition_consistency}), \code{n} and \code{K}.
#' @export
certify_logits <- function(L, rho_grid = NULL, order_margin = 0.5,
                           enforce_order = FALSE) {
  mod <- .get_mod()
  res <- mod$certify_logits(
    L, rho_grid = rho_grid, order_margin = order_margin,
    enforce_order = enforce_order)
  list(per_rho = reticulate::py_to_r(res$per_rho),
       boxes = res$boxes,
       n = reticulate::py_to_r(res$n),
       K = reticulate::py_to_r(res$K))
}

#' Certify directly from raw counts (anchor + grid).
#'
#' @inheritParams certify_logits
#' @inheritParams anchor_logits
#' @return Same structure as \code{\link{certify_logits}}.
#' @export
real_certification <- function(counts, rho_grid = NULL, order_margin = 0.5,
                               enforce_order = FALSE, signatures = NULL) {
  L <- anchor_logits(counts, signatures = signatures)
  certify_logits(L, rho_grid = rho_grid, order_margin = order_margin,
                 enforce_order = enforce_order)
}

#' Certification rate and mean margin across fixed experimental conditions.
#'
#' @param cert A result of \code{\link{certify_logits}}, or its \code{boxes}.
#' @param rho Budget whose box is summarised.
#' @param labels Vector of condition labels in cell order.
#' @param label_col Column name to assign to the grouping variable.
#' @return data.frame with per-condition \code{n}, \code{certified_fraction}
#'   and \code{mean_margin}.
#' @export
condition_consistency <- function(cert, rho, labels, label_col) {
  mod <- .get_mod()
  boxes <- if (is.list(cert) && !is.null(cert$boxes)) cert$boxes else cert
  out <- mod$condition_consistency(
    boxes, as.numeric(rho), as.character(labels), as.character(label_col))
  reticulate::py_to_r(out)
}

#' Translate an external cohort's non-identification rate into a budget floor.
#'
#' Implements the T10-b independent-data-source path: an external cohort not
#' sharing the reference bias supplies a lower bound on admitted ambiguity.
#'
#' @param reference_summary \code{per_rho} data.frame from
#'   \code{\link{certify_logits}} (must contain a \code{rho} column).
#' @param external_fraction Non-identified fraction in the external cohort
#'   under a matched condition (1 - certified fraction).
#' @param external_label Human-readable label of the external condition.
#' @return List with the external fraction and
#'   \code{recommended_budget_floor} aligned to the reference rho grid.
#' @export
cross_cohort_anchor <- function(reference_summary, external_fraction,
                               external_label) {
  mod <- .get_mod()
  out <- mod$cross_cohort_anchor(
    reference_summary, as.numeric(external_fraction),
    as.character(external_label))
  reticulate::py_to_r(out)
}
