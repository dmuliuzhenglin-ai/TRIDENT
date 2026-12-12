# -*- R -*-
# S4 class that wraps a complete IPFA analysis.

#' Container for an IPFA analysis.
#'
#' Holds the structural sharp identified set, the conformal calibration,
#' optional global-consistency and value-of-information results, and (when the
#' source is a spatial object) the spot coordinates.
#'
#' @slot sharp data.frame of anchor probabilities and sharp lower/upper bounds.
#' @slot conformal list with the calibration table, quantile and coverage.
#' @slot lo_expanded matrix of conformal-expanded lower bounds.
#' @slot hi_expanded matrix of conformal-expanded upper bounds.
#' @slot global list with the reconciled allocation and diagnostics.
#' @slot voi list with the experiment ranking and recommendation.
#' @slot fates character fate labels.
#' @slot cell_ids character row/spot identifiers.
#' @slot spatial matrix of spatial coordinates (0 rows when absent).
#' @slot source_class class of the originating object.
#'
#' @exportClass IpfaResult
setClass(
  "IpfaResult",
  representation(
    sharp = "data.frame",
    conformal = "list",
    lo_expanded = "matrix",
    hi_expanded = "matrix",
    global = "list",
    voi = "list",
    fates = "character",
    cell_ids = "character",
    spatial = "matrix",
    source_class = "character"
  ),
  prototype(
    sharp = data.frame(),
    conformal = list(),
    lo_expanded = matrix(numeric(0), nrow = 0, ncol = 0),
    hi_expanded = matrix(numeric(0), nrow = 0, ncol = 0),
    global = list(),
    voi = list(),
    fates = character(0),
    cell_ids = character(0),
    spatial = matrix(numeric(0), nrow = 0, ncol = 0),
    source_class = NA_character_
  )
)
