# -*- R -*-
# Generics for the IPFA high-level entry point and accessors.

#' Run IPFA on an expression container.
#'
#' @param object A cells-by-genes matrix, a Seurat object, a
#'   SingleCellExperiment or a SpatialExperiment.
#' @param ... Further arguments passed to the methods (rho, alpha, labels,
#'   groups, assay/layer selection, etc.).
#' @return An \code{\linkS4class{IpfaResult}}.
#' @export
setGeneric("ipfa", function(object, ...) standardGeneric("ipfa"))

#' Structural sharp identified set.
#' @param x An IpfaResult.
#' @return data.frame.
#' @export
setGeneric("ipfaSharp", function(x, ...) standardGeneric("ipfaSharp"))

#' Conformal calibration.
#' @param x An IpfaResult.
#' @return list.
#' @export
setGeneric("ipfaConformal", function(x, ...) standardGeneric("ipfaConformal"))

#' Globally reconciled allocation.
#' @param x An IpfaResult.
#' @return list.
#' @export
setGeneric("ipfaGlobal", function(x, ...) standardGeneric("ipfaGlobal"))

#' Value-of-information experiment design.
#' @param x An IpfaResult.
#' @return list.
#' @export
setGeneric("ipfaVoi", function(x, ...) standardGeneric("ipfaVoi"))

#' Fate labels.
#' @param x An IpfaResult.
#' @return character.
#' @export
setGeneric("ipfaFates", function(x, ...) standardGeneric("ipfaFates"))

#' Cell/spot identifiers.
#' @param x An IpfaResult.
#' @return character.
#' @export
setGeneric("ipfaCellIds", function(x, ...) standardGeneric("ipfaCellIds"))

#' Spatial coordinates.
#' @param x An IpfaResult.
#' @return matrix (0 rows when absent).
#' @export
setGeneric("ipfaSpatial", function(x, ...) standardGeneric("ipfaSpatial"))
