# -*- R -*-
# Show and accessor methods for IpfaResult.

setMethod("show", "IpfaResult", function(object) {
  cat("An IPFA result\n")
  cat("  source      :", object@source_class, "\n")
  cat("  cells/spots :", length(object@cell_ids), "\n")
  cat("  fates       :", paste(object@fates, collapse = ", "), "\n")
  wcols <- paste0("sharp_width_", object@fates)
  if (nrow(object@sharp) > 0 && all(wcols %in% names(object@sharp))) {
    w <- as.matrix(object@sharp[, wcols, drop = FALSE])
    cat(sprintf("  sharp width : mean %.4f | max %.4f\n", mean(w), max(w)))
  }
  if (!is.null(object@conformal$Q)) {
    md <- object@conformal$mode
    if (is.null(md)) md <- "unknown"
    cat(sprintf("  conformal Q : %.4f (mode: %s)\n", object@conformal$Q, md))
  }
  if (length(object@voi) &&
      !is.null(object@voi$recommendation$intervention)) {
    cat("  recommended :", object@voi$recommendation$intervention, "\n")
  }
  if (nrow(object@spatial) > 0) cat("  spatial     : coordinates present\n")
  invisible(object)
})

setMethod("ipfaSharp", "IpfaResult", function(x, ...) x@sharp)
setMethod("ipfaConformal", "IpfaResult", function(x, ...) x@conformal)
setMethod("ipfaGlobal", "IpfaResult", function(x, ...) x@global)
setMethod("ipfaVoi", "IpfaResult", function(x, ...) x@voi)
setMethod("ipfaFates", "IpfaResult", function(x, ...) x@fates)
setMethod("ipfaCellIds", "IpfaResult", function(x, ...) x@cell_ids)
setMethod("ipfaSpatial", "IpfaResult", function(x, ...) x@spatial)
