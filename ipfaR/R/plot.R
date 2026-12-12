# -*- R -*-
# ggplot2 visualisations for IpfaResult. All plots are plain ggplot objects and
# can be saved as vector PDF with ggplot2::ggsave.

.width_tbl <- function(object) {
  wcols <- paste0("sharp_width_", object@fates)
  w <- as.matrix(object@sharp[, wcols, drop = FALSE])
  data.frame(cell = object@cell_ids,
             max_width = apply(w, 1, max),
             mean_width = apply(w, 1, mean),
             stringsAsFactors = FALSE)
}

.plot_width <- function(object) {
  d <- .width_tbl(object)
  d <- d[order(d$max_width), ]
  d$cell <- factor(d$cell, levels = d$cell)
  ggplot2::ggplot(d, ggplot2::aes(.data$cell, .data$max_width)) +
    ggplot2::geom_col(fill = "#2C7FB8") +
    ggplot2::coord_flip() +
    ggplot2::labs(x = NULL, y = "Maximum sharp width") +
    ggplot2::theme_bw()
}

.plot_interval <- function(object, fate) {
  if (is.null(fate)) fate <- object@fates[1]
  d <- data.frame(
    cell = object@cell_ids,
    anchor = object@sharp[[paste0("P_", fate)]],
    lo = object@sharp[[paste0("sharp_lo_", fate)]],
    hi = object@sharp[[paste0("sharp_hi_", fate)]],
    stringsAsFactors = FALSE)
  d <- d[order(d$anchor), ]
  d$cell <- factor(d$cell, levels = d$cell)
  ggplot2::ggplot(d, ggplot2::aes(.data$cell, .data$anchor)) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = .data$lo, ymax = .data$hi),
                            colour = "#D95F0E", linewidth = 1) +
    ggplot2::geom_point(colour = "#1d4e73") +
    ggplot2::coord_flip() +
    ggplot2::labs(x = NULL,
                  y = paste0(fate, " probability (anchor with sharp interval)")) +
    ggplot2::theme_bw()
}

.plot_coverage <- function(object) {
  cf <- object@conformal
  emp <- cf$empirical_coverage
  if (is.null(emp))
    return(ggplot2::ggplot() +
      ggplot2::annotate("text", x = 1, y = 1,
                        label = "No truth labels: truth coverage is not claimed") +
      ggplot2::theme_void())
  d <- data.frame(metric = c("target", "empirical"),
                  value = c(1 - cf$alpha, emp))
  ggplot2::ggplot(d, ggplot2::aes(.data$metric, .data$value)) +
    ggplot2::geom_col(fill = c("#88419D", "#2C7FB8")) +
    ggplot2::coord_cartesian(ylim = c(0, 1)) +
    ggplot2::labs(x = NULL, y = "Conformal coverage") +
    ggplot2::theme_bw()
}

.plot_voi <- function(object) {
  if (!length(object@voi) || is.null(object@voi$table))
    return(ggplot2::ggplot() +
      ggplot2::annotate("text", x = 1, y = 1, label = "VoI was not run") +
      ggplot2::theme_void())
  d <- object@voi$table
  rec <- object@voi$recommendation$intervention
  d$intervention <- factor(d$intervention, levels = rev(d$intervention))
  d$highlight <- ifelse(d$intervention == rec, "recommended", "other")
  ggplot2::ggplot(d,
    ggplot2::aes(.data$intervention, .data$identified_fraction,
                 fill = .data$highlight)) +
    ggplot2::geom_col() +
    ggplot2::coord_flip() +
    ggplot2::scale_fill_manual(
      values = c(recommended = "#D95F0E", other = "#9db4c8"),
      guide = "none") +
    ggplot2::labs(x = NULL, y = "Identified fraction") +
    ggplot2::theme_bw()
}

.plot_spatial <- function(object) {
  if (nrow(object@spatial) < 1)
    return(ggplot2::ggplot() +
      ggplot2::annotate("text", x = 1, y = 1,
                        label = "No spatial coordinates") +
      ggplot2::theme_void())
  wcols <- paste0("sharp_width_", object@fates)
  width <- apply(as.matrix(object@sharp[, wcols, drop = FALSE]), 1, max)
  d <- data.frame(x = object@spatial[, 1], y = object@spatial[, 2],
                  width = width)
  ggplot2::ggplot(d, ggplot2::aes(.data$x, .data$y, colour = .data$width)) +
    ggplot2::geom_point(size = 2.5) +
    ggplot2::scale_colour_gradient(low = "#2C7FB8", high = "#D95F0E") +
    ggplot2::labs(x = "Spatial x", y = "Spatial y",
                  colour = "Sharp width") +
    ggplot2::theme_bw() + ggplot2::theme(aspect.ratio = 1)
}

#' ggplot2 plots for an IpfaResult
#'
#' @param object An IpfaResult.
#' @param type One of width, interval, coverage, voi, spatial.
#' @param fate Fate used by the interval plot (defaults to the first fate).
#' @param ... Ignored.
#' @return A ggplot object.
#' @importFrom ggplot2 autoplot
#' @export
autoplot.IpfaResult <- function(object,
                                type = c("width", "interval", "coverage",
                                         "voi", "spatial"),
                                fate = NULL, ...) {
  type <- match.arg(type)
  switch(type,
         width = .plot_width(object),
         interval = .plot_interval(object, fate),
         coverage = .plot_coverage(object),
         voi = .plot_voi(object),
         spatial = .plot_spatial(object))
}
