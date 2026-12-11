# =============================================================================
# 25_make_master_figure.R
# WP4 integration figure: (A) auditable evidence matrix across the five
# measurement layers coloured by evidence weight, and (B) the data-grounded
# conceptual model linking LDAM lipid loading -> catabolic turnover ->
# ferroptosis resistance -> cuproptosis susceptibility, with the un-validated
# steps explicitly marked as predictions.
# Output: figures/Figure6_master_integration.pdf / .png
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(readr); library(patchwork)
})

# Portable project root: env LDAM_ROOT, else repo root from this file, else cwd.
.trident_root <- function() {
  r <- Sys.getenv("LDAM_ROOT", unset = "")
  if (nzchar(r) && dir.exists(r))
    return(normalizePath(r, mustWork = FALSE))
  fl <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
  if (length(fl) >= 1L) {
    cand <- normalizePath(file.path(dirname(fl[1]), ".."), mustWork = FALSE)
    if (dir.exists(cand)) return(cand)
  }
  normalizePath(getwd(), mustWork = FALSE)
}
ROOT <- .trident_root()
FIG  <- file.path(ROOT, "figures")

theme_pub <- function(...) {
  theme_classic(base_size = 11, base_family = "sans") +
    theme(plot.title = element_text(face = "bold", size = 11),
          axis.text = element_text(colour = "#222222"), ...)
}

# ---- Panel A: evidence matrix ----
ev <- read_csv(file.path(ROOT, "results/master_evidence.csv"), show_col_types = FALSE) %>%
  mutate(weight = factor(weight, levels = c("high", "medium", "low")),
         y = row_number(),
         short = sub(":.*", "", claim),
         short = ifelse(nchar(short) > 42, paste0(substr(short, 1, 40), ".."), short),
         effect_txt = ifelse(is.na(effect), "", as.character(effect)))

pA <- ggplot(ev, aes(x = layer, y = reorder(short, -y), fill = weight)) +
  geom_tile(colour = "white", linewidth = 0.8, width = 0.95, height = 0.9) +
  geom_text(aes(label = effect_txt), size = 2.5, colour = "#111111") +
  scale_fill_manual(values = c(high = "#2C7FB8", medium = "#7FCDBB", low = "#D9D9D9")) +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL, fill = "evidence\nweight",
       title = "Integrated evidence across measurement layers") +
  theme_pub(axis.text.x = element_text(angle = 30, hjust = 0, size = 8.5),
            axis.text.y = element_text(size = 8.5), legend.position = "bottom")

# ---- Panel B: conceptual model ----
boxes <- data.frame(
  xmin = c(0.2, 2.7, 5.2, 7.7), xmax = c(2.2, 4.7, 7.2, 9.8),
  ymin = 1.4, ymax = 2.9,
  label = c("LDAM\nlipid loading",
            "High catabolic turnover\nBCAA/FA -> TCA",
            "Ferroptosis resistance\nGSH / GPX4",
            "Cuproptosis susceptibility\nFDX1 / DLAT / DLST"),
  fill = c("#F0F0F0", "#D7ECF7", "#FCE4D6", "#F4B183"))
arrows <- data.frame(x = c(2.2, 4.7, 7.2), xend = c(2.7, 5.2, 7.7),
                     y = 2.15, yend = 2.15)

pB <- ggplot() +
  geom_rect(data = boxes, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,
                             fill = fill), colour = "#555555", linewidth = 0.5) +
  scale_fill_identity() +
  geom_text(data = boxes, aes(x = (xmin + xmax) / 2, y = (ymin + ymax) / 2,
                             label = label), size = 3.4) +
  geom_segment(data = arrows, aes(x = x, xend = xend, y = y, yend = yend),
               arrow = arrow(length = unit(0.12, "inches"), type = "closed"),
               linewidth = 0.6, colour = "#333333") +
  annotate("rect", xmin = 0.2, xmax = 9.8, ymin = 0.05, ymax = 1.05,
           fill = "white", colour = "#888888", linetype = "dashed") +
  annotate("text", x = 5, y = 0.55, size = 2.9,
           label = "Testable prediction: copper chelation or FDX1 perturbation\nrescues the high-FR phenotype (experimental validation needed)") +
  annotate("text", x = 5, y = 3.45, size = 3.6, fontface = "bold",
           label = "Metabolism-centred death-susceptibility trade-off in microglia") +
  coord_fixed(ratio = 1, xlim = c(0, 10), ylim = c(0, 3.8)) +
  theme_void()

fig6 <- pA / pB +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 13))

ggsave(file.path(FIG, "Figure6_master_integration.pdf"), fig6,
       width = 12.5, height = 11, device = cairo_pdf)
ggsave(file.path(FIG, "Figure6_master_integration.png"), fig6,
       width = 12.5, height = 11, dpi = 300)
message("Master integration figure written to: ", FIG)
