# =============================================================================
# 23_make_wp3_figures.R
# Publication-style vector figure for WP3 spatial layer: spatial maps of the
# cuproptosis score (human TLE Visium and rat SE Visium), Moran's I spatial
# autocorrelation, and the honest cross-level comparison of spot-level FR-cupro
# correlation (human positive, rat negative due to mixed-cell composition).
# Output: figures/Figure5_WP3_spatial.pdf / .png
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr)
  library(patchwork); library(readr)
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
RES  <- file.path(ROOT, "results")
PROC <- file.path(ROOT, "data/processed")
FIG  <- file.path(ROOT, "figures")

theme_pub <- function(...) {
  theme_classic(base_size = 11, base_family = "sans") +
    theme(plot.title = element_text(face = "bold", size = 10.5),
          axis.text = element_text(colour = "#222222"),
          axis.title = element_text(size = 10),
          panel.grid.major = element_line(colour = "#EEEEEE", linewidth = 0.3), ...)
}

spots <- read_csv(file.path(PROC, "spatial_per_spot.csv"), show_col_types = FALSE)

spatial_map <- function(sample_id, title) {
  df <- filter(spots, sample == sample_id)
  rng <- range(df$cuproptosis_score)
  ggplot(df, aes(x = x, y = y, colour = cuproptosis_score)) +
    geom_point(size = 1.1) +
    scale_y_reverse() +
    coord_fixed() +
    scale_colour_gradient(low = "#ECECEC", high = "#E64B35", limits = rng) +
    labs(title = title, x = NULL, y = NULL, colour = "cuproptosis") +
    theme_pub(legend.position = "bottom",
              legend.key.width = unit(0.9, "cm"), legend.key.height = unit(0.25, "cm")) +
    theme(axis.text = element_blank(), axis.ticks = element_blank())
}

pA <- spatial_map("GSM8778056", "human control (A18-43)")
pB <- spatial_map("GSM8778057", "human MTLE-HS (276A)")
pC <- spatial_map("GSM9078930", "rat Stage5 SE")
pD <- spatial_map("GSM9078934", "rat Stage5 CTRL")

# Moran's I: median across sections per score
moran <- read_csv(file.path(RES, "spatial_morans_I.csv"), show_col_types = FALSE) %>%
  group_by(score) %>% summarise(I = median(moran_I), .groups = "drop") %>%
  mutate(score = factor(score, levels = score))
pE <- ggplot(moran, aes(x = I, y = score, fill = score)) +
  geom_col(width = 0.65) +
  geom_text(aes(label = sprintf("%.2f", I)), hjust = -0.1, size = 3.2) +
  scale_fill_brewer(palette = "Set2", guide = "none") +
  scale_x_continuous(limits = c(0, 0.55)) +
  labs(x = "median Moran's I across sections", y = NULL,
       title = "Scores are spatially structured") +
  theme_pub()

# spot-level FR-cupro correlation by species (both death modes)
tr <- read_csv(file.path(RES, "spatial_tradeoff.csv"), show_col_types = FALSE) %>%
  group_by(species, death) %>% summarise(rho = median(spearman_rho), .groups = "drop")
pF <- ggplot(tr, aes(x = rho, y = species, fill = death)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#666666") +
  geom_col(position = position_dodge(0.7), width = 0.6) +
  geom_text(aes(label = sprintf("%.2f", rho)),
            position = position_dodge(0.7), hjust = 0.5, vjust = -0.4, size = 3) +
  scale_fill_manual(values = c(cuproptosis = "#E64B35", disulfidptosis = "#4DBBD5")) +
  scale_x_continuous(limits = c(-0.2, 0.35)) +
  labs(x = "spot-level Spearman with FR (median per section)", y = NULL,
       fill = NULL,
       title = "Mixed spots: sign differs by platform (within-cell sign is +)") +
  theme_pub(legend.position = "bottom")

fig5 <- (pA | pB) / (pC | pD) / (pE | pF) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 13))

ggsave(file.path(FIG, "Figure5_WP3_spatial.pdf"), fig5,
       width = 12, height = 13, device = cairo_pdf)
ggsave(file.path(FIG, "Figure5_WP3_spatial.png"), fig5,
       width = 12, height = 13, dpi = 300)
message("WP3 figure written to: ", FIG)
