# =============================================================================
# 06_make_figures.R
# Publication-style multi-panel vector figures for WP1
#   Figure 1: scFEA flux inference (Layer-1 convergence, pathway direction,
#             high-vs-low metabolite balances)
#   Figure 2: measured lipidomics validation (class direction, PUFA vs SFA,
#             Layer-2 alignment)
# Output: figures/Figure1_flux_inference.pdf / .png
#         figures/Figure2_metabolomics_validation.pdf / .png
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
  library(readr)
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
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

# ----------------------------------------------------------------------------
# palette & theme (no purple/indigo; warm = up, cool = down)
# ----------------------------------------------------------------------------
COL_UP   <- "#E64B35"
COL_DOWN <- "#3B82B0"
FILL_HIGH <- "#E64B35"
FILL_LOW  <- "#8FB3C9"
BROAD_PAL <- c(
  glycerophospholipid = "#4DBBD5",
  cardiolipin         = "#E64B35",
  glyceride           = "#00A087",
  sphingolipid        = "#F39B7F",
  sterol              = "#3C5488",
  fatty_acid          = "#B09C4F",
  other               = "#999999"
)

theme_pub <- function(...) {
  theme_classic(base_size = 11, base_family = "sans") +
    theme(
      plot.title = element_text(face = "bold", size = 11),
      axis.text = element_text(colour = "#222222"),
      axis.title = element_text(size = 10),
      panel.grid.major = element_line(colour = "#EEEEEE", linewidth = 0.3),
      ...
    )
}

# =============================================================================
# FIGURE 1
# =============================================================================

# ---- Panel A: Layer-1 convergence (rho distribution) -----------------------
l1 <- read_csv(file.path(RES, "L1_convergence.csv"), show_col_types = FALSE) %>%
  filter(!is.na(spearman_rho))
med_rho <- median(l1$spearman_rho)

pA <- ggplot(l1, aes(x = spearman_rho)) +
  geom_histogram(bins = 30, fill = "#7FA8C9", colour = "white", linewidth = 0.2) +
  geom_vline(xintercept = med_rho, colour = COL_UP, linewidth = 0.8, linetype = "dashed") +
  annotate("text", x = med_rho - 0.02, y = Inf, hjust = 1, vjust = 1.5,
           label = sprintf("median rho = %.3f", med_rho),
           colour = COL_UP, size = 3.4) +
  scale_x_continuous(limits = c(-1, 1)) +
  labs(x = "Spearman rho (gene score vs scFEA flux)",
       y = "number of modules", title = "Layer 1: tool convergence") +
  theme_pub()

# ---- Panel B: pathway-level direction --------------------------------------
pw <- read_csv(file.path(RES, "pathway_summary.csv"), show_col_types = FALSE) %>%
  mutate(
    supermodule_name = factor(supermodule_name,
                              levels = supermodule_name[order(median_smd)]),
    sig = ifelse(n_fdr05 > 0, "has FDR<0.05 module", "not significant")
  )

pB <- ggplot(pw, aes(x = supermodule_name, y = median_smd,
                     fill = pathway_direction, alpha = sig)) +
  geom_col(colour = "white", linewidth = 0.2) +
  geom_hline(yintercept = 0, colour = "#333333", linewidth = 0.4) +
  coord_flip() +
  scale_fill_manual(values = c(up = COL_UP, down = COL_DOWN)) +
  scale_alpha_manual(values = c(`has FDR<0.05 module` = 1, `not significant` = 0.45)) +
  labs(x = NULL, y = "median standardised mean difference (high - low LDAM)",
       title = "Pathway direction (full colour = contains FDR<0.05 module)",
       fill = NULL, alpha = NULL) +
  guides(alpha = "none") +
  theme_pub(legend.position = "right",
            axis.text.y = element_text(size = 8.5))

# ---- Panel C: significant metabolite balances (effect size) ----------------
sig_bal_eff <- read_csv(file.path(RES, "scfea_balance_effects.csv"),
                        show_col_types = FALSE) %>%
  filter(fdr < 0.05) %>%
  mutate(feature = factor(feature, levels = feature[order(smd)]))

pC <- ggplot(sig_bal_eff, aes(x = smd, y = feature, colour = direction)) +
  geom_vline(xintercept = 0, colour = "#333333", linewidth = 0.4) +
  geom_segment(aes(x = 0, xend = smd, y = feature, yend = feature),
               linewidth = 0.5, alpha = 0.6) +
  geom_point(size = 3.2) +
  scale_colour_manual(values = c(up = COL_UP, down = COL_DOWN)) +
  labs(x = "standardised mean difference (high - low LDAM)", y = NULL,
       title = "FDR<0.05 metabolite balances", colour = NULL) +
  theme_pub(legend.position = "right")

fig1 <- pA + pB + pC +
  plot_layout(ncol = 3, widths = c(0.9, 1.5, 1.2)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 13))

ggsave(file.path(FIG, "Figure1_flux_inference.pdf"), fig1,
       width = 13.5, height = 6.6, device = cairo_pdf)
ggsave(file.path(FIG, "Figure1_flux_inference.png"), fig1,
       width = 13.5, height = 6.6, dpi = 300)

# =============================================================================
# FIGURE 2
# =============================================================================

# ---- Panel D: lipid class direction ----------------------------------------
cls <- read_csv(file.path(RES, "MTBLS_lipid_class_effects.csv"),
                show_col_types = FALSE) %>%
  mutate(
    lipid_class = factor(lipid_class,
                         levels = lipid_class[order(median_log2fc)]),
    sig = sign_test_p < 0.05
  )

pD <- ggplot(cls, aes(x = lipid_class, y = median_log2fc, fill = broad_group)) +
  geom_col(colour = "white", linewidth = 0.2, alpha = 0.92) +
  geom_hline(yintercept = 0, colour = "#333333", linewidth = 0.4) +
  geom_text(data = filter(cls, sig), aes(label = "*"),
            hjust = -0.3, size = 4, colour = "#222222") +
  coord_flip() +
  scale_fill_manual(values = BROAD_PAL) +
  labs(x = NULL, y = "median TLE vs control log2 fold change",
       title = "Measured lipid-class direction (* sign test p<0.05)",
       fill = NULL) +
  theme_pub(legend.position = "right", axis.text.y = element_text(size = 8.5))

# ---- Panel E: PUFA vs non-PUFA phospholipids -------------------------------
parsed <- read_csv(file.path(RES, "MTBLS_lipid_features_parsed.csv"),
                   show_col_types = FALSE) %>%
  filter(broad_group == "glycerophospholipid") %>%
  mutate(PUFA = ifelse(is_PUFA, "PUFA (chain >=4 DB)", "non-PUFA"))
pufa_p <- read_csv(file.path(RES, "MTBLS_pufa_contrast.csv"),
                   show_col_types = FALSE) %>%
  pull(mannwhitney_p) %>% `[`(1)

pE <- ggplot(parsed, aes(x = PUFA, y = log2fc, fill = PUFA)) +
  geom_hline(yintercept = 0, colour = "#333333", linewidth = 0.4) +
  geom_boxplot(outlier.size = 0.35, linewidth = 0.35, width = 0.6) +
  scale_fill_manual(values = c(`PUFA (chain >=4 DB)` = "#E6A05A",
                               `non-PUFA` = "#7FA8C9")) +
  annotate("text", x = 1.5, y = Inf, vjust = 1.6,
           label = sprintf("Mann-Whitney p = %.2g", pufa_p), size = 3.4) +
  labs(x = NULL, y = "TLE vs control log2 fold change",
       title = "Peroxidation-prone PUFA phospholipids") +
  theme_pub(legend.position = "none")

# ---- Panel F: Layer-2 alignment ---------------------------------------------
l2 <- read_csv(file.path(RES, "L2_concordance.csv"), show_col_types = FALSE)
align_long <- l2 %>%
  select(pair_id, strength, scfea = scfea_direction, mtbls = mtbls_direction) %>%
  pivot_longer(c(scfea, mtbls), names_to = "source", values_to = "direction") %>%
  mutate(
    pair_id = factor(pair_id, levels = rev(unique(l2$pair_id))),
    source = factor(source, levels = c("scfea", "mtbls"),
                    labels = c("scFEA (high LDAM)", "MTBLS (TLE)")),
    direction = factor(direction,
                       levels = c("up", "down", "PUFA_depleted"))
  )

pF <- ggplot(align_long, aes(x = source, y = pair_id, fill = direction)) +
  geom_tile(colour = "white", linewidth = 0.6, height = 0.85, width = 0.85) +
  scale_fill_manual(values = c(up = COL_UP, down = COL_DOWN,
                               PUFA_depleted = "#C9883B"),
                    labels = c("up", "down", "PUFA depleted"),
                    drop = FALSE) +
  labs(x = NULL, y = "alignment pair",
       title = "Layer 2: 7/7 direction concordance", fill = NULL) +
  theme_pub(legend.position = "right",
            axis.text.x = element_text(angle = 20, hjust = 1))

fig2 <- pD + (pE / pF) +
  plot_layout(ncol = 2, widths = c(1.35, 1)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 13))

ggsave(file.path(FIG, "Figure2_metabolomics_validation.pdf"), fig2,
       width = 13.5, height = 8.2, device = cairo_pdf)
ggsave(file.path(FIG, "Figure2_metabolomics_validation.png"), fig2,
       width = 13.5, height = 8.2, dpi = 300)

message("Figures written to: ", FIG)
