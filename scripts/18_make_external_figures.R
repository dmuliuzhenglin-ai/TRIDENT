# =============================================================================
# 18_make_external_figures.R
# Publication-style vector figure for the external validation (GSE162610 mouse
# SCI microglia) and the cross-dataset reproducibility of the FR->cuproptosis
# trade-off.
# Output: figures/Figure4_external_validation.pdf / .png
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

COL_HUM <- "#3B82B0"; COL_MUS <- "#E64B35"
COL_INJ <- "#E64B35"; COL_UNI <- "#4DBBD5"

theme_pub <- function(...) {
  theme_classic(base_size = 11, base_family = "sans") +
    theme(plot.title = element_text(face = "bold", size = 11),
          axis.text = element_text(colour = "#222222"),
          axis.title = element_text(size = 10),
          panel.grid.major = element_line(colour = "#EEEEEE", linewidth = 0.3),
          ...)
}

ext <- read_csv(file.path(PROC, "external_microglia_metadata.csv"),
                 show_col_types = FALSE) %>%
  mutate(stratum = ifelse(is_injured == 1, "injured", "uninjured"))

# ----------------------------------------------------------------------------
# Panels A & B: FR vs death score in 19,817 mouse microglia (low-alpha cloud +
# linear fit); low alpha conveys density without overplotting.
# ----------------------------------------------------------------------------
cloud <- function(ycol, title, rho_txt) {
  ggplot(ext, aes(x = FR_score, y = .data[[ycol]])) +
    geom_point(aes(colour = stratum), size = 0.6, alpha = 0.12) +
    geom_smooth(method = "lm", se = TRUE, linewidth = 0.8, colour = "#222222") +
    scale_colour_manual(values = c(injured = COL_INJ, uninjured = COL_UNI)) +
    annotate("text", x = -Inf, y = Inf, hjust = -0.1, vjust = 1.6,
             label = rho_txt, size = 3.4) +
    labs(x = "ferroptosis resistance score", y = title, title = title,
         colour = NULL) +
    theme_pub(legend.position = c(0.85, 0.15))
}
pA <- cloud("cuproptosis_score", "cuproptosis score (mouse)",
            "rho=0.180, p<1e-100")
pB <- cloud("disulfidptosis_score", "disulfidptosis score (mouse)",
            "rho=0.077; partial(injury+LDAM)=0.013")

# ----------------------------------------------------------------------------
# Panel C: cross-dataset effect-size reproduction (human GSE138852 vs mouse
# GSE162610), free x-scale so the correlation/regression and OR nulls are both
# shown on their own scale.
# ----------------------------------------------------------------------------
cross <- read_csv(file.path(RES, "cross_dataset_consistency.csv"),
                  show_col_types = FALSE) %>%
  filter(death_mode == "cuproptosis",
         analysis %in% c("marginal Spearman",
                         "standardised regression FR coefficient",
                         "median-split odds ratio")) %>%
  mutate(analysis = recode(analysis,
                           "marginal Spearman" = "Spearman rho (null=0)",
                           "standardised regression FR coefficient" =
                             "std. beta FR (null=0)",
                           "median-split odds ratio" = "odds ratio (null=1)"),
         null = ifelse(grepl("odds", analysis), 1, 0)) %>%
  pivot_longer(c(human_stat, mouse_stat), names_to = "cohort",
               values_to = "value") %>%
  mutate(cohort = recode(cohort, human_stat = "human GSE138852",
                         mouse_stat = "mouse GSE162610"),
         analysis = factor(analysis,
                           levels = c("Spearman rho (null=0)",
                                      "std. beta FR (null=0)",
                                      "odds ratio (null=1)")))

pC <- ggplot(cross, aes(x = value, y = cohort, colour = cohort)) +
  geom_vline(data = distinct(cross, analysis, null),
             aes(xintercept = null), linetype = "dashed", colour = "#777777") +
  geom_point(size = 3) +
  geom_segment(aes(x = null, xend = value, y = cohort, yend = cohort),
               linewidth = 0.5, alpha = 0.6) +
  scale_colour_manual(values = c(`human GSE138852` = COL_HUM,
                                 `mouse GSE162610` = COL_MUS), guide = "none") +
  facet_wrap(~analysis, scales = "free_x", nrow = 1) +
  labs(x = "effect size", y = NULL,
       title = "Cuproptosis trade-off reproduces across cohorts (5/5 directions)") +
  theme_pub(strip.background = element_rect(fill = "#F2F2F2"),
            strip.text = element_text(size = 8.5))

# ----------------------------------------------------------------------------
# Panel D: within-stratum cell-level effects are strong, while the 10-animal
# sample-level effect is null - reported honestly (different level of variation).
# ----------------------------------------------------------------------------
lvl_map <- c("Spearman within Uninjured" = "cell-level\n(within Uninjured)",
             "Spearman within Injured" = "cell-level\n(within Injured)",
             "sample-level Spearman (n=10)" = "sample-level\n(10 animals)")
lvl_order <- c("cell-level\n(within Uninjured)",
               "cell-level\n(within Injured)",
               "sample-level\n(10 animals)")

et <- read_csv(file.path(RES, "external_tradeoff_summary.csv"),
               show_col_types = FALSE) %>%
  filter(death_mode == "cuproptosis",
         analysis %in% names(lvl_map)) %>%
  mutate(level = factor(lvl_map[analysis], levels = lvl_order),
         label = sprintf("rho=%.3f\np=%s", statistic,
                         ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))))

pD <- ggplot(et, aes(x = statistic, y = level, colour = level)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#777777") +
  geom_point(size = 3) +
  geom_text(aes(label = label), hjust = -0.15, size = 3, colour = "#222222") +
  scale_colour_manual(values = c(`cell-level\n(within Uninjured)` = COL_UNI,
                                 `cell-level\n(within Injured)` = COL_INJ,
                                 `sample-level\n(10 animals)` = "#888888"),
                      guide = "none") +
  scale_x_continuous(limits = c(0, 0.45)) +
  labs(x = "Spearman correlation (FR vs cuproptosis)", y = NULL,
       title = "Robust within-cell coupling; no between-animal association") +
  theme_pub()

fig4 <- pA + pB + pC + pD +
  plot_layout(ncol = 2, nrow = 2) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 13))

ggsave(file.path(FIG, "Figure4_external_validation.pdf"), fig4,
       width = 13.5, height = 10, device = cairo_pdf)
ggsave(file.path(FIG, "Figure4_external_validation.png"), fig4,
       width = 13.5, height = 10, dpi = 300)

message("External validation figure written to: ", FIG)
