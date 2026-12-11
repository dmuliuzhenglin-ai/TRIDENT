# =============================================================================
# 10_make_wp2_figures.R
# Publication-style vector figure for WP2 (death-mode metabolic coupling +
# ferroptosis-resistance trade-off).
# Output: figures/Figure3_WP2_tradeoff.pdf / .png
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

COL_AD <- "#E64B35"; COL_CT <- "#4DBBD5"

theme_pub <- function(...) {
  theme_classic(base_size = 11, base_family = "sans") +
    theme(plot.title = element_text(face = "bold", size = 11),
          axis.text = element_text(colour = "#222222"),
          axis.title = element_text(size = 10),
          panel.grid.major = element_line(colour = "#EEEEEE", linewidth = 0.3),
          ...)
}

score_lab <- c(cuproptosis_score = "cuproptosis",
               disulfidptosis_score = "disulfidptosis",
               FR_score = "FR")

# ----------------------------------------------------------------------------
# Panel A: coupling heatmap (prior-specified modules + metabolites)
# ----------------------------------------------------------------------------
keep_modules <- c("M_1", "M_2", "M_33", "M_5", "M_9", "M_10", "M_17", "M_26", "M_30")
keep_mets <- c("G6P", "Glucose", "Cysteine", "G3P", "Succinyl-CoA",
               "2OG", "Glutamine", "Glutathione", "Pyruvate")

mod_cor <- read_csv(file.path(RES, "WP2_score_module_correlation.csv"),
                    show_col_types = FALSE) %>%
  filter(module %in% keep_modules) %>%
  mutate(target = paste0(module, " (flux)"))
met_cor <- read_csv(file.path(RES, "WP2_score_balance_correlation.csv"),
                    show_col_types = FALSE) %>%
  filter(metabolite %in% keep_mets) %>%
  mutate(target = paste0(metabolite, " (balance)"))

heat <- bind_rows(mod_cor %>% select(score, target, spearman_rho, fdr),
                  met_cor %>% select(score, target, spearman_rho, fdr)) %>%
  mutate(score = factor(score_lab[score], levels = c("cuproptosis", "disulfidptosis", "FR")),
         target = factor(target, levels = rev(unique(target))),
         sig = ifelse(fdr < 0.05, "FDR<0.05", "ns"))

pA <- ggplot(heat, aes(x = score, y = target, fill = spearman_rho)) +
  geom_tile(colour = "white", linewidth = 0.6, width = 0.9, height = 0.9) +
  geom_text(aes(label = ifelse(sig == "FDR<0.05", "*", ""),
                colour = sig), size = 5, vjust = 0.7) +
  scale_fill_gradient2(low = "#3B82B0", mid = "white", high = "#E64B35",
                       midpoint = 0, limits = c(-0.3, 0.3), oob = scales::squish) +
  scale_colour_manual(values = c(`FDR<0.05` = "#111111", ns = "white"),
                      guide = "none") +
  labs(x = NULL, y = NULL, fill = "Spearman rho",
       title = "Death scores coupled to scFEA metabolism") +
  theme_pub(legend.position = "right", axis.text.y = element_text(size = 8.5))

# ----------------------------------------------------------------------------
# Panels B & C: FR vs each death score (scatter + smooth)
# ----------------------------------------------------------------------------
dm <- read_csv(file.path(PROC, "microglia_death_metadata.csv"),
               show_col_types = FALSE) %>%
  mutate(condition = ifelse(condition == "AD", "AD", "control"))

scatter <- function(ycol, title, rho_txt) {
  ggplot(dm, aes(x = FR_score, y = .data[[ycol]], colour = condition)) +
    geom_point(size = 1.1, alpha = 0.7) +
    geom_smooth(method = "lm", se = TRUE, linewidth = 0.7, colour = "#333333") +
    scale_colour_manual(values = c(AD = COL_AD, control = COL_CT)) +
    annotate("text", x = -Inf, y = Inf, hjust = -0.1, vjust = 1.5,
             label = rho_txt, size = 3.4) +
    labs(x = "ferroptosis resistance score", y = title, title = title) +
    theme_pub(legend.position = "right")
}
pB <- scatter("cuproptosis_score", "cuproptosis score", "rho=0.178, p=0.0002")
pC <- scatter("disulfidptosis_score", "disulfidptosis score", "rho=0.079, p=0.093 (ns)")

# ----------------------------------------------------------------------------
# Panel D: median-split odds ratio with 95% CI
# ----------------------------------------------------------------------------
or_rows <- list()
for (death in c("cuproptosis_score", "disulfidptosis_score")) {
  fr_hi <- dm$FR_score >= median(dm$FR_score)
  t_hi <- dm[[death]] >= median(dm[[death]])
  a <- sum(fr_hi & t_hi); b <- sum(fr_hi & !t_hi)
  c <- sum(!fr_hi & t_hi); d <- sum(!fr_hi & !t_hi)
  log_or <- log((a * d) / (b * c))
  se <- sqrt(1/a + 1/b + 1/c + 1/d)
  or_rows[[length(or_rows) + 1]] <- data.frame(
    death = sub("_score", "", death), OR = exp(log_or),
    lo = exp(log_or - 1.96 * se), hi = exp(log_or + 1.96 * se))
}
or_tbl <- bind_rows(or_rows) %>%
  mutate(death = factor(death, levels = c("cuproptosis", "disulfidptosis")))

pD <- ggplot(or_tbl, aes(x = OR, y = death)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "#666666") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.15, linewidth = 0.5) +
  geom_point(size = 3, colour = COL_AD) +
  geom_text(aes(label = sprintf("OR=%.2f", OR)), hjust = -0.2, size = 3.5) +
  scale_x_continuous(limits = c(0.5, 2.7)) +
  labs(x = "odds ratio for high death susceptibility given high FR", y = NULL,
       title = "Enrichment of high death susceptibility in high-FR cells") +
  theme_pub()

fig3 <- pA + pB + pC + pD +
  plot_layout(ncol = 2, nrow = 3,
              design = "AB\nAC\nDD", widths = c(1.1, 1)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 13))

ggsave(file.path(FIG, "Figure3_WP2_tradeoff.pdf"), fig3,
       width = 13.5, height = 9.5, device = cairo_pdf)
ggsave(file.path(FIG, "Figure3_WP2_tradeoff.png"), fig3,
       width = 13.5, height = 9.5, dpi = 300)

message("WP2 figure written to: ", FIG)
