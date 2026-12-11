# =============================================================================
# 34_make_wp6_figure.R
# WP6 algorithmic contributions figure: (A) constrained maximum-entropy
# allocation vs unconstrained softmax, (B) ICP structural do-counterfactual ACE,
# (C) split-conformal coverage against the nominal target, (D) integrated-gradient
# attribution heatmap from the differentiable surrogate.
# Output: figures/Figure8_WP6_algorithms.pdf / .png
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(readr); library(patchwork); library(tidyr)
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
COL  <- c(cupro = "#D95F0E", disulf = "#88419D", ferro = "#2C7FB8")

theme_pub <- function(...) {
  theme_classic(base_size = 10, base_family = "sans") +
    theme(plot.title = element_text(face = "bold", size = 10),
          axis.text = element_text(colour = "#222222"), ...)
}

# ---- Panel A: constrained vs unconstrained allocation ----
alloc <- read_csv(file.path(ROOT, "results/wp6_A_allocation_comparison.csv"),
                  show_col_types = FALSE) %>%
  select(cohort, death_mode, mean_P_unconstrained, mean_P_constrained,
         pct_gated_infeasible) %>%
  pivot_longer(starts_with("mean_P_"), names_to = "allocation",
               names_prefix = "mean_P_", values_to = "mean_P")

pA <- ggplot(alloc, aes(death_mode, mean_P, fill = allocation)) +
  geom_col(position = position_dodge(0.8), width = 0.72) +
  facet_wrap(~ cohort) +
  scale_fill_manual(values = c(unconstrained = "#BDBDBD",
                               constrained = "#2C7FB8")) +
  labs(x = NULL, y = "mean choice probability", fill = NULL,
       title = "Constrained allocation enforces biochemical feasibility") +
  theme_pub(axis.text.x = element_text(size = 8.5),
            legend.position = "top", legend.key.size = unit(0.35, "cm"))

# ---- Panel B: ICP structural counterfactual ----
scf <- read_csv(file.path(ROOT, "results/wp6_B_structural_counterfactual.csv"),
                show_col_types = FALSE)
pB <- ggplot(scf, aes(do_value, ace)) +
  geom_line(colour = "#D95F0E", linewidth = 0.7) +
  geom_point(colour = "#D95F0E", size = 1.2) +
  geom_hline(yintercept = 0, colour = "#555555", linewidth = 0.3) +
  labs(x = "do(FR), standardised units", y = "ACE on cupro liability",
       title = "Stable FR predictor: monotonic do-intervention effect") +
  theme_pub()

# ---- Panel C: conformal coverage ----
cc <- read_csv(file.path(ROOT, "results/wp6_C_conformal_coverage.csv"),
               show_col_types = FALSE)
pC <- ggplot(cc, aes(target_coverage, empirical_coverage, colour = method)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "#777777") +
  geom_line(linewidth = 0.5) + geom_point(size = 1.3) +
  facet_wrap(~ cohort) +
  scale_colour_manual(values = c(naive = "#2C7FB8", aps = "#41B6C4")) +
  coord_cartesian(xlim = c(0.75, 1), ylim = c(0.75, 1)) +
  labs(x = "target coverage (1 - alpha)", y = "empirical coverage", colour = NULL,
       title = "Conformal sets meet the coverage target") +
  theme_pub(legend.position = "top", legend.key.size = unit(0.35, "cm"))

# ---- Panel D: integrated gradients heatmap ----
ig <- read_csv(file.path(ROOT, "results/wp6_D_integrated_gradients.csv"),
               show_col_types = FALSE) %>%
  pivot_longer(starts_with("IG_"), names_to = "mode", names_prefix = "IG_",
               values_to = "IG")

pD <- ggplot(ig, aes(mode, feature, fill = IG)) +
  geom_tile(colour = "white", linewidth = 0.6) +
  facet_wrap(~ cohort, scales = "free_y") +
  scale_fill_gradient2(low = "#2C7FB8", mid = "white", high = "#D95F0E",
                       midpoint = 0) +
  labs(x = NULL, y = NULL, fill = "IG",
       title = "Differentiable surrogate: gradient attribution") +
  theme_pub(axis.text.x = element_text(size = 8.5),
            axis.text.y = element_text(size = 7.5),
            legend.key.size = unit(0.4, "cm"))

# ---- assemble 2 x 2 ----
fig8 <- pA + pB + pC + pD +
  plot_layout(nrow = 2, ncol = 2) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 12))

ggsave(file.path(FIG, "Figure8_WP6_algorithms.pdf"), fig8,
       width = 11, height = 9, device = cairo_pdf)
ggsave(file.path(FIG, "Figure8_WP6_algorithms.png"), fig8,
       width = 11, height = 9, dpi = 300)
message("WP6 algorithm figure written to: ", FIG)
