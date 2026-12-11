# =============================================================================
# 38_make_wp7_figure.R
# WP7 robustness, causality and translation figure:
#   (A) mixed-model fixed effects with CI, (B) cell-level vs sample-level effect,
#   (C) TF -> death-program links, (D) significant ligand-receptor interactions,
#   (E) sensitivity across analysis settings, (F) permutation null vs observed.
# Output: figures/Figure9_WP7_robustness.pdf / .png
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(readr); library(patchwork);
  library(tidyr)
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
RES  <- file.path(ROOT, "results")

theme_pub <- function(...) {
  theme_classic(base_size = 9.5, base_family = "sans") +
    theme(plot.title = element_text(face = "bold", size = 9.5),
          axis.text = element_text(colour = "#222222"), ...)
}

# ---- Panel A: LMM forest ----
lmm <- read_csv(file.path(RES, "wp7_lmm_summary.csv"),
                show_col_types = FALSE) %>%
  mutate(label = case_when(
    group == "sample_id" & outcome == "L_cupro" ~ "mouse L_cupro",
    group == "sample_id" & outcome == "P_cupro" ~ "mouse P_cupro",
    TRUE ~ "human L_cupro"),
    label = factor(label, levels = rev(unique(label))))
pA <- ggplot(lmm, aes(beta, label)) +
  geom_vline(xintercept = 0, colour = "#777777", linetype = 2) +
  geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0.15,
                 colour = "#2C7FB8") +
  geom_point(size = 2, colour = "#2C7FB8") +
  labs(x = "standardised FR fixed effect (beta)", y = NULL,
       title = "Mixed model: within-sample FR effect") +
  theme_pub()

# ---- Panel B: cell vs sample ----
sens <- read_csv(file.path(RES, "wp7_sensitivity.csv"), show_col_types = FALSE)
sl   <- read_csv(file.path(RES, "wp7_sample_level.csv"), show_col_types = FALSE)
cell_m <- sens %>% filter(cohort == "mouse", setting == "all") %>%
  slice(1) %>% pull(spearman)
cell_h <- sens %>% filter(cohort == "human", setting == "all") %>%
  pull(spearman)
cmp <- bind_rows(
  data.frame(level = "cell-level", cohort = c("mouse", "human"),
             rho = c(cell_m, cell_h), lo = NA, hi = NA),
  data.frame(level = "sample-level",
             cohort = c("mouse", "human"),
             rho = c(sl$spearman[1], sl$spearman[3]),
             lo = c(sl$boot_ci_low[1], sl$boot_ci_low[3]),
             hi = c(sl$boot_ci_high[1], sl$boot_ci_high[3])))
pB <- ggplot(cmp, aes(rho, level, colour = level)) +
  geom_vline(xintercept = 0, colour = "#777777", linetype = 2) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.15, na.rm = TRUE) +
  geom_point(size = 2) +
  facet_wrap(~ cohort) +
  scale_colour_manual(values = c("cell-level" = "#D95F0E",
                                 "sample-level" = "#2C7FB8")) +
  labs(x = "FR-cupro Spearman", y = NULL, colour = NULL,
       title = "Cell coupling does not imply between-animal association") +
  theme_pub(legend.position = "top", legend.key.size = unit(0.35, "cm"))

# ---- Panel C: TF program links ----
tfl <- read_csv(file.path(RES, "wp7_grn_tf_program_links.csv"),
                show_col_types = FALSE) %>%
  select(tf, program, spearman) %>%
  pivot_wider(names_from = program, values_from = spearman) %>%
  pivot_longer(-tf, names_to = "program", values_to = "rho")
pC <- ggplot(tfl, aes(program, tf, fill = rho)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  scale_fill_gradient2(low = "#2C7FB8", mid = "white", high = "#D95F0E",
                       midpoint = 0, na.value = "#F2F2F2") +
  labs(x = NULL, y = NULL, fill = "rho",
       title = "NFE2L2 anchors FR and cupro programs") +
  theme_pub(axis.text.x = element_text(angle = 30, hjust = 1, size = 8),
            legend.key.size = unit(0.35, "cm"))

# ---- Panel D: top LR ----
lr <- read_csv(file.path(RES, "wp7_lr_communication.csv"),
               show_col_types = FALSE) %>%
  filter(perm_p <= 0.05) %>%
  mutate(lab = paste(ligand, receptor, direction, sep = " | ")) %>%
  arrange(desc(score)) %>% slice_head(n = 12) %>%
  mutate(lab = factor(lab, levels = rev(lab)))
pD <- ggplot(lr, aes(score, lab)) +
  geom_col(fill = "#88419D", width = 0.7) +
  labs(x = "LR product score", y = NULL,
       title = "Microglial communication (top interactions)") +
  theme_pub(axis.text.y = element_text(size = 7.5))

# ---- Panel E: sensitivity ----
se <- sens %>% filter(cohort == "mouse") %>% slice(1:5) %>%
  mutate(setting = factor(setting, levels = setting))
pE <- ggplot(se, aes(spearman, setting)) +
  geom_vline(xintercept = 0, colour = "#777777", linetype = 2) +
  geom_col(fill = "#2C7FB8", width = 0.68) +
  labs(x = "Spearman (L_cupro)", y = NULL,
       title = "Effect stays positive across settings") +
  theme_pub(axis.text.y = element_text(size = 8))

# ---- Panel F: permutation null ----
pn <- read_csv(file.path(RES, "wp7_permutation_null.csv"),
               show_col_types = FALSE)
pnd <- read_csv(file.path(RES, "wp7_permutation_null_distribution.csv"),
                show_col_types = FALSE)
pF <- ggplot(pnd, aes(null_value)) +
  geom_histogram(bins = 30, fill = "#2C7FB8", colour = "white",
                 linewidth = 0.2) +
  geom_vline(xintercept = pn$observed, colour = "#D95F0E", linewidth = 0.9) +
  annotate("text", x = pn$observed, y = Inf,
           label = "observed rho = 0.180, perm p < 0.001",
           hjust = 1.02, vjust = 1.3, size = 2.8, colour = "#D95F0E") +
  labs(x = "within-group permuted Spearman", y = "count",
       title = "Observed coupling exceeds shuffled null") +
  theme_pub()

# ---- assemble 3 x 2 ----
fig9 <- pA + pB + pC + pD + pE + pF +
  plot_layout(nrow = 3, ncol = 2) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 11))

ggsave(file.path(FIG, "Figure9_WP7_robustness.pdf"), fig9,
       width = 11, height = 12, device = cairo_pdf)
ggsave(file.path(FIG, "Figure9_WP7_robustness.png"), fig9,
       width = 11, height = 12, dpi = 300)
message("WP7 figure written to: ", FIG)
