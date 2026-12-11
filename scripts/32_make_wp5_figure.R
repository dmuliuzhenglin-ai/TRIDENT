# =============================================================================
# 32_make_wp5_figure.R
# WP5 innovation figure: seven panels covering (A) decision-model validation,
# (B) in-silico interventions, (C) causal DAG consistency, (D) pseudotime
# death-probability curves, (E) cross-cell-type generalizability, (F) SHAP
# global drivers, and (G) proteomics core-protein direction.
# Output: figures/Figure7_WP5_innovation.pdf / .png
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
  theme_classic(base_size = 10.5, base_family = "sans") +
    theme(plot.title = element_text(face = "bold", size = 10.5),
          axis.text = element_text(colour = "#222222"), ...)
}

# ---- Panel A: decision-model validation ----
val <- read_csv(file.path(ROOT, "results/decision_model_validation.csv"),
                show_col_types = FALSE)
liab <- val %>% filter(liability %in% c("cupro", "disulf", "ferro"))
pA <- ggplot(liab, aes(liability, spearman_vs_signature, fill = model)) +
  geom_col(position = position_dodge(0.8), width = 0.7) +
  geom_hline(yintercept = 0, colour = "#555555", linewidth = 0.3) +
  scale_fill_manual(values = c(human = "#7FCDBB", mouse = "#2C7FB8")) +
  coord_cartesian(ylim = c(-1, 1)) +
  labs(x = NULL, y = "Spearman vs signature", fill = NULL,
       title = "Decision liabilities recover known signatures") +
  theme_pub(axis.text.x = element_text(size = 9), legend.position = c(0.8, 0.2))

# ---- Panel B: in-silico interventions ----
intv <- read_csv(file.path(ROOT, "results/insilico_intervention_effects.csv"),
                 show_col_types = FALSE) %>%
  filter(death %in% c("cupro", "disulf", "ferro"), intervention != "baseline")
pB <- ggplot(intv, aes(intervention, delta_P, fill = death)) +
  geom_col(position = position_dodge(0.8), width = 0.75) +
  geom_hline(yintercept = 0, colour = "#333333", linewidth = 0.35) +
  scale_fill_manual(values = COL) +
  labs(x = NULL, y = "delta probability vs baseline", fill = NULL,
       title = "Counterfactual interventions re-route death choice") +
  theme_pub(axis.text.x = element_text(angle = 25, hjust = 1, size = 8),
            legend.position = "top", legend.key.size = unit(0.35, "cm"))

# ---- Panel C: causal DAG consistency ----
dag <- read_csv(file.path(ROOT, "results/causal_dag_consistency.csv"),
                show_col_types = FALSE) %>%
  mutate(label = ifelse(is.na(weight), FR_cupro_orientation,
                        paste0(FR_cupro_orientation, " (w=", round(weight, 2), ")")))
pC <- ggplot(dag, aes(method, cohort, fill = FR_cupro_orientation)) +
  geom_tile(colour = "white", linewidth = 1, height = 0.85, width = 0.9) +
  geom_text(aes(label = label), size = 2.7) +
  scale_fill_manual(values = c("cupro->FR" = "#FDD0A2", "FR->cupro" = "#F4B183",
                               "no direct edge" = "#E0E0E0")) +
  labs(x = NULL, y = NULL, fill = "FR-cupro direction",
       title = "FR-cupro edge robust; direction not identifiable") +
  theme_pub(axis.text.x = element_text(size = 9), legend.position = "bottom",
            legend.key.size = unit(0.35, "cm"))

# ---- Panel D: pseudotime curves ----
pt <- read_csv(file.path(ROOT, "results/trajectory_binned_curves.csv"),
               show_col_types = FALSE) %>%
  select(cohort, bin, pseudotime, P_cupro, P_ferro, P_disulf) %>%
  pivot_longer(starts_with("P_"), names_to = "death", values_to = "P",
               names_prefix = "P_")
pD <- ggplot(pt, aes(pseudotime, P, colour = death)) +
  geom_line(linewidth = 0.7) + geom_point(size = 0.9) +
  facet_wrap(~ cohort, scales = "free_x") +
  scale_colour_manual(values = COL) +
  labs(x = "pseudotime", y = "death probability", colour = NULL,
       title = "Death probabilities along cell trajectories") +
  theme_pub(legend.position = "top", legend.key.size = unit(0.35, "cm"))

# ---- Panel E: generalizability ----
gen <- read_csv(file.path(ROOT, "results/generalizability_by_celltype.csv"),
                show_col_types = FALSE) %>%
  mutate(sig = FDR < 0.05,
         label = paste(ifelse(grepl("human|GSE138852", cohort), "H", "M"),
                       celltype, sep = ":")) %>%
  arrange(rho_FR_cupro) %>%
  mutate(label = factor(label, levels = unique(label)))
pE <- ggplot(gen, aes(rho_FR_cupro, label, fill = sig)) +
  geom_col(width = 0.75) +
  geom_vline(xintercept = 0, colour = "#333333", linewidth = 0.35) +
  scale_fill_manual(values = c("TRUE" = "#2C7FB8", "FALSE" = "#BDBDBD"),
                    labels = c("not FDR", "FDR<0.05")) +
  labs(x = "within-cell-type Spearman (FR vs cupro)", y = NULL, fill = NULL,
       title = "FR-cupro coupling generalises across 23 cell types") +
  theme_pub(axis.text.y = element_text(size = 7.5),
            legend.position = c(0.85, 0.15), legend.key.size = unit(0.35, "cm"))

# ---- Panel F: SHAP global importance ----
shap <- read_csv(file.path(ROOT, "results/shap_global_importance.csv"),
                 show_col_types = FALSE) %>%
  group_by(feature) %>%
  summarise(total = sum(mean_abs_shap), rank = first(overall_feature_rank),
            .groups = "drop") %>%
  arrange(rank) %>% slice_head(n = 15) %>%
  mutate(feature = factor(feature, levels = rev(feature)))
pF <- ggplot(shap, aes(total, feature)) +
  geom_col(fill = "#41B6C4", width = 0.75) +
  labs(x = "sum |SHAP| across classes", y = NULL,
       title = "XGBoost/SHAP drivers of death mode") +
  theme_pub(axis.text.y = element_text(size = 8))

# ---- Panel G: proteomics ----
prot <- read_csv(file.path(ROOT, "results/proteomics_PXD064519_core.csv"),
                 show_col_types = FALSE) %>%
  filter(detected == TRUE) %>%
  mutate(sig = ifelse(is.na(p_S_vs_C), FALSE, p_S_vs_C < 0.05),
         gene = factor(gene, levels = gene[order(log2diff_S_vs_C)]))
pG <- ggplot(prot, aes(log2diff_S_vs_C, gene, fill = sig)) +
  geom_col(width = 0.75) +
  geom_vline(xintercept = 0, colour = "#333333", linewidth = 0.35) +
  scale_fill_manual(values = c("TRUE" = "#D95F0E", "FALSE" = "#BDBDBD"),
                    labels = c("ns", "p<0.05")) +
  labs(x = "log2 fold change (sclerotic vs control)", y = NULL, fill = NULL,
       title = "Bulk proteomics: TCA/mitochondrial proteins (composition effect)") +
  theme_pub(axis.text.y = element_text(size = 8),
            legend.position = c(0.85, 0.15), legend.key.size = unit(0.35, "cm"))

# ---- assemble ----
design <- "
AB
CD
EF
GG
"
fig7 <- pA + pB + pC + pD + pE + pF + pG +
  plot_layout(design = design, heights = c(1, 1, 1.15, 1)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 12))

ggsave(file.path(FIG, "Figure7_WP5_innovation.pdf"), fig7,
       width = 13, height = 17, device = cairo_pdf)
ggsave(file.path(FIG, "Figure7_WP5_innovation.png"), fig7,
       width = 13, height = 17, dpi = 300)
message("WP5 innovation figure written to: ", FIG)
