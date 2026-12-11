# Figure10: WP8 negative controls, benchmark, perturbation and MR
suppressMessages({library(ggplot2); library(tidyr); library(dplyr)})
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
res <- file.path(ROOT, "results")
fig <- file.path(ROOT, "figures")
th <- theme_bw(base_size = 11, base_family = "sans") +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", size = 11))

# Panel A: null distributions with the observed FR-cupro rho
nd <- read.csv(file.path(res, "wp8_null_distributions.csv"))
nc <- read.csv(file.path(res, "wp8_negative_control.csv"))
real <- nc$real_rho[1]
ndl <- pivot_longer(nd, everything(), names_to = "null", values_to = "rho")
pa <- ggplot(ndl, aes(rho, fill = null)) +
  geom_histogram(bins = 40, alpha = 0.7, position = "identity", color = NA) +
  geom_vline(xintercept = real, linewidth = 0.8, linetype = "dashed") +
  annotate("text", x = real, y = Inf, label = sprintf("observed rho=%.3f", real),
           hjust = 1.1, vjust = 1.5, size = 3.2) +
  scale_fill_manual(values = c("#4C78A8", "#F58518"),
                    labels = c("random set vs FR", "two random sets")) +
  labs(title = "A. Size-matched random gene-set null", x = "Spearman rho",
       y = "count (500 sets)", fill = NULL) + th

# Panel B: method benchmark entropy and cupro dominance
mb <- read.csv(file.path(res, "wp8_method_benchmark.csv"))
mbl <- mb %>% select(method, mean_choice_entropy, pct_cupro_dominant) %>%
  pivot_longer(-method, names_to = "metric", values_to = "value") %>%
  filter(!is.na(value))
mbl$metric <- recode(mbl$metric, mean_choice_entropy = "mean choice entropy",
                     pct_cupro_dominant = "fraction cupro dominant")
pb <- ggplot(mbl, aes(method, value, fill = metric)) +
  geom_col(position = position_dodge(0.8), width = 0.7) +
  scale_fill_manual(values = c("#54A24B", "#B279A2")) +
  coord_flip() + labs(title = "B. Decision method benchmark", x = NULL,
                      y = "value", fill = NULL) + th

# Panel C: FDX1 perturbation key gene deltas
kg <- read.csv(file.path(res, "wp8_fdx1_key_genes.csv"))
kg <- kg %>% arrange(delta) %>% mutate(gene = factor(gene, levels = gene))
pc <- ggplot(kg, aes(gene, delta, fill = delta < 0)) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = 0, linewidth = 0.4) +
  scale_fill_manual(values = c("#E45756", "#4C78A8")) +
  coord_flip() +
  labs(title = "C. FDX1 knockdown: key gene log2 deltas",
       x = NULL, y = "delta (SH3 - NC)") +
  th + theme(legend.position = "none")

# Panel D: MR synthetic estimates vs true effect
mr <- read.csv(file.path(res, "wp8_mr_synthetic_estimates.csv"))
mr <- mr %>% filter(method != "MR-Egger intercept")
pd <- ggplot(mr, aes(beta, method)) +
  geom_col(width = 0.6, fill = "#72B7B2") +
  geom_vline(xintercept = 0.5, linetype = "dashed", linewidth = 0.7) +
  annotate("text", x = 0.49, y = 0.4, label = "true effect 0.5",
           hjust = 1.05, size = 3.2) +
  xlim(0, 0.55) +
  labs(title = "D. MR engine validation (synthetic instrument)",
       x = "causal estimate", y = NULL) + th

p <- cowplot::plot_grid(pa, pb, pc, pd, nrow = 2, ncol = 2,
                        rel_heights = c(1, 1))
ggsave(file.path(fig, "Figure10_WP8_validation.pdf"), p, width = 11,
       height = 8.5, device = cairo_pdf)
ggsave(file.path(fig, "Figure10_WP8_validation.png"), p, width = 11,
       height = 8.5, dpi = 300)
cat("Figure10 written\n")
