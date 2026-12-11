# Figure11: WP9 learnable model, simulation benchmark, uncertainty, identifiability
suppressMessages({library(ggplot2); library(dplyr)})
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

# Panel A: learned parameters with 95% CI
co <- read.csv(file.path(res, "wp9_learned_coefficients.csv"))
pa <- ggplot(co, aes(estimate, parameter)) +
  geom_pointrange(aes(xmin = ci_low, xmax = ci_high), size = 0.5,
                  color = "#2C7FB8") +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.5) +
  labs(title = "A. Parameters estimated from data (95% CI)",
       x = "estimate", y = NULL) + th

# Panel B: simulation accuracy across separation scenarios
sb <- read.csv(file.path(res, "wp9_simulation_benchmark.csv"))
sep_sc <- sb[grepl("drop0.15", sb$scenario, fixed = TRUE) &
             grepl("imb(1, 1, 1)", sb$scenario, fixed = TRUE), ]
sep_sc$separation <- substring(sep_sc$scenario, 4, 6)
pb <- ggplot(sep_sc, aes(separation, accuracy, fill = method)) +
  geom_col(position = position_dodge(0.8), width = 0.7) +
  scale_fill_brewer(palette = "Set2") +
  labs(title = "B. Accuracy on simulated ground truth", x = "signal separation",
       y = "accuracy", fill = NULL) + th

# Panel C: calibration (ECE) across methods
pc <- ggplot(sep_sc, aes(separation, ece, fill = method)) +
  geom_col(position = position_dodge(0.8), width = 0.7) +
  scale_fill_brewer(palette = "Set2") +
  labs(title = "C. Expected calibration error (lower = better)",
       x = "signal separation", y = "ECE", fill = NULL) + th

# Panel D: decision uncertainty - flip rate by mode
un <- read.csv(file.path(res, "wp9_uncertainty.csv"))
un$mode <- factor(un$mode, labels = c("cupro", "disulf", "ferro"))
flip_agg <- un %>% group_by(mode) %>% summarise(flip_rate = mean(flip_rate))
pd <- ggplot(flip_agg, aes(mode, flip_rate, fill = mode)) +
  geom_col(width = 0.65) +
  scale_fill_manual(values = c("#D95F0E", "#88419D", "#2C7FB8")) +
  labs(title = "D. Monte Carlo decision-flip rate", x = NULL,
       y = "flip rate") + th + theme(legend.position = "none")

p <- cowplot::plot_grid(pa, pb, pc, pd, nrow = 2, ncol = 2)
ggsave(file.path(fig, "Figure11_WP9_methods.pdf"), p, width = 11.5,
       height = 8.8, device = cairo_pdf)
ggsave(file.path(fig, "Figure11_WP9_methods.png"), p, width = 11.5,
       height = 8.8, dpi = 300)
cat("Figure11 written\n")
