# Figure12: WP10 three original estimators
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
modes <- c("cupro", "disulf", "ferro")

# Panel A: RS-PIA partial-ID intervals and pignistic point per mode
rs <- read.csv(file.path(res, "wp10_randomset.csv"))
A <- data.frame(mode = factor(modes, levels = modes),
  bel  = sapply(modes, function(m) mean(rs[[paste0("bel_", m)]])),
  plaus= sapply(modes, function(m) mean(rs[[paste0("plaus_", m)]])),
  pign = sapply(modes, function(m) mean(rs[[paste0("pign_", m)]])))
pa <- ggplot(A, aes(pign, mode)) +
  geom_linerange(aes(xmin = bel, xmax = plaus), linewidth = 1.1,
                 color = "#9ECAE1") +
  geom_point(size = 2.6, color = "#2C7FB8") +
  labs(title = "A. Random-set partial-ID (line: bel-plaus; point: pignistic)",
       x = "death-mode probability", y = NULL) + th

# Panel B: structural theta - OLS point CI and partial-ID bounds
st <- read.csv(file.path(res, "wp10_structural.csv"))
st$estimator <- factor(st$estimator, levels = rev(st$estimator))
pb <- ggplot(st, aes(estimate, estimator)) +
  geom_pointrange(aes(xmin = low, xmax = high), color = "#D95F0E",
                  size = 0.6) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.5) +
  labs(title = "B. Structural trade-off theta (point CI vs partial-ID bounds)",
       x = "theta", y = NULL) + th

# Panel C: OT total cost across plans
ot <- read.csv(file.path(res, "wp10_ot_diagnostics.csv"))
pc <- ggplot(ot, aes(plan, total_cost, fill = plan)) +
  geom_col(width = 0.65) +
  scale_fill_brewer(palette = "Set2") +
  coord_flip() +
  labs(title = "C. Stoichiometric OT total cost", x = NULL,
       y = "total transport cost") + th + theme(legend.position = "none")

# Panel D: uncertainty widths (support vs 90% band) and sharp gate
dg <- read.csv(file.path(res, "wp10_randomset_diagnostics.csv"),
               stringsAsFactors = FALSE)
dg$value <- as.numeric(dg$value)
D <- data.frame(metric = c("support width", "90% band width",
                           "sharp gate (%)"),
                value = c(dg$value[dg$check == "mean_support_width"],
                          dg$value[dg$check == "mean_90pct_band_width"],
                          dg$value[dg$check == "pct_sharp_gate"] / 100))
pd <- ggplot(D, aes(metric, value, fill = metric)) +
  geom_col(width = 0.65) +
  scale_fill_manual(values = c("#88419D", "#41B6C4", "#2C7FB8")) +
  scale_y_continuous(labels = scales::percent_format(scale = 100)) +
  labs(title = "D. Gate uncertainty (only 35% of gates are sharp)",
       x = NULL, y = NULL) + th + theme(legend.position = "none")

p <- cowplot::plot_grid(pa, pb, pc, pd, nrow = 2, ncol = 2)
ggsave(file.path(fig, "Figure12_WP10_original_algorithms.pdf"), p,
       width = 11.5, height = 8.8, device = cairo_pdf)
ggsave(file.path(fig, "Figure12_WP10_original_algorithms.png"), p,
       width = 11.5, height = 8.8, dpi = 300)
cat("Figure12 written\n")
