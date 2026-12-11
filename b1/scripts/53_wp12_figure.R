# WP12 authenticated real two-sample MR - four-panel figure (base R)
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
d <- file.path(ROOT, "results/wp12_figdata")
fig_pdf <- file.path(ROOT, "figures/Figure14_WP12_authenticated_MR.pdf")
fig_png <- file.path(ROOT, "figures/Figure14_WP12_authenticated_MR.png")

forest <- read.csv(file.path(d, "forest.csv"), stringsAsFactors = FALSE)
pts    <- read.csv(file.path(d, "scatter_points.csv"), stringsAsFactors = FALSE)
fits   <- read.csv(file.path(d, "scatter_fits.csv"), stringsAsFactors = FALSE)
coloc  <- read.csv(file.path(d, "coloc.csv"), stringsAsFactors = FALSE)
loo    <- read.csv(file.path(d, "loo.csv"), stringsAsFactors = FALSE)
looref <- read.csv(file.path(d, "loo_ref.csv"), stringsAsFactors = FALSE)

esh <- c("ieu-a-1049"="Iron", "ieu-a-1050"="Ferritin", "ieu-a-1051"="Tf sat",
         "ieu-a-1052"="Transferrin", "ieu-a-1073"="Copper",
         "ieu-b-5115"="Ferritin(large)")
osh <- c("ieu-b-8"="Epilepsy", "ieu-b-9"="Generalized", "ieu-b-10"="Focal",
         "ebi-a-GCST90018840"="Epilepsy EUR", "ebi-a-GCST90018620"="Epilepsy EAS",
         "finn-b-G6_EPLEPSY"="Epilepsy Finn", "finn-b-G6_STATUSEPI"="Status epi")
ccol <- c("ILAE"="#1f77b4", "Sakaue"="#d62728", "FinnGen"="#2ca02c")

make_figure <- function() {
  layout(matrix(c(1,1,2,3,4,4), nrow = 3, byrow = TRUE),
         heights = c(1.15, 1, 1), widths = c(1,1,1))

  # Panel A: forest
  f <- forest[order(forest$exposure_id, forest$outcome_id), ]
  f$lab <- paste0(esh[f$exposure_id], " -> ", osh[f$outcome_id], " (n=", f$n_snp, ")")
  n <- nrow(f); y <- n:1
  par(mar = c(4, 11, 3, 1))
  xlim <- range(c(f$ci_low, f$ci_high)) * 1.05
  plot(NA, xlim = xlim, ylim = c(0.5, n + 0.5), yaxt = "n",
       xlab = "MR effect per 1-SD higher exposure (log-odds scale)", ylab = "",
       main = "A. Two-sample MR estimates (real server-side LD clumping)")
  abline(v = 0, lty = 2, col = "grey40")
  segments(f$ci_low, y, f$ci_high, y, col = ccol[f$cohort], lwd = 1.6)
  points(f$beta, y, pch = ifelse(f$p < 0.05, 18, 16),
         cex = ifelse(f$p < 0.05, 1.5, 1.1), col = ccol[f$cohort])
  axis(2, y, f$lab, las = 1, cex.axis = 0.62, tick = FALSE)
  legend("bottomright", names(ccol), col = ccol, pch = 16, bty = "n", cex = 0.75,
         title = "Outcome cohort")
  mtext("diamond = nominal p<0.05 (none survive Bonferroni alpha=0.002)",
        side = 3, line = 0.2, cex = 0.65, adj = 1)

  # Panel B: scatter
  par(mar = c(4.5, 4.5, 3, 1))
  xr <- range(c(pts$beta.exposure - pts$se.exposure, pts$beta.exposure + pts$se.exposure))
  yr <- range(c(pts$beta.outcome - pts$se.outcome, pts$beta.outcome + pts$se.outcome))
  plot(pts$beta.exposure, pts$beta.outcome, xlim = xr, ylim = yr, pch = 16,
       col = adjustcolor("#333333", 0.6), cex = 0.8,
       xlab = "SNP effect on ferritin (bx, SD)", ylab = "SNP effect on epilepsy (by)",
       main = paste0("B. Ferritin(large) -> epilepsy EUR (n=", fits$n, ", null)"))
  arrows(pts$beta.exposure, pts$beta.outcome - pts$se.outcome,
         pts$beta.exposure, pts$beta.outcome + pts$se.outcome,
         length = 0.02, col = adjustcolor("black", 0.35), angle = 90)
  arrows(pts$beta.exposure - pts$se.exposure, pts$beta.outcome,
         pts$beta.exposure + pts$se.exposure, pts$beta.outcome,
         length = 0.02, col = adjustcolor("black", 0.35), angle = 90)
  abline(a = 0, b = fits$ivw, col = "#1f77b4", lwd = 2)
  abline(a = 0, b = fits$wm, col = "#ff7f0e", lwd = 2, lty = 2)
  abline(a = fits$egger_intercept, b = fits$egger_slope, col = "#9467bd", lwd = 2, lty = 3)
  legend("topleft", c("IVW", "Weighted median", "MR-Egger"),
         col = c("#1f77b4", "#ff7f0e", "#9467bd"), lwd = 2,
         lty = c(1, 2, 3), bty = "n", cex = 0.7)

  # Panel C: PP.H4 heatmap
  exu <- sort(unique(coloc$exposure_id)); ouu <- sort(unique(coloc$outcome_id))
  M <- matrix(NA, length(exu), length(ouu), dimnames = list(esh[exu], osh[ouu]))
  for (i in seq_len(nrow(coloc))) M[esh[coloc$exposure_id[i]], osh[coloc$outcome_id[i]]] <-
      coloc$PP.H4[i]
  par(mar = c(5, 6, 3, 3))
  pal <- colorRampPalette(c("#f7fbff", "#08519c"))(20)
  image(t(M[nrow(M):1, , drop = FALSE]), col = pal, axes = FALSE,
        main = "C. Colocalisation PP.H4 (all < 0.8)", zlim = c(0, 0.8))
  xs <- seq(0, 1, length.out = ncol(M)); ys <- seq(0, 1, length.out = nrow(M))
  axis(1, xs, colnames(M), las = 2, cex.axis = 0.62)
  axis(2, ys, rev(rownames(M)), las = 1, cex.axis = 0.66)
  for (a in seq_len(nrow(M))) for (b in seq_len(ncol(M))) if (!is.na(M[a, b]))
    text(xs[b], ys[nrow(M) - a + 1], sprintf("%.2f", M[a, b]), cex = 0.6,
         col = if (M[a, b] > 0.4) "white" else "black")

  # Panel D: leave-one-out
  par(mar = c(4.5, 7, 3, 1))
  nl <- nrow(loo); yy <- nl:1
  plot(NA, xlim = range(c(loo$b - 1.96*loo$se, loo$b + 1.96*loo$se,
                         looref$overall_lo, looref$overall_hi)) * 1.1,
       ylim = c(0.5, nl + 0.5), yaxt = "n",
       xlab = "IVW estimate after excluding SNP", ylab = "",
       main = "D. Leave-one-out: transferrin -> epilepsy (stable)")
  abline(v = 0, lty = 2, col = "grey40")
  abline(v = looref$overall_b, col = "red", lwd = 1.5)
  segments(loo$b - 1.96*loo$se, yy, loo$b + 1.96*loo$se, yy, lwd = 1.5)
  points(loo$b, yy, pch = 16, col = "#1f77b4")
  axis(2, yy, loo$excluded_snp, las = 1, cex.axis = 0.62, tick = FALSE)
  mtext("red = overall IVW", side = 3, line = 0.2, cex = 0.65, adj = 1)
}

pdf(fig_pdf, width = 13, height = 10); make_figure(); dev.off()
png(fig_png, width = 13, height = 10, units = "in", res = 300); make_figure(); dev.off()
cat("PDF:", fig_pdf, "\nPNG:", fig_png, "\n")
