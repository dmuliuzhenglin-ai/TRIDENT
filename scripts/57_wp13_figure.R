# WP13 robustness pack - six-panel figure (base R)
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
R <- file.path(ROOT, "results")
fig_pdf <- file.path(ROOT, "figures/Figure15_WP13_robustness.pdf")
fig_png <- file.path(ROOT, "figures/Figure15_WP13_robustness.png")

steiger <- read.csv(file.path(R, "wp13_steiger.csv"))
reverse <- read.csv(file.path(R, "wp13_reverse_mr.csv"))
power   <- read.csv(file.path(R, "wp13_power.csv"))
meta    <- read.csv(file.path(R, "wp13_meta.csv"))
mvmr    <- read.csv(file.path(R, "wp13_mvmr.csv"))
rad     <- read.csv(file.path(R, "wp13_figdata/radial_residuals.csv"))

esh <- c("ieu-a-1049"="Iron", "ieu-a-1050"="Ferritin", "ieu-a-1051"="Tf sat",
         "ieu-a-1052"="Transferrin", "ieu-a-1073"="Copper",
         "ieu-b-5115"="Ferritin(large)")
osh <- c("ieu-b-8"="Epilepsy", "ieu-b-9"="Generalized", "ieu-b-10"="Focal",
         "ebi-a-GCST90018840"="Epilepsy EUR", "ebi-a-GCST90018620"="Epilepsy EAS",
         "finn-b-G6_EPLEPSY"="Epilepsy Finn", "finn-b-G6_STATUSEPI"="Status epi")

make_figure <- function() {
  par(mfrow = c(3, 2))

  # A. Steiger direction scatter
  par(mar = c(4.5, 4.5, 3, 1))
  xr <- range(steiger$r2_outcome); yr <- range(steiger$r2_exposure)
  lim <- c(min(xr[1], yr[1]), max(xr[2], yr[2]))
  plot(steiger$r2_outcome, steiger$r2_exposure, log = "xy", xlim = lim, ylim = lim,
       pch = 16, col = ifelse(steiger$correct_direction, "#1f77b4", "#d62728"),
       xlab = "Variance explained in outcome (R2y)", ylab = "Variance explained in exposure (R2x)",
       main = "A. Steiger directionality (above line = correct forward direction)")
  abline(a = 0, b = 1, lty = 2, col = "grey40")
  legend("topleft", c("correct", "ambiguous"), col = c("#1f77b4", "#d62728"),
         pch = 16, bty = "n", cex = 0.7)

  # B. reverse MR forest
  par(mar = c(4, 7, 3, 1))
  n <- nrow(reverse); y <- n:1
  plot(NA, xlim = range(c(reverse$beta - 1.96*reverse$se, reverse$beta + 1.96*reverse$se))*1.1,
       ylim = c(0.5, n+0.5), yaxt = "n", xlab = "Reverse MR effect (epilepsy -> metal)",
       ylab = "", main = "B. Reverse-direction MR (all null)")
  abline(v = 0, lty = 2, col = "grey40")
  segments(reverse$beta - 1.96*reverse$se, y, reverse$beta + 1.96*reverse$se, y, lwd = 1.5)
  points(reverse$beta, y, pch = 16, col = "#1f77b4")
  axis(2, y, esh[reverse$outcome_id], las = 1, cex.axis = 0.75, tick = FALSE)

  # C. power: min detectable OR
  par(mar = c(4, 9, 3, 1))
  p <- power[order(power$min_detectable_OR), ]; n <- nrow(p); y <- n:1
  plot(NA, xlim = c(1, max(p$min_detectable_OR)), ylim = c(0.5, n+0.5), yaxt = "n",
       xlab = "Minimum detectable OR at 80% power", ylab = "",
       main = "C. Power (OR<1.2 = adequately powered for moderate effects)")
  abline(v = 1.2, lty = 2, col = "red")
  segments(1, y, p$min_detectable_OR, y,
           col = ifelse(p$min_detectable_OR < 1.2, "#2ca02c", "#d62728"), lwd = 1.4)
  points(p$min_detectable_OR, y, pch = 16,
         col = ifelse(p$min_detectable_OR < 1.2, "#2ca02c", "#d62728"), cex = 0.7)
  axis(2, y, paste0(esh[p$exposure_id], "|", osh[p$outcome_id]),
       las = 1, cex.axis = 0.48, tick = FALSE)

  # D. fixed-effect meta
  par(mar = c(4, 8, 3, 1))
  n <- nrow(meta); y <- n:1
  plot(NA, xlim = range(c(meta$pooled_beta - 1.96*meta$pooled_se,
                         meta$pooled_beta + 1.96*meta$pooled_se))*1.2,
       ylim = c(0.5, n+0.5), yaxt = "n", xlab = "Pooled log-odds (independent EUR cohorts)",
       ylab = "", main = "D. Cross-cohort fixed-effect meta (all null)")
  abline(v = 0, lty = 2, col = "grey40")
  segments(meta$pooled_beta - 1.96*meta$pooled_se, y,
           meta$pooled_beta + 1.96*meta$pooled_se, y, lwd = 1.6)
  points(meta$pooled_beta, y, pch = 16, col = "#1f77b4")
  axis(2, y, paste0(esh[meta$exposure_id], " I2=", sprintf("%.0f", meta$I2_percent), "%"),
       las = 1, cex.axis = 0.72, tick = FALSE)

  # E. MVMR
  par(mar = c(4, 9, 3, 1))
  m <- mvmr[mvmr$exposure_id != "", ]; n <- nrow(m); y <- n:1
  plot(NA, xlim = range(c(m$beta - 1.96*m$se, m$beta + 1.96*m$se), finite = TRUE),
       ylim = c(0.5, n+0.5), yaxt = "n", xlab = "Multivariable MR coefficient",
       ylab = "", main = "E. MVMR (null; condition ~24k = severe collinearity)")
  abline(v = 0, lty = 2, col = "grey40")
  segments(m$beta - 1.96*m$se, y, m$beta + 1.96*m$se, y, lwd = 1.3, col = "grey50")
  points(m$beta, y, pch = 16, col = "#9467bd", cex = 0.7)
  axis(2, y, paste0(esh[m$exposure_id], "->", osh[m$outcome_id]),
       las = 1, cex.axis = 0.5, tick = FALSE)

  # F. radial residuals
  par(mar = c(4.5, 7, 3, 1))
  n <- nrow(rad); y <- n:1
  plot(NA, xlim = c(-max(abs(rad$z_residual), rad$critical[1])*1.2,
                    max(abs(rad$z_residual), rad$critical[1])*1.2),
       ylim = c(0.5, n+0.5), yaxt = "n", xlab = "Standardized radial residual (z)",
       ylab = "", main = "F. Radial outlier check (transferrin -> generalized)")
  abline(v = 0, col = "grey40")
  abline(v = c(-rad$critical[1], rad$critical[1]), lty = 2, col = "red")
  cols <- ifelse(rad$is_outlier, "#d62728", "#1f77b4")
  segments(0, y, rad$z_residual, y, col = cols, lwd = 1.6)
  points(rad$z_residual, y, pch = 16, col = cols)
  axis(2, y, rad$snp, las = 1, cex.axis = 0.7, tick = FALSE)
}

pdf(fig_pdf, width = 14, height = 13); make_figure(); dev.off()
png(fig_png, width = 14, height = 13, units = "in", res = 300); make_figure(); dev.off()
cat("PDF:", fig_pdf, "\nPNG:", fig_png, "\n")
