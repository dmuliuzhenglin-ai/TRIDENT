# =====================================================================
# 59_fix_fig7_toci.R
# Fix MainFigure7 (power range + short labels) and rebuild TOCI layout
# Overwrites the corresponding outputs in figures/main_figures.
# =====================================================================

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
R   <- file.path(ROOT, "results")
OUT <- file.path(ROOT, "figures/main_figures")
rd <- function(p) file.path(R, p)

blue <- "#1f77b4"; red <- "#d62728"; green <- "#2ca02c"; purple <- "#9467bd"
grey <- "#7f7f7f"; orange <- "#ff7f0e"

esh <- c("ieu-a-1049"="Iron", "ieu-a-1050"="Ferritin", "ieu-a-1051"="TfSat",
         "ieu-a-1052"="Tf", "ieu-a-1073"="Copper", "ieu-b-5115"="FerritinL")
osh <- c("ieu-b-8"="Epil", "ieu-b-9"="Gener", "ieu-b-10"="Focal",
         "ebi-a-GCST90018840"="EpilEUR", "ebi-a-GCST90018620"="EpilEAS",
         "finn-b-G6_EPLEPSY"="EpilFinn", "finn-b-G6_STATUSEPI"="StatusEpi")
pairlab <- function(e, o) paste0(esh[e], "|", osh[o])

# ---------------------------------------------------------------------
# Rebuild Figure 7
# ---------------------------------------------------------------------
fo <- read.csv(rd("wp12_figdata/forest.csv"))
co <- read.csv(rd("wp12_mr_coloc.csv"))
sg <- read.csv(rd("wp13_steiger.csv"))
pw <- read.csv(rd("wp13_power.csv"))
me <- read.csv(rd("wp13_meta.csv"))
rad <- read.csv(rd("wp13_figdata/radial_residuals.csv"))

fig7 <- function() {
  par(mfrow = c(3, 2), mar = c(4.5, 4.5, 3, 1))

  # A: IVW forest (IVW rows, capped 15, short labels)
  f <- fo[fo$method == "IVW", ]
  f <- f[order(f$p), ]
  if (nrow(f) > 15) f <- f[1:15, ]
  n <- nrow(f); y <- n:1
  xr <- range(c(f$ci_low, f$ci_high), finite = TRUE)
  plot(NA, xlim = xr, ylim = c(0.5, n + 0.5), yaxt = "n",
       xlab = "IVW log-odds with 95% CI", ylab = "",
       main = "A. No effect survives Bonferroni alpha = 0.002")
  abline(v = 0, lty = 2, col = grey)
  segments(f$ci_low, y, f$ci_high, y, col = blue)
  points(f$beta, y, pch = 16, col = blue, cex = 0.7)
  axis(2, y, labels = pairlab(f$exposure_id, f$outcome_id),
       las = 1, cex.axis = 0.62, tick = FALSE)

  # B: PP.H4 (top 12)
  co <- co[order(-co$PP.H4), ]
  if (nrow(co) > 12) co <- co[1:12, ]
  b2 <- barplot(co$PP.H4, horiz = TRUE, col = purple, las = 1,
                xlim = c(0, 0.3), xlab = "Colocalization PP.H4",
                main = "B. Max PP.H4 = 0.275")
  axis(2, b2, labels = pairlab(co$exposure_id, co$outcome_id),
       las = 1, cex.axis = 0.58, tick = FALSE)

  # C: Steiger
  lim <- range(c(sg$r2_outcome, sg$r2_exposure), finite = TRUE)
  plot(sg$r2_outcome, sg$r2_exposure, log = "xy", pch = 16, cex = 0.8,
       col = ifelse(sg$correct_direction, blue, red),
       xlab = "R2 outcome", ylab = "R2 exposure",
       main = "C. Steiger: 24/25 forward")
  abline(0, 1, lty = 2, col = grey)

  # D: power - ALL 25, full range, colour by threshold
  p <- pw[order(pw$min_detectable_OR), ]
  col <- ifelse(p$min_detectable_OR < 1.2, green,
                ifelse(p$min_detectable_OR <= 2, orange, red))
  b3 <- barplot(p$min_detectable_OR, horiz = TRUE, las = 1, col = col,
                xlim = c(0, 4.7), xlab = "Minimum detectable OR at 80% power",
                main = "D. High-powered (green) vs underpowered (red)")
  abline(v = 1.2, lty = 2, col = grey)
  axis(2, b3, labels = pairlab(p$exposure_id, p$outcome_id),
       las = 1, cex.axis = 0.55, tick = FALSE)

  # E: meta with short names
  n <- nrow(me); y <- n:1
  plot(NA, xlim = range(c(me$pooled_beta - 1.96*me$pooled_se,
                         me$pooled_beta + 1.96*me$pooled_se), finite = TRUE)*1.2,
       ylim = c(0.5, n + 0.5), yaxt = "n", xlab = "Pooled log-odds", ylab = "",
       main = "E. Cross-cohort meta all null")
  abline(v = 0, lty = 2, col = grey)
  segments(me$pooled_beta - 1.96*me$pooled_se, y,
           me$pooled_beta + 1.96*me$pooled_se, y, lwd = 1.5)
  points(me$pooled_beta, y, pch = 16, col = blue)
  axis(2, y, labels = paste0(esh[me$exposure_id], " I2=",
                             sprintf("%.0f", me$I2_percent), "%"),
       las = 1, cex.axis = 0.7, tick = FALSE)

  # F: radial
  n <- nrow(rad); y <- n:1
  plot(NA, xlim = c(-max(abs(rad$z_residual), rad$critical[1])*1.2,
                    max(abs(rad$z_residual), rad$critical[1])*1.2),
       ylim = c(0.5, n + 0.5), yaxt = "n", xlab = "Radial z residual", ylab = "",
       main = "F. One outlier; result stays null (p = 0.307)")
  abline(v = 0, col = grey)
  abline(v = c(-rad$critical[1], rad$critical[1]), lty = 2, col = red)
  segments(0, y, rad$z_residual, y, col = ifelse(rad$is_outlier, red, blue))
  points(rad$z_residual, y, pch = 16, col = ifelse(rad$is_outlier, red, blue))
  axis(2, y, labels = rad$snp, las = 1, cex.axis = 0.6, tick = FALSE)
}

pdf(file.path(OUT, "MainFigure7_MR_boundary.pdf"), width = 12, height = 12)
fig7(); dev.off()
png(file.path(OUT, "MainFigure7_MR_boundary.png"), width = 12, height = 12,
    units = "in", res = 300)
fig7(); dev.off()
cat("rebuilt MainFigure7\n")

# ---------------------------------------------------------------------
# Rebuild TOCI with non-overlapping text layout
# ---------------------------------------------------------------------
make_toci <- function() {
  plot(0, 0, type = "n", xlim = c(-1.8, 1.8), ylim = c(-1.6, 1.6),
       asp = 1, xlab = "", ylab = "", xaxt = "n", yaxt = "n", bty = "n")
  drawcircle <- function(cx, cy, r, fill, border) {
    an <- seq(0, 2*pi, length.out = 200)
    polygon(cx + r*cos(an), cy + r*sin(an), col = fill, border = border, lwd = 1.5)
  }
  drawcircle(-0.4, 0.0, 0.7, adjustcolor(blue, 0.45), blue)
  drawcircle( 0.4, 0.0, 0.7, adjustcolor(red, 0.45), red)
  text(-0.95, 1.05, "Ferroptosis", cex = 0.85, col = blue)
  text( 0.95, 1.05, "Cuproptosis", cex = 0.85, col = red)
  text(-0.62, -0.28, "defence", cex = 0.7, col = blue)
  text( 0.62, -0.28, "risk", cex = 0.7, col = red)
  text(0, 0.08, "trade-off", cex = 0.9, font = 2)
  text(0, -1.25, "lipid-laden microglia", cex = 0.78, font = 3)
}

tiff(file.path(OUT, "TOCI.tif"), width = 7, height = 7, units = "cm", res = 300)
make_toci(); dev.off()
setEPS()
postscript(file.path(OUT, "TOCI.eps"), width = 2.756, height = 2.756,
           horizontal = FALSE, onefile = FALSE)
make_toci(); dev.off()
cat("rebuilt TOCI\n")
