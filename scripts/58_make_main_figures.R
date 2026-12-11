# =====================================================================
# 58_make_main_figures.R
# Recombine WP-level figures into 7 submission-grade Main Figures + TOCI
# Base R (consistent with the validated WP figure scripts). US spelling.
# All inputs are real result tables; no values are invented.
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
R    <- file.path(ROOT, "results")
OUT  <- file.path(ROOT, "figures/main_figures")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

rd <- function(p) file.path(R, p)
safe_read <- function(p) {
  if (!file.exists(rd(p))) { warning("missing: ", p); return(NULL) }
  read.csv(rd(p))
}

# shared palette
blue <- "#1f77b4"; red <- "#d62728"; green <- "#2ca02c"; purple <- "#9467bd"
grey <- "#7f7f7f"; orange <- "#ff7f0e"

save_both <- function(stem, w, h, drawfun) {
  pdf(file.path(OUT, paste0(stem, ".pdf")), width = w, height = h)
  drawfun(); dev.off()
  png(file.path(OUT, paste0(stem, ".png")), width = w, height = h, units = "in", res = 300)
  drawfun(); dev.off()
  cat("saved", stem, "\n")
}

# ---------------------------------------------------------------------
# Figure 1. Study design and convergent flux validation
# ---------------------------------------------------------------------
fig1 <- function() {
  par(mfrow = c(2, 2), mar = c(4.5, 4.5, 3, 1))
  l1 <- safe_read("L1_convergence.csv")
  l3 <- safe_read("L3_prior_benchmark.csv")
  fx <- safe_read("scfea_flux_effects.csv")

  # A: L1 convergence distribution
  hist(l1$spearman_rho, breaks = 20, col = blue, border = "white",
       xlab = "Cross-cell Spearman rho (module score vs scFEA)",
       main = "A. Internal tool convergence (median rho = 0.992)")
  abline(v = median(l1$spearman_rho), col = red, lwd = 2)

  # B: L3 prior benchmark
  sup <- ifelse(tolower(as.character(l3$supported)) %in% c("true","yes","1"), 1, 0)
  bp <- barplot(sup, names.arg = NA, col = ifelse(sup == 1, green, red),
                ylim = c(0, 1.25), ylab = "Prior expectation met",
                main = "B. Prior biological benchmark (6/6 met)")
  text(bp, -0.12, srt = 35, adj = 1, xpd = TRUE, cex = 0.62,
       labels = substr(as.character(l3$prior), 1, 28))

  # C: significant flux modules SMD
  sig <- fx[!is.na(fx$fdr) & fx$fdr < 0.05, ]
  sig <- sig[order(-abs(sig$smd)), ]
  if (nrow(sig) > 12) sig <- sig[1:12, ]
  bb <- barplot(sig$smd, horiz = TRUE, las = 1, col = blue,
                xlab = "Standardised mean difference (high vs low LDAM)",
                main = paste0("C. FDR-significant flux modules (", nrow(sig), " shown)"))
  text(0, bb, labels = sig$module, cex = 0.6, pos = ifelse(sig$smd >= 0, 2, 4), xpd = TRUE)

  # D: design summary (text panel)
  plot.new(); title("D. Study design")
  lines <- c("Public data only - no new wet-lab experiments",
             "2 purified single-cell cohorts (human, mouse)",
             "2 spatial platforms (human, rat)",
             "Independent lipidomics + proteomics",
             "3-layer validation + decision framework",
             "Two-sample Mendelian randomization")
  text(0.05, seq(0.85, 0.2, length.out = length(lines)), labels = lines,
       adj = 0, cex = 0.95)
}
save_both("MainFigure1_design_convergence", 11, 9, fig1)

# ---------------------------------------------------------------------
# Figure 2. Independent lipidomics validation / high-turnover state
# ---------------------------------------------------------------------
fig2 <- function() {
  par(mfrow = c(2, 2), mar = c(4.5, 4.5, 3, 1))
  l2 <- safe_read("L2_concordance.csv")
  pu <- safe_read("MTBLS_pufa_contrast.csv")
  cl <- safe_read("MTBLS_lipid_class_effects.csv")

  # A: seven curated alignments
  conc <- ifelse(tolower(as.character(l2$concordant)) %in% c("true","yes","1"), 1, 0)
  bb <- barplot(conc, col = ifelse(conc == 1, green, red), ylim = c(0, 1.25),
                names.arg = l2$pair_id, xlab = "Curated pathway pair",
                ylab = "Direction concordant", main = "A. Empirical alignment (7/7; p = 0.0078)")

  # B: PUFA vs non-PUFA
  pu <- pu[order(pu$set), ]
  bp <- barplot(pu$median_log2fc, col = c(blue, orange),
                ylab = "Median log2 fold change (TLE vs control)",
                names.arg = pu$set, las = 1,
                main = "B. PUFA phospholipids relatively depleted (p = 4e-5)")

  # C: lipid class effects
  cl <- cl[order(cl$median_log2fc), ]
  b2 <- barplot(cl$median_log2fc, horiz = TRUE, las = 1,
                col = ifelse(cl$median_log2fc >= 0, blue, red),
                xlab = "Median log2 fold change", main = "C. Lipid-class direction")
  text(0, b2, labels = cl$lipid_class, cex = 0.62,
       pos = ifelse(cl$median_log2fc >= 0, 2, 4), xpd = TRUE)

  # D: strength legend / alignment detail
  plot.new(); title("D. Alignment detail")
  txt <- paste0(l2$pair_id, ": ", l2$scfea_target, " / ", l2$mtbls_target)
  text(0.03, seq(0.92, 0.12, length.out = nrow(l2)), labels = substr(txt, 1, 60),
       adj = 0, cex = 0.72)
}
save_both("MainFigure2_lipidomics", 11, 9, fig2)

# ---------------------------------------------------------------------
# Figure 3. Core ferroptosis-defence / cuproptosis trade-off
# ---------------------------------------------------------------------
fig3 <- function() {
  par(mfrow = c(2, 2), mar = c(4.5, 4.5, 3, 1))
  ts <- safe_read("WP2_tradeoff_summary.csv")
  bc <- safe_read("WP2_score_balance_correlation.csv")
  mc <- safe_read("WP2_score_module_correlation.csv")

  # A: four analyses, cupro vs disulf
  cu <- ts[ts$death_mode == "cuproptosis", ]
  ds <- ts[ts$death_mode == "disulfidptosis", ]
  yr <- range(c(cu$statistic, ds$statistic), na.rm = TRUE)
  plot(seq_len(nrow(cu)), cu$statistic, type = "h", lwd = 6, col = red,
       xaxt = "n", ylim = yr, xlab = "Independent analysis",
       ylab = "Test statistic", main = "A. Four analyses: cuproptosis trade-off")
  points(seq_len(nrow(ds)) + 0.18, ds$statistic, type = "h", lwd = 6, col = grey)
  axis(1, at = seq_len(nrow(cu)), labels = substr(cu$analysis, 1, 14), las = 2, cex.axis = 0.65)
  legend("topleft", c("cuproptosis", "disulfidptosis"), fill = c(red, grey), bty = "n", cex = 0.7)

  # B: score-balance key couplings
  bc <- bc[order(-abs(bc$spearman_rho)), ]
  if (nrow(bc) > 10) bc <- bc[1:10, ]
  b2 <- barplot(bc$spearman_rho, horiz = TRUE, las = 1,
                col = ifelse(bc$spearman_rho >= 0, blue, red),
                xlab = "Spearman rho", main = "B. Score-metabolite couplings")
  text(0, b2, labels = paste0(bc$score, ":", bc$metabolite), cex = 0.58,
       pos = ifelse(bc$spearman_rho >= 0, 2, 4), xpd = TRUE)

  # C: score-module top couplings
  mc <- mc[order(-abs(mc$spearman_rho)), ]
  if (nrow(mc) > 10) mc <- mc[1:10, ]
  b3 <- barplot(mc$spearman_rho, horiz = TRUE, las = 1,
                col = ifelse(mc$spearman_rho >= 0, blue, red),
                xlab = "Spearman rho", main = "C. Score-module couplings")
  text(0, b3, labels = paste0(mc$score, ":", mc$module), cex = 0.55,
       pos = ifelse(mc$spearman_rho >= 0, 2, 4), xpd = TRUE)

  # D: headline numbers
  plot.new(); title("D. Headline trade-off evidence")
  lines <- c("Marginal rho = 0.178 (p = 0.0002)",
             "Partial rho (condition + LDAM) = 0.167",
             "Standardised beta = 0.183 (p = 0.0001)",
             "Four-quadrant OR = 1.67",
             "95% CI 1.15-2.42 (p = 0.008)",
             "Disulfidptosis: all four analyses non-significant")
  text(0.05, seq(0.85, 0.2, length.out = length(lines)), labels = lines, adj = 0, cex = 0.95)
}
save_both("MainFigure3_tradeoff", 11, 9, fig3)

# ---------------------------------------------------------------------
# Figure 4. Cross-species / cross-cell-type replication
# ---------------------------------------------------------------------
fig4 <- function() {
  par(mfrow = c(2, 2), mar = c(4.5, 4.5, 3, 1))
  cd <- safe_read("cross_dataset_consistency.csv")
  gt <- safe_read("generalizability_by_celltype.csv")
  ex <- safe_read("external_tradeoff_summary.csv")

  # A: human vs mouse matched statistics
  cd <- cd[cd$death_mode == "cuproptosis", ]
  mat <- cbind(cd$human_stat, cd$mouse_stat)
  matplot(seq_len(nrow(cd)), mat, type = "h", lwd = 5, col = c(blue, red),
          xaxt = "n", xlab = "Matched analysis", ylab = "Statistic",
          main = "A. Human vs mouse effect (near-identical)")
  axis(1, at = seq_len(nrow(cd)), labels = substr(cd$analysis, 1, 12), las = 2, cex.axis = 0.65)
  legend("topright", c("human", "mouse"), fill = c(blue, red), bty = "n", cex = 0.7)

  # B: same direction flag
  sd <- ifelse(tolower(as.character(cd$same_direction)) %in% c("true","yes","1"), 1, 0)
  barplot(sd, col = ifelse(sd == 1, green, red), ylim = c(0, 1.2),
          names.arg = cd$analysis, las = 2, cex.names = 0.6,
          ylab = "Same direction", main = "B. Direction consistency")

  # C: generalizability across cell types
  gt <- gt[order(gt$rho_FR_cupro), ]
  cols <- ifelse(!is.na(gt$FDR) & gt$FDR < 0.05,
                 ifelse(gt$rho_FR_cupro >= 0, green, red), grey)
  b2 <- barplot(gt$rho_FR_cupro, horiz = TRUE, las = 1, col = cols,
                xlab = "Within-cell-type FR-cupro rho",
                main = "C. 20 of 23 cell types significant (96% positive)")
  text(0, b2, labels = paste0(gt$cohort, ":", gt$celltype), cex = 0.55,
       pos = ifelse(gt$rho_FR_cupro >= 0, 2, 4), xpd = TRUE)

  # D: external summary headline
  plot.new(); title("D. External cohort headline")
  lines <- c("Mouse GSE162610: 19,817 microglia",
             "rho = 0.180; OR = 1.634",
             "Within uninjured rho = 0.278",
             "Within injured rho = 0.253",
             "Gene-set coverage 100%",
             "Animal-level (n=10): rho = 0.055, p = 0.881 (null)")
  text(0.05, seq(0.85, 0.2, length.out = length(lines)), labels = lines, adj = 0, cex = 0.92)
}
save_both("MainFigure4_replication", 11, 9, fig4)

# ---------------------------------------------------------------------
# Figure 5. Spatial organisation and measurement-level boundary
# ---------------------------------------------------------------------
fig5 <- function() {
  par(mfrow = c(2, 2), mar = c(4.5, 4.5, 3, 1))
  mi <- safe_read("spatial_morans_I.csv")
  st <- safe_read("spatial_tradeoff.csv")
  dg <- safe_read("spatial_sign_diagnostic.csv")

  # A: median Moran's I by score
  ag <- aggregate(moran_I ~ score, data = mi, FUN = median)
  ag <- ag[order(ag$moran_I), ]
  b1 <- barplot(ag$moran_I, horiz = TRUE, col = blue, las = 1,
                xlab = "Median Moran's I", main = "A. Spatial structure (LDAM = 0.451)")
  text(0, b1, labels = ag$score, cex = 0.7, pos = 4, xpd = TRUE)

  # B: spot-level rho by species
  st2 <- aggregate(spearman_rho ~ species + death, data = st, FUN = median)
  cols <- ifelse(st2$spearman_rho >= 0, blue, red)
  b2 <- barplot(st2$spearman_rho, col = cols, las = 2,
                names.arg = paste0(st2$species, ":", st2$death), cex.names = 0.6,
                ylab = "Median spot rho", main = "B. Human +0.281 vs rat -0.115")

  # C: diagnostic marginal vs partial
  dg2 <- aggregate(cbind(marginal_rho, partial_ctl_microglia, FR_vs_microglia,
                        cupro_vs_microglia) ~ species, data = dg, FUN = median)
  mat <- as.matrix(dg2[, c("marginal_rho", "partial_ctl_microglia")])
  bp <- barplot(t(mat), beside = TRUE, col = c(blue, orange), las = 1,
                names.arg = dg2$species, ylab = "FR-cupro rho",
                main = "C. Partial adjustment barely changes sign")
  legend("topright", c("marginal", "partial (microglia)"), fill = c(blue, orange), bty = "n", cex = 0.65)

  # D: boundary text
  plot.new(); title("D. Measurement-level boundary")
  lines <- c("Intracellular trade-off: purified single cells",
             "Mixed spots reflect cell-type composition",
             "Cupro vs microglia: human +0.181, rat -0.066",
             "Spatial data used for localisation, not correlation",
             "Colocalisation modest and inconsistent")
  text(0.05, seq(0.82, 0.25, length.out = length(lines)), labels = lines, adj = 0, cex = 0.92)
}
save_both("MainFigure5_spatial", 11, 9, fig5)

# ---------------------------------------------------------------------
# Figure 6. Decision, intervention, uncertainty and original estimators
# ---------------------------------------------------------------------
fig6 <- function() {
  par(mfrow = c(3, 2), mar = c(4.5, 4.5, 3, 1))
  al <- safe_read("wp6_A_allocation_comparison.csv")
  ic <- safe_read("wp6_B_structural_counterfactual.csv")
  cf <- safe_read("wp6_C_conformal_coverage.csv")
  dr <- safe_read("insilico_copper_dose_response.csv")
  st_est <- safe_read("wp10_structural.csv")
  ot <- safe_read("wp10_ot_diagnostics.csv")

  # A: allocation constrained vs unconstrained
  al2 <- aggregate(cbind(mean_P_unconstrained, mean_P_constrained) ~ death_mode,
                   data = al, FUN = mean)
  bp <- barplot(t(as.matrix(al2[, -1])), beside = TRUE, col = c(grey, green),
                names.arg = al2$death_mode, las = 1,
                ylab = "Mean allocation", main = "A. Constrained maximum entropy")
  legend("topright", c("unconstrained", "constrained"), fill = c(grey, green), bty = "n", cex = 0.6)

  # B: ICP do-response
  ic <- ic[order(ic$do_value), ]
  plot(ic$do_value, ic$mean_y_do, type = "b", pch = 16, col = purple,
       xlab = "do(FR) standardised units", ylab = "Mean cupro liability",
       main = "B. ICP counterfactual (ACE = +/- 0.045)")

  # C: conformal coverage
  bp <- barplot(cf$empirical_coverage, col = blue, ylim = c(0, 1.1),
                names.arg = paste0(cf$cohort, ":", cf$method), las = 2, cex.names = 0.55,
                ylab = "Empirical coverage", main = "C. Group-aware conformal coverage")

  # D: copper dose response
  dr <- dr[order(-dr$cupro_execution_coef), ]
  plot(dr$cupro_execution_coef, dr$pct_switching_dominant, type = "b",
       pch = 16, col = red, xlab = "Copper-chelation execution coefficient",
       ylab = "Fraction switching dominant mode",
       main = "D. Dose-response (16.9% to 0%)")

  # E: structural estimates with intervals
  st_est <- st_est[st_est$estimator %in% c("ols","ols_point","OLS point",
                                           "partial_id","partial-ID bounds"), ]
  if (nrow(st_est) == 0) st_est <- safe_read("wp10_structural.csv")[1:2, ]
  x <- seq_len(nrow(st_est))
  plot(x, st_est$estimate, pch = 16, col = purple, xaxt = "n",
       ylim = range(c(st_est$low, st_est$high), na.rm = TRUE),
       xlab = "", ylab = "Structural theta", main = "E. Structural trade-off parameter")
  arrows(x, st_est$low, x, st_est$high, length = 0.05, angle = 90, code = 3, col = purple)
  axis(1, x, labels = st_est$estimator, las = 2, cex.axis = 0.6)

  # F: OT plan costs
  ot <- ot[order(ot$total_cost), ]
  bp <- barplot(ot$total_cost, col = blue, names.arg = ot$plan, las = 2, cex.names = 0.6,
                ylab = "Total transport cost", main = "F. Stoichiometric transport (gate non-binding)")
}
save_both("MainFigure6_decision_estimators", 12, 12, fig6)

# ---------------------------------------------------------------------
# Figure 7. Population-genetic boundary (Mendelian randomization)
# ---------------------------------------------------------------------
fig7 <- function() {
  par(mfrow = c(3, 2), mar = c(4.5, 4.5, 3, 1))
  fo <- safe_read("wp12_figdata/forest.csv")
  co <- safe_read("wp12_mr_coloc.csv")
  sg <- safe_read("wp13_steiger.csv")
  pw <- safe_read("wp13_power.csv")
  me <- safe_read("wp13_meta.csv")
  rd2 <- safe_read("wp13_figdata/radial_residuals.csv")

  # A: IVW forest (filtered, capped for readability)
  fo <- fo[fo$method == "IVW", ]
  if (nrow(fo) > 15) fo <- fo[order(fo$p), ][1:15, ]
  n <- nrow(fo); y <- n:1
  plot(NA, xlim = range(c(fo$ci_low, fo$ci_high), finite = TRUE), ylim = c(0.5, n + 0.5),
       yaxt = "n", xlab = "IVW log-odds with 95% CI", ylab = "",
       main = "A. No effect survives Bonferroni alpha = 0.002")
  abline(v = 0, lty = 2, col = grey)
  segments(fo$ci_low, y, fo$ci_high, y, col = blue)
  points(fo$beta, y, pch = 16, col = blue)
  axis(2, y, labels = fo$label, las = 1, cex.axis = 0.5, tick = FALSE)

  # B: PP.H4
  co <- co[order(-co$PP.H4), ]
  if (nrow(co) > 12) co <- co[1:12, ]
  b2 <- barplot(co$PP.H4, horiz = TRUE, col = purple, las = 1,
                xlab = "Colocalization PP.H4", main = "B. Max PP.H4 = 0.275")

  # C: Steiger direction
  lim <- range(c(sg$r2_outcome, sg$r2_exposure), finite = TRUE)
  plot(sg$r2_outcome, sg$r2_exposure, log = "xy", pch = 16,
       col = ifelse(sg$correct_direction, blue, red),
       xlab = "R2 outcome", ylab = "R2 exposure",
       main = "C. Steiger: 24/25 forward")
  abline(0, 1, lty = 2, col = grey)

  # D: power min detectable OR
  pw <- pw[order(pw$min_detectable_OR), ]
  if (nrow(pw) > 12) pw <- pw[1:12, ]
  b3 <- barplot(pw$min_detectable_OR, horiz = TRUE,
                col = ifelse(pw$min_detectable_OR < 1.2, green, red), las = 1,
                xlab = "Min detectable OR", main = "D. Power boundary (1.04-1.10 vs 2.1-4.4)")

  # E: meta
  n <- nrow(me); y <- n:1
  plot(NA, xlim = range(c(me$pooled_beta - 1.96*me$pooled_se,
                         me$pooled_beta + 1.96*me$pooled_se), finite = TRUE)*1.2,
       ylim = c(0.5, n + 0.5), yaxt = "n", xlab = "Pooled log-odds", ylab = "",
       main = "E. Cross-cohort meta all null")
  abline(v = 0, lty = 2, col = grey)
  segments(me$pooled_beta - 1.96*me$pooled_se, y, me$pooled_beta + 1.96*me$pooled_se, y, lwd = 1.5)
  points(me$pooled_beta, y, pch = 16, col = blue)
  axis(2, y, labels = paste0(me$exposure_id, " I2=", me$I2_percent, "%"), las = 1, cex.axis = 0.65, tick = FALSE)

  # F: radial
  n <- nrow(rd2); y <- n:1
  plot(NA, xlim = c(-max(abs(rd2$z_residual), rd2$critical[1])*1.2,
                    max(abs(rd2$z_residual), rd2$critical[1])*1.2),
       ylim = c(0.5, n + 0.5), yaxt = "n", xlab = "Radial z residual", ylab = "",
       main = "F. One radial outlier; result stays null")
  abline(v = 0, col = grey); abline(v = c(-rd2$critical[1], rd2$critical[1]), lty = 2, col = red)
  segments(0, y, rd2$z_residual, y, col = ifelse(rd2$is_outlier, red, blue))
  points(rd2$z_residual, y, pch = 16, col = ifelse(rd2$is_outlier, red, blue))
  axis(2, y, labels = rd2$snp, las = 1, cex.axis = 0.6, tick = FALSE)
}
save_both("MainFigure7_MR_boundary", 12, 12, fig7)

# ---------------------------------------------------------------------
# TOCI (Table of Contents Image): 7 x 7 cm, 300 dpi tiff + eps
# ---------------------------------------------------------------------
make_toci <- function() {
  plot(0, 0, type = "n", xlim = c(-1.6, 1.6), ylim = c(-1.5, 1.5),
       asp = 1, xlab = "", ylab = "", xaxt = "n", yaxt = "n", bty = "n")
  drawcircle <- function(cx, cy, r, col, border) {
    an <- seq(0, 2*pi, length.out = 200)
    polygon(cx + r*cos(an), cy + r*sin(an), col = col, border = border, lwd = 1.5)
  }
  drawcircle(-0.45, 0.15, 0.8, adjustcolor(blue, 0.45), blue)
  drawcircle( 0.45, 0.15, 0.8, adjustcolor(red, 0.45), red)
  text(-0.75, 0.95, "Ferroptosis", cex = 0.8, col = blue)
  text( 0.75, 0.95, "Cuproptosis", cex = 0.8, col = red)
  text(-0.7, -0.15, "defence", cex = 0.7, col = blue)
  text( 0.7, -0.15, "risk", cex = 0.7, col = red)
  text(0, 0.15, "trade-off", cex = 0.85, font = 2)
  text(0, -1.15, "lipid-laden microglia", cex = 0.75, font = 3)
}
# 7 cm = 2.756 in
tiff(file.path(OUT, "TOCI.tif"), width = 7, height = 7, units = "cm", res = 300)
make_toci(); dev.off()
setEPS(); postscript(file.path(OUT, "TOCI.eps"), width = 2.756, height = 2.756,
                     horizontal = FALSE, onefile = FALSE)
make_toci(); dev.off()
cat("saved TOCI\n")

cat("ALL DONE ->", OUT, "\n")
