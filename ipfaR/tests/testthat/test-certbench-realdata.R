# -*- R -*-
# Tests for the certbench/T10 benchmark, real-cohort certification, and the
# small helper wrappers added when ipfaR caught up with Python demos 0.6.x.

context("certbench, T10 stress and real-cohort interfaces")

counts_df <- read.csv(.SAMPLE_CSV, row.names = 1)

# ------------------------------------------------------------- certbench/T10
test_that("gold-standard and confounded generators have correct shapes", {
  gs <- certbench_goldstandard(n = 80L, d = 12L)
  expect_equal(dim(gs$X), c(80L, 12L))
  expect_length(gs$y, 80L)
  expect_true(all(gs$y %in% 0:2))

  cf <- certbench_confounded(n = 80L, frac_hard = 0.2)
  expect_equal(dim(cf$X), c(80L, 12L))
  expect_true(length(cf$hard) > 0L)
})

test_that("one certification run returns the three AUCs and margins", {
  run <- certbench_run(n = 80L, cv = 2L)
  expect_true(all(c("auc_single", "auc_rashomon", "auc_structural",
                    "rho", "error_rate") %in% names(run)))
  expect_length(run$margins$structural, run$n_test)
  expect_true(run$rho >= 0)
})

test_that("T10 stress test returns a budget curve and bootstrap budget", {
  st <- certbench_stress(n = 80L, cv = 2L)
  expect_s3_class(st$stress_curve, "data.frame")
  expect_true(nrow(st$stress_curve) >= 4L)
  expect_true(all(c("rho", "confident_wrong", "certified_fraction")
                  %in% names(st$stress_curve)))
  expect_true(st$rho_bootstrap >= 0)
  expect_true(st$rashomon_confident_wrong >= 0)
})

test_that("summarize_replicates wraps without refitting models", {
  df <- data.frame(
    auc_single = c(0.9, 0.92),
    auc_rashomon = c(0.86, 0.88),
    auc_structural = c(0.90, 0.92),
    error_rate = c(0.07, 0.08),
    rho = c(0.35, 0.36),
    n_admitted = c(9, 10))
  sm <- certbench_summary(df)
  expect_true(all(c("auc_single", "auc_rashomon", "auc_structural", "paired")
                  %in% names(sm)))
  expect_true("structural_minus_rashomon" %in% names(sm$paired))
  expect_length(sm$paired$structural_minus_rashomon$ci95, 2L)
})

# ------------------------------------------------------------- real cohorts
test_that("anchor -> grid certification -> condition table -> external floor", {
  L <- anchor_logits(counts_df)
  expect_equal(ncol(L), 3L)

  cert <- certify_logits(L, rho_grid = c(0.3, 0.6))
  expect_s3_class(cert$per_rho, "data.frame")
  expect_equal(nrow(cert$per_rho), 2L)
  expect_true(all(c("rho", "certified_fraction", "mean_sharp_width")
                  %in% names(cert$per_rho)))

  grp <- rep(c("high_LDAM", "low_LDAM"), length.out = nrow(L))
  cc <- condition_consistency(cert, rho = 0.3, labels = grp,
                              label_col = "stratum")
  expect_s3_class(cc, "data.frame")
  expect_equal(nrow(cc), 2L)
  expect_true(all(c("stratum", "n", "certified_fraction", "mean_margin")
                  %in% names(cc)))

  floor <- cross_cohort_anchor(cert$per_rho,
                               external_fraction = 0.507,
                               external_label = "mouse-uninjured")
  expect_length(floor$recommended_budget_floor, 2L)
  expect_equal(floor$recommended_budget_floor[1], 0.507, tolerance = 1e-9)
  expect_equal(floor$recommended_budget_floor[2], 0.60, tolerance = 1e-9)
})

test_that("score-based anchor accepts the retained score columns", {
  scores <- data.frame(
    cuproptosis_score = rnorm(nrow(counts_df)),
    disulfidptosis_score = rnorm(nrow(counts_df)),
    FR_score = rnorm(nrow(counts_df)),
    LDAM_score = rnorm(nrow(counts_df)))
  L2 <- anchor_logits_from_scores(scores)
  expect_equal(dim(L2), c(nrow(counts_df), 3L))
})

# ------------------------------------------------------------- small helpers
test_that("zero-one loss and density ratio wrappers return arrays", {
  C <- zero_one_loss(3L)
  expect_equal(dim(C), c(3L, 3L))
  expect_equal(diag(C), rep(0, 3L))
  expect_equal(C[1, 2], 1)

  set.seed(0)
  Xc <- matrix(rnorm(60), ncol = 3)
  Xt <- matrix(rnorm(30, mean = 0.5), ncol = 3)
  w <- estimate_density_ratio(Xc, Xt)
  expect_length(w, nrow(Xc))
  expect_true(all(w > 0))
})
