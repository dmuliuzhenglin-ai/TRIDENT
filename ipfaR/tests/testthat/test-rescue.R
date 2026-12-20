# -*- R -*-
# Tests for the T10-b external-information rescue wrappers.

context("T10-b external-information rescue")

test_that("offset moment helpers return centered vectors", {
  eta <- rescue_constant_offset(K = 3L, strength = 1.5, seed = 0L)
  expect_length(eta, 3L)
  expect_equal(sum(eta), 0, tolerance = 1e-9)

  ref <- matrix(rnorm(600), ncol = 3)
  shift <- rescue_constant_offset(3L, 1.0, 2L)
  obs <- sweep(ref, 2, shift, "+")
  hat <- negative_control_offset(obs, ref)
  expect_equal(as.numeric(hat), as.numeric(shift), tolerance = 1e-9)
})

test_that("rescue_study converts all tables and diagnostics", {
  res <- rescue_study(
    n = 160L, cv = 2L, n_control = 60L,
    rho_grid = c(0.3, 0.6, 0.9), logit_shift = 2.5, seed = 0L)

  expect_s3_class(res$curves, "data.frame")
  expect_equal(nrow(res$curves), 12L)
  expect_true(all(c("uncorrected", "negative_control",
                    "negative_control_mismatched", "oracle_offset")
                  %in% res$curves$strategy))
  expect_true(all(c("certified_error_rate", "certified_fraction", "rho")
                  %in% names(res$curves)))
  expect_s3_class(res$operating_points, "data.frame")
  expect_s3_class(res$external_curve, "data.frame")
  expect_length(res$eta_logit, 3L)

  # matched control recovers the shared direction; oracle restores clean errors
  expect_gt(res$nc_recovery_cos, 0.85)
  expect_equal(res$error_rate_oracle, res$error_rate_clean, tolerance = 1e-9)
  expect_gte(res$error_rate_biased, res$error_rate_clean - 1e-9)
})

test_that("rescue_replicates returns table and paired summary", {
  rr <- rescue_replicates(
    n_reps = 1L, n = 160L, cv = 2L, n_control = 60L,
    rho_grid = c(0.3, 0.6), logit_shift = 2.5)
  expect_s3_class(rr$replicates, "data.frame")
  expect_equal(nrow(rr$replicates), 1L)
  expect_true("cer_nc" %in% names(rr$replicates))
  expect_true("paired" %in% names(rr$summary))
  expect_true("nc_minus_uncorrected_cer" %in% names(rr$summary$paired))
})
