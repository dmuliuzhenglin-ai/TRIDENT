# -*- R -*-
# Tests for the partial-ID commitment R interface.

context("IPFA commitment interface")

expr <- as.matrix(read.csv(.SAMPLE_CSV, row.names = 1))
counts_df <- read.csv(.SAMPLE_CSV, row.names = 1)
L <- .expr_to_liabilities(expr, raw = TRUE)
pt <- infer_pseudotime(L)

test_that("infer_pseudotime returns a unit-interval vector", {
  expect_equal(length(pt), nrow(expr))
  expect_true(min(pt) >= 0 && max(pt) <= 1)
})

test_that("commitment_interval returns one row per fate", {
  s <- structural_sharp_set(L, rho = 0.3)
  ci <- commitment_interval(s, pt)
  expect_equal(nrow(ci), 3)
  expect_true(all(c("fate", "commitment_point", "commitment_t_lo",
                    "commitment_t_hi", "interval_width") %in% names(ci)))
  finite <- !is.na(ci$commitment_point)
  expect_true(all(ci$commitment_t_lo[finite] <=
                  ci$commitment_point[finite] + 1e-9))
  expect_true(all(ci$commitment_point[finite] <=
                  ci$commitment_t_hi[finite] + 1e-9))
})

test_that("bootstrap_commitment gives nonnegative interval widths", {
  ci <- bootstrap_commitment(counts_df, n_boot = 5L, confidence = 0.9,
                             rho = 0.3)
  expect_equal(nrow(ci), 3)
  expect_true(all(ci$interval_width >= -1e-9))
})
