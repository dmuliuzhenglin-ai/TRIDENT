# -*- R -*-
# Tests for the four advanced IPFA R interfaces.

context("IPFA advanced interfaces")

expr <- as.matrix(read.csv(.SAMPLE_CSV, row.names = 1))
counts_df <- read.csv(.SAMPLE_CSV, row.names = 1)
L <- .expr_to_liabilities(expr, raw = TRUE)

test_that("permutation structure test gives a valid p-value", {
  res <- permutation_structure_test(counts_df, n_perm = 5L)
  expect_true(res$p_value >= 0 && res$p_value <= 1)
  expect_equal(length(res$null_distribution), 5)
})

test_that("constraint diagnostics expose key fields", {
  d <- constraint_diagnostics(L, rho = 0.3)
  expect_true("identified_fraction" %in% names(d))
  expect_true(d$simplex_respected)
})

test_that("sensitivity surface returns grid rows", {
  s <- sensitivity_surface(L, rho_grid = c(0.2, 0.5),
                           margin_grid = c(0.25, 0.5))
  expect_equal(nrow(s), 4)
})

test_that("sequential plan and policy comparison run", {
  plan <- sequential_experiment_plan(L, horizon = 2L, rho = 0.3)
  expect_equal(nrow(plan), 3)
  cmp <- policy_comparison(L, horizon = 2L, rho = 0.3, n_random = 3L)
  expect_true("advantage" %in% names(cmp))
})

test_that("Mondrian and weighted conformal run", {
  sharp <- structural_sharp_set(L, rho = 0.3)
  y <- max.col(sharp[, c("P_cupro", "P_disulf", "P_ferro")]) - 1L
  groups <- rep(c("a", "b"), length.out = length(y))
  mon <- mondrian_conformal(sharp, y, groups, alpha = 0.1)
  expect_equal(nrow(mon), 2)
  wc <- weighted_conformal(sharp, y, ratios = rep(1, length(y)))
  expect_true(wc$quantile >= 0)
})

test_that("differentiable sharp layer constructs", {
  layer <- dsharp_layer(n_features = ncol(expr), hidden = 8L)
  expect_true(!is.null(layer))
})
