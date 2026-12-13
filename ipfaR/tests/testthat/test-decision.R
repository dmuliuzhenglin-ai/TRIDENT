# -*- R -*-
# Tests for the IPFA decision layer and data-driven ambiguity (R wrappers).

context("IPFA decision and ambiguity interface")

expr <- as.matrix(read.csv(.SAMPLE_CSV, row.names = 1))
counts_df <- read.csv(.SAMPLE_CSV, row.names = 1)
fit0 <- ipfa(expr, raw = TRUE)
sharp <- fit0@sharp
fates <- fit0@fates

test_that("robust_decision returns per-cell actions and bounded loss", {
  rd <- robust_decision(sharp)
  expect_s3_class(rd, "data.frame")
  expect_equal(nrow(rd), nrow(sharp))
  expect_true(all(c("robust_action", "worst_case_loss", "anchor_action",
                    "agrees_with_anchor", "abstain") %in% names(rd)))
  expect_true(all(rd$worst_case_loss >= 0 &
                  rd$worst_case_loss <= 1 + 1e-9))
  expect_true(all(rd$robust_action %in% fates))
})

test_that("minimax-regret and custom loss with abstention run", {
  rd <- robust_decision(sharp, use_regret = TRUE)
  expect_equal(nrow(rd), nrow(sharp))
  C <- matrix(c(0, 1, 1, 1, 0, 1, 1, 1, 0, 0.4, 0.4, 0.4),
              nrow = 4, byrow = TRUE)
  rd2 <- robust_decision(sharp, loss_matrix = C, abstain_threshold = 0.6)
  expect_equal(nrow(rd2), nrow(sharp))
})

test_that("conformal_risk_control returns test decisions with realised loss", {
  Pmat <- as.matrix(sharp[, paste0("P_", fates)])
  y <- max.col(Pmat) - 1L
  crc <- conformal_risk_control(sharp, y = y, alpha = 0.1)
  expect_s3_class(crc, "data.frame")
  expect_true("realised_loss" %in% names(crc))
  expect_true(all(crc$realised_loss >= 0))
})

test_that("bootstrap_counts_rho gives a nonnegative data-driven budget", {
  out <- bootstrap_counts_rho(counts_df, n_boot = 6L, confidence = 0.9)
  expect_true(out$rho >= 0)
  expect_equal(nrow(out$table), nrow(counts_df))
})

test_that("rho_from_bootstrap_anchors collapses under zero noise", {
  set.seed(2)
  L <- matrix(rnorm(30), nrow = 10, ncol = 3)
  Lb <- array(rep(c(L), 1), dim = c(1, 10, 3))
  out <- rho_from_bootstrap_anchors(Lb, L_ref = L, confidence = 0.9)
  expect_true(out$rho < 1e-9)
})
