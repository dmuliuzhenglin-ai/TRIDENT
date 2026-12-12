# -*- R -*-
# End-to-end and component tests for ipfaR through reticulate.

context("IPFA R interface")

# ----------------------------------------------------- high-level matrix flow
expr <- as.matrix(read.csv(.SAMPLE_CSV, row.names = 1))
res <- ipfa(expr, raw = TRUE)

test_that("ipfa() returns an IpfaResult for a raw-count matrix", {
  expect_s4_class(res, "IpfaResult")
  expect_equal(res@source_class, "matrix")
  expect_equal(res@fates, c("cupro", "disulf", "ferro"))
  expect_equal(length(res@cell_ids), nrow(expr))
  expect_equal(res@cell_ids, rownames(expr))
})

test_that("sharp data.frame carries anchor and interval columns", {
  s <- res@sharp
  expect_s3_class(s, "data.frame")
  expect_equal(nrow(s), nrow(expr))
  for (m in res@fates) {
    expect_true(paste0("P_", m) %in% names(s))
    expect_true(paste0("sharp_lo_", m) %in% names(s))
    expect_true(paste0("sharp_hi_", m) %in% names(s))
    expect_true(paste0("sharp_width_", m) %in% names(s))
  }
})

test_that("anchor is nested inside a valid unit-interval sharp box", {
  s <- res@sharp
  for (m in res@fates) {
    lo <- s[[paste0("sharp_lo_", m)]]
    hi <- s[[paste0("sharp_hi_", m)]]
    p <- s[[paste0("P_", m)]]
    expect_true(all(lo >= 0) && all(hi <= 1))
    expect_true(all(lo <= p + 1e-8))
    expect_true(all(p <= hi + 1e-8))
    expect_true(all(lo <= hi + 1e-9))
  }
})

test_that("conformal expanded boxes are matrices enclosing the sharp box", {
  expect_true(is.matrix(res@lo_expanded))
  expect_true(is.matrix(res@hi_expanded))
  expect_equal(dim(res@lo_expanded), dim(res@hi_expanded))
  expect_true(all(res@lo_expanded >= 0))
  expect_true(all(res@hi_expanded <= 1))
  expect_true(all(res@lo_expanded <= res@hi_expanded + 1e-9))
})

test_that("global allocation is a simplex kept inside the sharp boxes", {
  expect_true(length(res@global) > 0)
  P <- res@global$P_global
  expect_equal(dim(P), c(nrow(expr), length(res@fates)))
  expect_true(all(abs(rowSums(P) - 1) < 1e-6))
  expect_true(res@global$diagnostics$inside_box)
})

test_that("value-of-information result has a valid recommendation", {
  expect_true(length(res@voi) > 0)
  tab <- res@voi$table
  expect_s3_class(tab, "data.frame")
  expect_true("baseline" %in% tab$intervention)
  expect_true(res@voi$recommendation$intervention %in% tab$intervention)
  expect_true(all(tab$identified_fraction >= 0 &
                  tab$identified_fraction <= 1))
})

test_that("matrix input has no spatial coordinates", {
  expect_equal(nrow(res@spatial), 0)
})

# ------------------------------------------------------------- accessors
test_that("S4 accessors return the expected components", {
  expect_s3_class(ipfaSharp(res), "data.frame")
  expect_type(ipfaConformal(res), "list")
  expect_type(ipfaGlobal(res), "list")
  expect_type(ipfaVoi(res), "list")
  expect_equal(ipfaFates(res), c("cupro", "disulf", "ferro"))
  expect_equal(length(ipfaCellIds(res)), nrow(expr))
  expect_equal(nrow(ipfaSpatial(res)), 0)
})

# ----------------------------------------------------- direct Python wrappers
test_that("direct wrappers work on a synthetic liability matrix", {
  set.seed(1)
  L <- matrix(rnorm(30), nrow = 10, ncol = 3)
  s <- structural_sharp_set(L, rho = 0.2)
  expect_s3_class(s, "data.frame")
  expect_true("P_cupro" %in% names(s))

  fit <- ipfa_fit(L, rho = 0.2, alpha = 0.1)
  expect_named(fit, c("sharp", "conformal",
                      "lo_expanded", "hi_expanded"))
  expect_equal(dim(fit$lo_expanded), c(10, 3))
})

# ------------------------------------------------------------------- plots
test_that("every autoplot type builds a ggplot object", {
  for (ty in c("width", "interval", "coverage", "voi", "spatial")) {
    expect_s3_class(ggplot2::autoplot(res, type = ty), "ggplot")
  }
})
