# Dual-solver tests: native R lpSolveAPI backend vs Python/SciPy HiGHS.
# The Python comparison is skipped when the optional Python core is absent;
# the pure-R structural checks still run whenever lpSolveAPI is installed.

skip_if_not_installed("lpSolveAPI")

has_py <- tryCatch({
  reticulate::import("demos", delay_load = FALSE)
  TRUE
}, error = function(e) FALSE)

# Numeric matrix without row/column names so comparisons test values only
# (R character row names vs pandas RangeIndex and P_/sharp_ column stems
# otherwise differ as attributes even when values are identical).
num <- function(d, stem) {
  unname(as.matrix(d[, grep(paste0("^", stem), names(d)), drop = FALSE]))
}

set.seed(20261220)
K <- 3
n <- 14
L <- matrix(rnorm(n * K, sd = 1.3), n, K)
L[, 1] <- L[, 1] + 0.8  # some decisive ordering pairs

# ---------------- pure-R invariants (no Python needed) ----------------------
test_that("native M3 backend is ordered, bounded and collapses at rho=0", {
  p0 <- structural_sharp_set_lpsolve(L, rho = 0)
  P <- num(p0, "P_")
  lo <- num(p0, "sharp_lo_")
  hi <- num(p0, "sharp_hi_")

  expect_equal(lo, P, tolerance = 1e-6)
  expect_equal(hi, P, tolerance = 1e-6)
  expect_true(all(lo <= hi + 1e-7))
  expect_true(all(lo >= -1e-7) && all(hi <= 1 + 1e-7))
  expect_true(attr(p0, "anchor_nested"))
  expect_equal(attr(p0, "n_lp_failures"), 0L)

  p6 <- structural_sharp_set_lpsolve(L, rho = 0.6)
  lo6 <- num(p6, "sharp_lo_")
  hi6 <- num(p6, "sharp_hi_")
  expect_true(all(hi6 - lo6 >= -1e-7))
  expect_true(mean(hi6 - lo6) > 0)
})

test_that("native M4 conserves mass and respects boxes", {
  sharp <- structural_sharp_set_lpsolve(L, rho = 0.7)
  g <- global_allocation_lpsolve(sharp, tol = 0.05)
  Pg <- unname(g$P_global)
  lo <- num(sharp, "sharp_lo_")
  hi <- num(sharp, "sharp_hi_")

  expect_equal(rowSums(Pg), rep(1, nrow(Pg)), tolerance = 1e-6)
  expect_true(all(Pg >= lo - 1e-6) && all(Pg <= hi + 1e-6))
  expect_true(g$diagnostics$inside_box)
  expect_lt(g$diagnostics$simplex_max_error, 1e-6)
})

test_that("solver argument is validated", {
  expect_error(structural_sharp_set(L, solver = "nope"),
               "should be one of")
})

# ---------------- HiGHS dual verification (needs Python) --------------------
if (has_py) {
  test_that("M3 lpSolve extrema match HiGHS to numerical tolerance", {
    for (rho in c(0, 0.30, 0.60, 0.90)) {
      hp <- structural_sharp_set(L, rho = rho, solver = "highs")
      rp <- structural_sharp_set(L, rho = rho, solver = "lpsolve")
      for (stem in c("P_", "sharp_lo_", "sharp_hi_", "sharp_width_")) {
        expect_equal(num(hp, stem), num(rp, stem), tolerance = 1e-6,
                     info = paste("rho", rho, stem))
      }
    }
  })

  test_that("M4 lpSolve optimum and feasibility match HiGHS under conflict", {
    sharp <- structural_sharp_set(L, rho = 0.8, solver = "highs")
    P <- num(sharp, "P_")
    lo <- num(sharp, "sharp_lo_")
    hi <- num(sharp, "sharp_hi_")

    # feasible nonzero transfer from fate 1 toward fate 2
    anchor <- colMeans(P)
    tmax <- min(mean(hi[, 2]) - anchor[2], anchor[1] - mean(lo[, 1]))
    pi <- anchor
    pi[2] <- pi[2] + 0.7 * max(tmax, 0)
    pi[1] <- pi[1] - 0.7 * max(tmax, 0)

    hg <- global_consistent_allocation(sharp, global_pi = pi, tol = 0.02,
                                      solver = "highs")
    rg <- global_consistent_allocation(sharp, global_pi = pi, tol = 0.02,
                                      solver = "lpsolve")

    # Optimal value and feasibility are solver-independent...
    expect_equal(rg$diagnostics$total_l1_adjustment,
                 hg$diagnostics$total_l1_adjustment, tolerance = 1e-5)
    expect_equal(rg$diagnostics$global_share_error,
                 hg$diagnostics$global_share_error, tolerance = 1e-6)
    expect_equal(rg$diagnostics$simplex_max_error,
                 hg$diagnostics$simplex_max_error, tolerance = 1e-6)
    expect_true(rg$diagnostics$inside_box)
    expect_true(hg$diagnostics$inside_box)

    # ...the allocation VECTOR may differ because the L1 optimum is a
    # degenerate set; both returned matrices must still be feasible and
    # attain the same objective (checked above), not be cell-identical.
    expect_equal(rowSums(unname(rg$P_global)), rep(1, n), tolerance = 1e-6)
  })
}
