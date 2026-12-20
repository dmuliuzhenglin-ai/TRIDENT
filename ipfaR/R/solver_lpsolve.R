# -*- R -*-
# Native R LP backend (lpSolveAPI) for the IPFA M3 sharp set and M4 global
# allocation. This is an *optional* solver: the default path remains the
# Python/SciPy HiGHS backend. The two are dual-verified cell by cell in
# tests/testthat/test-solver-lpsolve.R and scripts/run_lpsolve_dual_check.R.
#
# Variable convention (must match demos/ipfa.py exactly):
#   M3 per cell : x = [p_1..p_K, u_1..u_K], length 2K
#   M4 global   : x = [p_{ik} row-major (i,k), u_{ik} row-major], length 2*n*K

.ipfa_default_modes <- function(K) {
  base <- c("cupro", "disulf", "ferro")
  if (K <= length(base)) base[seq_len(K)] else paste0("fate", seq_len(K) - 1L)
}

# Numerically stable row-wise softmax, matching demos/model.py.
.ipfa_softmax <- function(L) {
  L <- as.matrix(L)
  L <- L - apply(L, 1L, max)
  e <- exp(L)
  e / rowSums(e)
}

# Ordered pairs (a,b), 0-based in Python; returned here as 1-based R indices.
# Mirrors demos/ipfa.py::_order_pairs: L[a]-L[b] > order_margin (strict).
.ipfa_order_pairs <- function(L_row, order_margin) {
  K <- length(L_row)
  out <- list()
  for (a in seq_len(K)) {
    for (b in seq_len(K)) {
      if (a != b && (L_row[a] - L_row[b]) > order_margin) {
        out[[length(out) + 1L]] <- c(a, b)
      }
    }
  }
  out
}

.require_lpsolve <- function() {
  if (!requireNamespace("lpSolveAPI", quietly = TRUE)) {
    stop("solver='lpsolve' requires the optional package 'lpSolveAPI'. ",
         "Install it with install.packages('lpSolveAPI'), or use the ",
         "default solver='highs' (Python).", call. = FALSE)
  }
}

# Build and solve one M3 cell. Returns list(lo=, hi=, ok=); lo/hi are length K
# extrema of p_k. Constraint order mirrors demos/ipfa.py::_cell_polytope:
#   equality sum p = 1
#   2K L1-anchor rows, one budget row, then ordering rows.
.solve_cell_extrema <- function(p_hat, rho, pairs) {
  .require_lpsolve()
  K <- length(p_hat)
  nv <- 2L * K
  npairs <- length(pairs)
  ncon <- 1L + 2L * K + 1L + npairs

  lpm <- lpSolveAPI::make.lp(nrow = ncon, ncol = nv)
  r <- 1L

  # equality: sum_k p_k = 1
  lpSolveAPI::set.row(lpm, r, rep(1, K), seq_len(K))
  lpSolveAPI::set.constr.type(lpm, "=", r)
  lpSolveAPI::set.rhs(lpm, 1, r)
  r <- r + 1L

  # L1 anchoring:
  #   p_k - u_k <= p_hat_k
  #  -p_k - u_k <= -p_hat_k
  for (k in seq_len(K)) {
    lpSolveAPI::set.row(lpm, r, c(1, -1), c(k, K + k))
    lpSolveAPI::set.constr.type(lpm, "<=", r)
    lpSolveAPI::set.rhs(lpm, p_hat[k], r)
    r <- r + 1L

    lpSolveAPI::set.row(lpm, r, c(-1, -1), c(k, K + k))
    lpSolveAPI::set.constr.type(lpm, "<=", r)
    lpSolveAPI::set.rhs(lpm, -p_hat[k], r)
    r <- r + 1L
  }

  # total deviation budget: sum_k u_k <= rho
  lpSolveAPI::set.row(lpm, r, rep(1, K), K + seq_len(K))
  lpSolveAPI::set.constr.type(lpm, "<=", r)
  lpSolveAPI::set.rhs(lpm, rho, r)
  r <- r + 1L

  # structural ordering: p_b - p_a <= 0
  for (pr in pairs) {
    a <- pr[1]; b <- pr[2]
    lpSolveAPI::set.row(lpm, r, c(-1, 1), c(a, b))
    lpSolveAPI::set.constr.type(lpm, "<=", r)
    lpSolveAPI::set.rhs(lpm, 0, r)
    r <- r + 1L
  }

  # bounds: p_k in [0,1], u_k in [0, Inf)
  lpSolveAPI::set.bounds(lpm,
                         lower = rep(0, nv),
                         upper = c(rep(1, K), rep(Inf, K)))

  lo <- numeric(K)
  hi <- numeric(K)
  ok <- TRUE
  for (k in seq_len(K)) {
    obj <- numeric(nv)

    # Both extrema are solved as minimizations to match SciPy HiGHS:
    #   min  p_k      -> lo ;  min -p_k -> hi (read x[k], not the objective).
    lpSolveAPI::lp.control(lpm, sense = "minimize")

    obj[k] <- 1
    lpSolveAPI::set.objfn(lpm, obj)
    st_min <- tryCatch(solve(lpm), error = function(e) 99L)
    v_min <- if (identical(st_min, 0L)) lpSolveAPI::get.variables(lpm) else NULL

    obj[k] <- -1
    lpSolveAPI::set.objfn(lpm, obj)
    st_max <- tryCatch(solve(lpm), error = function(e) 99L)
    v_max <- if (identical(st_max, 0L)) lpSolveAPI::get.variables(lpm) else NULL

    if (is.null(v_min) || is.null(v_max)) {
      ok <- FALSE
      lo[k] <- max(0, p_hat[k] - rho)
      hi[k] <- min(1, p_hat[k] + rho)
    } else {
      lo[k] <- v_min[k]
      hi[k] <- v_max[k]
    }
  }
  list(lo = lo, hi = hi, ok = ok)
}

#' M3 native-R sharp identified set (lpSolveAPI backend).
#'
#' Exact LP extrema of every fate probability, matching
#' \code{structural_sharp_set} with \code{solver="highs"} but solved entirely
#' in R (no Python runtime). Intended as an optional backend and an
#' independent solver cross-check; very large matrices are slower than the
#' vectorized SciPy/HiGHS path.
#'
#' @param L n x K matrix of latent liabilities.
#' @param rho Structural L1 ambiguity budget.
#' @param order_margin Liability gap threshold for structural ordering.
#' @param enforce_order Logical; if \code{FALSE}, ordering constraints are off.
#' @param fate_names Optional character vector of K fate names.
#' @return A data.frame with \code{P_}, \code{sharp_lo_}, \code{sharp_hi_},
#'   \code{sharp_width_} columns, carrying the same numeric attributes as the
#'   Python implementation.
#' @export
structural_sharp_set_lpsolve <- function(L, rho = 0.30, order_margin = 0.5,
                                         enforce_order = TRUE,
                                         fate_names = NULL) {
  .require_lpsolve()
  L <- as.matrix(L)
  storage.mode(L) <- "double"
  n <- nrow(L); K <- ncol(L)
  P_hat <- .ipfa_softmax(L)
  modes <- if (is.null(fate_names)) .ipfa_default_modes(K) else fate_names
  if (length(modes) != K) stop("fate_names length must equal ncol(L).")

  lo <- matrix(0, n, K)
  hi <- matrix(0, n, K)
  n_fail <- 0L

  for (i in seq_len(n)) {
    pairs <- if (enforce_order) .ipfa_order_pairs(L[i, ], order_margin) else list()
    res <- .solve_cell_extrema(P_hat[i, ], rho, pairs)
    if (!res$ok) n_fail <- n_fail + 1L
    lo[i, ] <- res$lo
    hi[i, ] <- res$hi
  }

  lo <- pmin(pmax(lo, 0), 1)
  hi <- pmin(pmax(hi, 0), 1)

  out <- data.frame(row.names = seq_len(n))
  for (j in seq_len(K)) {
    m <- modes[j]
    out[[paste0("P_", m)]] <- P_hat[, j]
    out[[paste0("sharp_lo_", m)]] <- lo[, j]
    out[[paste0("sharp_hi_", m)]] <- hi[, j]
    out[[paste0("sharp_width_", m)]] <- hi[, j] - lo[, j]
  }

  attr(out, "rho") <- as.numeric(rho)
  attr(out, "order_margin") <- as.numeric(order_margin)
  attr(out, "n_lp_failures") <- as.integer(n_fail)
  attr(out, "mean_sharp_width") <- mean(hi - lo)
  attr(out, "max_sharp_width") <- max(hi - lo)
  attr(out, "anchor_nested") <-
    all(lo <= P_hat + 1e-8) && all(P_hat <= hi + 1e-8)
  out
}

# Recover fate names from a sharp data.frame column order.
.ipfa_modes_from_sharp <- function(sharp) {
  cn <- colnames(sharp)
  lo_cols <- grep("^sharp_lo_", cn, value = TRUE)
  sub("^sharp_lo_", "", lo_cols)
}

#' M4 native-R globally mass-consistent allocation (lpSolveAPI backend).
#'
#' Matches \code{global_consistent_allocation} with \code{solver="highs"}.
#' Variables are row-major \eqn{x=[p_{ik},u_{ik}]} of length \code{2*n*K}.
#' Note that the L1 objective is convex and the optimum can be attained at
#' multiple vertices when global-share constraints leave degrees of freedom;
#' in that case two solvers may return different \code{P_global} matrices while
#' agreeing exactly on the optimal objective, feasibility and share error.
#'
#' @param sharp Data.frame of sharp intervals (from either backend).
#' @param global_pi Optional target population shares (default: anchor means).
#' @param tol Tolerance on the global share constraint.
#' @return A list with \code{P_global} (n x K) and \code{diagnostics}.
#' @export
global_allocation_lpsolve <- function(sharp, global_pi = NULL, tol = 0.02) {
  .require_lpsolve()
  modes <- .ipfa_modes_from_sharp(sharp)
  K <- length(modes)
  P_hat <- as.matrix(sharp[, paste0("P_", modes), drop = FALSE])
  lo <- as.matrix(sharp[, paste0("sharp_lo_", modes), drop = FALSE])
  hi <- as.matrix(sharp[, paste0("sharp_hi_", modes), drop = FALSE])
  n <- nrow(P_hat)
  if (is.null(global_pi)) global_pi <- colMeans(P_hat)
  global_pi <- as.numeric(global_pi)

  nk <- n * K
  nv <- 2L * nk
  n_eq <- n
  n_l1 <- 2L * nk
  n_share <- 2L * K
  ncon <- n_eq + n_l1 + n_share

  lpm <- lpSolveAPI::make.lp(nrow = ncon, ncol = nv)
  r <- 1L

  pidx <- function(i, k) (i - 1L) * K + k

  # per-cell simplex equality
  for (i in seq_len(n)) {
    ix <- vapply(seq_len(K), function(k) pidx(i, k), integer(1))
    lpSolveAPI::set.row(lpm, r, rep(1, K), ix)
    lpSolveAPI::set.constr.type(lpm, "=", r)
    lpSolveAPI::set.rhs(lpm, 1, r)
    r <- r + 1L
  }

  # L1 anchoring |p - P_hat| <= u
  for (i in seq_len(n)) {
    for (k in seq_len(K)) {
      pi_ <- pidx(i, k); ui_ <- nk + pi_
      lpSolveAPI::set.row(lpm, r, c(1, -1), c(pi_, ui_))
      lpSolveAPI::set.constr.type(lpm, "<=", r)
      lpSolveAPI::set.rhs(lpm, P_hat[i, k], r)
      r <- r + 1L

      lpSolveAPI::set.row(lpm, r, c(-1, -1), c(pi_, ui_))
      lpSolveAPI::set.constr.type(lpm, "<=", r)
      lpSolveAPI::set.rhs(lpm, -P_hat[i, k], r)
      r <- r + 1L
    }
  }

  # global share consistency: |mean_i p_ik - pi_k| <= tol
  for (k in seq_len(K)) {
    ix <- vapply(seq_len(n), function(i) pidx(i, k), integer(1))
    a <- rep(1 / n, n)

    lpSolveAPI::set.row(lpm, r, a, ix)
    lpSolveAPI::set.constr.type(lpm, "<=", r)
    lpSolveAPI::set.rhs(lpm, global_pi[k] + tol, r)
    r <- r + 1L

    lpSolveAPI::set.row(lpm, r, -a, ix)
    lpSolveAPI::set.constr.type(lpm, "<=", r)
    lpSolveAPI::set.rhs(lpm, -global_pi[k] + tol, r)
    r <- r + 1L
  }

  # p bounded by the sharp box; u >= 0
  p_lower <- as.vector(t(lo))   # row-major flatten
  p_upper <- as.vector(t(hi))
  lpSolveAPI::set.bounds(lpm,
                         lower = c(p_lower, rep(0, nk)),
                         upper = c(p_upper, rep(Inf, nk)))

  obj <- c(rep(0, nk), rep(1, nk))
  lpSolveAPI::set.objfn(lpm, obj)
  lpSolveAPI::lp.control(lpm, sense = "minimize")
  status <- solve(lpm)
  if (!identical(status, 0L)) {
    stop(sprintf("M4 native LP failed with lpSolve status %s.", status),
         call. = FALSE)
  }

  vars <- lpSolveAPI::get.variables(lpm)
  P_global <- matrix(vars[seq_len(nk)], nrow = n, ncol = K, byrow = TRUE)

  diagnostics <- list(
    simplex_max_error = max(abs(rowSums(P_global) - 1)),
    inside_box = all(P_global >= lo - 1e-8) && all(P_global <= hi + 1e-8),
    global_share_error = max(abs(colMeans(P_global) - global_pi)),
    total_l1_adjustment = sum(abs(P_global - P_hat)),
    mean_l1_adjustment_per_cell = mean(rowSums(abs(P_global - P_hat)))
  )
  list(P_global = P_global, diagnostics = diagnostics)
}
