# ============================================================================
# didgpu_test_sharp_null(): the sharp null of full mediation, after Kwon & Roth
# (2026) and the authors' package 'TestMechs' (GPL-3), from which the code here
# is adapted: test_sharp_null(method = "CS"), with its analytic variance.
#
# D is randomly assigned and moves a discrete mediator M only upwards. If D acts
# on Y through M alone, then people whose M stays at k (M(0) = M(1) = k) have the
# same Y with and without D. What D adds to the cell {Y = y, M = k} can then be
# no more than the people it moves to k:
#
#   sum_y max(0, P(Y = y, M = k | D = 1) - P(Y = y, M = k | D = 0))
#       <= P(M(0) < k, M(1) = k)      for every k.
#
# With two levels of M this is a set of inequalities in the cell probabilities;
# with more, the shares that move from l to k are nuisance parameters. Both are
# tested as in Cox & Shi (2023).
# ============================================================================


#' Sharp test of full mediation
#'
#' Tests whether a randomly assigned binary treatment `D` affects an outcome
#' `Y` only through a discrete mediator `M`: the null hypothesis is
#' `Y(1, m) = Y(0, m)` for every person and every level `m`. It assumes that
#' the treatment never lowers the mediator. A rejection means that the mediator
#' is not the whole story; no rejection does not show that it is.
#'
#' The test is that of Kwon and Roth (2026) with the inference of Cox and Shi
#' (2023), and gives the numbers of `TestMechs::test_sharp_null(method = "CS")`.
#' That package has more: other inference methods (ARP and FSST), covariates
#' and instruments, and bounds on how many people are affected directly.
#'
#' 'TestMechs' takes the levels of the mediator to be 0, 1, ..., K - 1. With
#' other values, such as 1 and 2, it tests something else, without a warning.
#' This function orders the levels by value, whatever they are: its numbers
#' are those of 'TestMechs' with the mediator recoded 0, 1, ..., K - 1.
#' Where 'TestMechs' never returns (its linear-program solver can cycle for
#' ever), this function solves the same program with the solver's presolver.
#'
#' @param df A data.frame. Cross-sectional; one row per observation. Rows with
#'   a missing `d`, `m` or `y` are left out.
#' @param d Character. Column name of the binary treatment (0/1).
#' @param m Character. Column name of the mediator, with at least two
#'   levels, in the order in which the treatment can move it: numbers
#'   (any values will do; 'TestMechs' needs them to be 0, 1, ..., K - 1),
#'   a factor (in level order), text (in sorted order) or logical.
#' @param y Character. Column name of the outcome.
#' @param method Only `"CS"` (Cox-Shi).
#' @param num_Ybins Integer or NULL. The number of quantile bins for `y`. `NULL`
#'   (the default) uses `y` as it is, or 5 bins, with a message, if it has few
#'   observations per value.
#' @param cluster Character or NULL. Column name to cluster the variance on.
#' @param alpha Numeric. Test level. Default `0.05`.
#'
#' @return A list with `reject` (logical), `test_stat`, `cv` (critical value),
#'   `pval`, `df` (degrees of freedom), `method`, `K` (levels of the mediator),
#'   `d_y` (the number of distinct outcome values, after binning) and `n`.
#'
#' @references
#' Kwon, S. and Roth, J. (2026). "Testing Mechanisms." *Review of
#' Economic Studies*, forthcoming.
#'
#' Cox, G. and Shi, X. (2023). "Simple Adaptive Size-Exact Testing for
#' Full-Vector and Subvector Inference in Moment Inequality Models." *Review of
#' Economic Studies* 90 (1): 201-228.
#'
#' @examples
#' if (requireNamespace("quadprog", quietly = TRUE)) {
#'   set.seed(1)
#'   n <- 1000
#'   D <- rbinom(n, 1, 0.5)
#'   M <- as.integer(runif(n) < 0.3 + 0.3 * D)
#'   # D also acts directly on Y, so the null is false.
#'   Y <- rbinom(n, 1, 0.3 + 0.2 * M + 0.3 * D)
#'   didgpu_test_sharp_null(data.frame(D, M, Y), "D", "M", "Y")$pval
#' }
#' @export
didgpu_test_sharp_null <- function(df, d, m, y, method = "CS",
                                   num_Ybins = NULL, cluster = NULL,
                                   alpha = 0.05) {
  if (!identical(method, "CS")) {
    stop("Only method = \"CS\" is available; for \"ARP\" and \"FSST\" use the ",
         "authors' 'TestMechs' package.", call. = FALSE)
  }
  stopifnot(is.data.frame(df), is.numeric(alpha), length(alpha) == 1L,
            alpha > 0, alpha < 1)
  for (v in list(d, m, y, if (!is.null(cluster)) cluster else y)) {
    if (!is.character(v) || length(v) != 1L || !nzchar(v)) {
      stop("`d`, `m`, `y` and `cluster` must be single column names.")
    }
    if (!v %in% names(df)) stop("column not in df: ", v)
  }
  use <- !is.na(df[[d]]) & !is.na(df[[m]]) & !is.na(df[[y]])
  if (!is.null(cluster)) use <- use & !is.na(df[[cluster]])
  D <- df[[d]][use]
  M <- df[[m]][use]
  Y <- df[[y]][use]
  n <- length(Y)
  if (!setequal(unique(as.numeric(D)), c(0, 1))) {
    stop("`", d, "` must be 0 or 1, with both present.")
  }
  # A factor mediator is ordered by its levels and text by its sorted values
  # (C locale), as 'TestMechs' orders them (dplyr::arrange) with three or
  # more levels; a logical one is 0/1. didgpu refused all three.
  if (is.factor(M)) {
    M <- as.integer(droplevels(M))
  } else if (is.character(M)) {
    M <- match(M, sort(unique(M), method = "radix"))
  } else if (is.logical(M)) {
    M <- as.integer(M)
  } else if (!is.numeric(M)) {
    stop("`", m, "` must be numeric, logical, text or a factor.")
  }
  M <- match(M, sort(unique(M)))
  K <- max(M)
  if (K < 2L) stop("Mediator must have at least 2 levels.")
  if (is.null(num_Ybins) && n / length(unique(Y)) <= 30) {
    message("`", y, "` has few observations per value: using 5 bins. ",
            "Set `num_Ybins` to choose.")
    num_Ybins <- 5L
  }
  Y <- .sharp_bin_y(Y, num_Ybins)
  d_y <- max(Y)

  # P(Y = y, M = k | D = d), y within k, and the analytic variance.
  cl <- if (is.null(cluster)) seq_len(n) else df[[cluster]][use]
  mo <- .sharp_moments(Y, M, as.numeric(D), K, d_y, cl)
  res <- if (K == 2L) {
    # D takes from M = 1 and adds to M = 2.
    .cox_shi_simple(-mo$beta, mo$sigma, alpha)
  } else {
    .cox_shi_nuisance(mo$beta, mo$sigma, K, d_y, alpha)
  }
  c(res, list(method = "CS", K = K, d_y = d_y, n = n))
}


# The moments and their analytic variance, in the order of operations of
# 'TestMechs' get_beta.obs_fn() (test_sharp_null_binary_m() with two levels
# of M) and analytic_variance(). The solvers are sensitive to the last bits of
# these numbers: GLPK can stall, and quadprog find no solution, on a problem
# that differs from the reference's by rounding alone.
#' @keywords internal
#' @noRd
.sharp_moments <- function(Y, M, D, K, d_y, cl) {
  n <- length(Y)
  n0 <- sum(D == 0)
  n1 <- sum(D == 1)
  cy <- rep(seq_len(d_y), K)                  # cells: y within m
  cm <- rep(seq_len(K), each = d_y)
  p0 <- vapply(seq_along(cy), function(i)
    mean(Y[D == 0] == cy[i] & M[D == 0] == cm[i]), numeric(1))
  p1 <- vapply(seq_along(cy), function(i)
    mean(Y[D == 1] == cy[i] & M[D == 1] == cm[i]), numeric(1))
  centred <- function(ind, v, nv) (D == v) * (ind - mean(ind / (nv / n))) / (nv / n)
  cell0 <- vapply(seq_along(cy), function(i)
    centred(Y == cy[i] & M == cm[i] & D == 0, 0, n0), numeric(n))
  cell1 <- vapply(seq_along(cy), function(i)
    centred(Y == cy[i] & M == cm[i] & D == 1, 1, n1), numeric(n))
  if (K == 2L) {
    # 'TestMechs' test_sharp_null_binary_m(): what D takes from M = 1 and adds
    # to M = 2.
    lo <- seq_len(d_y)
    hi <- d_y + lo
    beta <- c(p0[lo] - p1[lo], p1[hi] - p0[hi])
    IF <- cbind((cell0 - cell1)[, lo, drop = FALSE],
                (cell1 - cell0)[, hi, drop = FALSE])
  } else {
    pm0 <- colSums(matrix(p0, d_y, K))
    pm1 <- colSums(matrix(p1, d_y, K))
    lev0 <- vapply(seq_len(K), function(k) centred(M == k & D == 0, 0, n0), numeric(n))
    lev1 <- vapply(seq_len(K), function(k) centred(M == k & D == 1, 1, n1), numeric(n))
    beta <- c(pm0, pm1, -pm0, -pm1, p1 - p0)
    IF <- cbind(lev0, lev1, -lev0, -lev1, cell1 - cell0)
  }
  IFc <- rowsum(IF, cl)
  g <- length(unique(cl))
  list(beta = beta, sigma = stats::cov(IFc * g / n) / NROW(IFc))
}


# 'TestMechs' discretize_y(): cut at the 1/b, 2/b, ... quantiles, ties in one bin.
#' @keywords internal
#' @noRd
.sharp_bin_y <- function(y, bins) {
  if (is.null(bins) || length(unique(y)) <= bins) {
    return(match(y, sort(unique(y))))
  }
  q <- stats::quantile(y, seq_len(bins - 1L) / bins)
  z <- cut(y, c(-Inf, unique(q), Inf), labels = FALSE)
  match(z, sort(unique(z)))
}


# Cox & Shi (2023) for H0: E[Y] <= 0, Y ~ N(mu, sigma), with the refinement for
# a single binding inequality. 'TestMechs' cox_shi_nonuisance().
#' @keywords internal
#' @noRd
.cox_shi_simple <- function(Y, sigma, alpha, tol = 1e-8) {
  if (!requireNamespace("quadprog", quietly = TRUE)) {
    stop("This test needs the 'quadprog' package.", call. = FALSE)
  }
  # In the order of operations of 'TestMechs' cox_shi_nonuisance().
  A <- diag(length(Y))
  b <- rep(0, length(Y))
  x <- Y
  if (min(eigen(sigma, only.values = TRUE)$values) < tol) {
    # Only the part that varies: A x - b = Y, with x = t(A) Y.
    e <- eigen(sigma)
    i <- which(e$values > tol)
    if (!length(i)) stop("The cell probabilities do not vary.", call. = FALSE)
    A <- e$vectors[, i, drop = FALSE]
    x <- as.numeric(t(A) %*% Y)
    b <- as.numeric(A %*% x) - Y
    sigma <- diag(e$values[i], length(i))
  }
  inv <- solve(sigma)
  qp <- quadprog::solve.QP(2 * inv, 2 * inv %*% x, -t(A), -b)
  stat <- as.numeric(qp$value + t(x) %*% inv %*% x)
  slack <- as.numeric(A %*% qp$solution) - b
  binding <- abs(slack) < 1e-5
  dof <- sum(binding)
  if (dof == 0L) {
    return(list(reject = FALSE, test_stat = stat, cv = 0, pval = 1, df = 0L))
  }
  tau <- 0
  bhat <- alpha
  V <- A %*% sigma %*% t(A)
  # A cell that is empty with and without treatment always binds, but has no
  # variance to refine with ('TestMechs' divides two rounding errors there).
  if (dof == 1L && V[binding, binding] > 1e-10 * max(diag(V))) {
    s <- sqrt(V[binding, binding])
    den <- s * sqrt(diag(V)) - V[, binding]
    ok <- !binding & den > 0
    if (any(ok)) {
      tau <- min((-s * slack)[ok] / den[ok])
      bhat <- 2 * alpha * stats::pnorm(tau)
    }
  }
  cv <- stats::qchisq(1 - bhat, dof)
  list(reject = stat > cv, test_stat = stat, cv = cv,
       pval = min(1, stats::pchisq(stat, dof, lower.tail = FALSE) /
                    (2 * stats::pnorm(tau))),
       df = dof)
}


# The same with nuisance parameters, the shares that move from l to k and the
# increases they allow. 'TestMechs' test_sharp_null() for more than two levels.
#' @keywords internal
#' @noRd
.cox_shi_nuisance <- function(beta_obs, sigma_obs, K, d_y, alpha) {
  for (p in c("osqp", "Rglpk")) {
    if (!requireNamespace(p, quietly = TRUE)) {
      stop("With more than two levels of the mediator this test needs the '", p,
           "' package.", call. = FALSE)
    }
  }
  # Parameters: theta[l, k] for l <= k, then delta[y, k].
  th <- which(upper.tri(diag(K), diag = TRUE), arr.ind = TRUE)
  n_th <- nrow(th)
  from <- t(outer(th[, 1L], seq_len(K), `==`)) * 1
  to   <- t(outer(th[, 2L], seq_len(K), `==`)) * 1
  moved <- to * rep(th[, 1L] != th[, 2L], each = K)
  delta_k <- diag(K)[, rep(seq_len(K), each = d_y)]
  zero <- matrix(0, K, K * d_y)
  eq <- rbind(cbind(from, zero), cbind(to, zero))
  A <- rbind(eq, -eq, cbind(matrix(0, K * d_y, n_th), diag(K * d_y)),
             cbind(moved, -delta_k), diag(n_th + K * d_y))
  n_ineq <- nrow(A)
  n_nuis <- ncol(A)
  beta <- c(beta_obs, rep(0, K + n_nuis))
  sigma <- matrix(0, n_ineq, n_ineq)
  o <- seq_along(beta_obs)
  sigma[o, o] <- sigma_obs

  e <- eigen(sigma)
  i <- which(e$values > 1e-8)
  if (!length(i)) stop("The cell probabilities do not vary.", call. = FALSE)
  B <- e$vectors[, i, drop = FALSE]
  x <- as.numeric(t(B) %*% beta)
  shift <- as.numeric(B %*% x) - beta
  inv <- solve(diag(e$values[i], length(i)))
  r <- length(i)

  # The closest point that satisfies the null for some nuisance parameters.
  P <- matrix(0, r + n_nuis, r + n_nuis)
  P[seq_len(r), seq_len(r)] <- 2 * inv
  tol <- 1e-8
  qp <- osqp::solve_osqp(
    P = P, q = -c(2 * inv %*% x, numeric(n_nuis)),
    A = rbind(cbind(B, -A), cbind(matrix(0, n_nuis, r), diag(n_nuis))),
    l = c(rep(-Inf, n_ineq), rep(0, n_nuis)), u = c(shift, rep(1, n_nuis)),
    pars = list(verbose = FALSE, eps_abs = tol, eps_rel = tol))
  x0 <- qp$x[seq_len(r)]
  stat <- as.numeric(t(x - x0) %*% inv %*% (x - x0))
  x0[abs(x0) < tol] <- 0

  # Degrees of freedom (Cox & Shi 2023, section A.3.1): which inequalities hold
  # with equality whatever the nuisance parameters.
  # As in 'TestMechs': with no degrees of freedom the critical value is 0,
  # and a positive statistic rejects; the p-value is 1 - pchisq().
  done <- function(dof) {
    cv <- stats::qchisq(1 - alpha, dof)
    list(reject = stat > cv, test_stat = stat, cv = cv,
         pval = 1 - stats::pchisq(stat, dof), df = dof)
  }
  # GLPK's simplex can cycle for ever on some of these degenerate programs,
  # and then 'TestMechs' never returns. The same program is solved at once
  # with GLPK's presolver; so a program that fails or takes more than 1 s is
  # solved again with it.
  lp <- function(obj, mat, rhs) {
    dir <- rep("==", nrow(mat))
    s <- Rglpk::Rglpk_solve_LP(obj, mat, dir, rhs,
                               control = list(tm_limit = 1000L))
    if (s$status != 0) {
      s <- Rglpk::Rglpk_solve_LP(obj, mat, dir, rhs,
                                 control = list(presolve = TRUE))
    }
    s
  }
  gap <- shift - as.numeric(B %*% x0)
  base <- rbind(t(A), rep(1, n_ineq))
  v <- lp(gap, base, c(rep(0, n_nuis), 1))
  if (v$status != 0 || v$optimum >= 5e-5) return(done(0L))
  never <- vapply(seq_len(n_ineq), function(j) {
    s <- lp(-diag(n_ineq)[j, ], rbind(t(A), gap, rep(1, n_ineq)),
            c(rep(0, n_nuis), v$optimum, 1))
    s$status == 0 && -s$optimum < 1e-6
  }, logical(1))
  E <- rbind(diag(n_ineq)[never, , drop = FALSE], -t(A), -gap)
  qtol <- 1e-5
  rk <- qr(crossprod(E), tol = qtol)$rank
  if (rk == n_ineq) return(done(0L))
  if (qr(B)$rank == n_ineq) return(done(n_ineq - rk))
  g1 <- qr(E, tol = qtol)$pivot[seq_len(rk)]
  G <- t(E)
  Gamma <- -qr.coef(qr(t(G[g1, , drop = FALSE]), tol = qtol),
                    t(G[-g1, , drop = FALSE]))
  done(qr(crossprod(Gamma, B[g1, , drop = FALSE]) + B[-g1, , drop = FALSE],
          tol = qtol)$rank)
}
