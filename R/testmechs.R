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
#' @param df A data.frame. Cross-sectional; one row per observation. Rows with
#'   a missing `d`, `m` or `y` are left out.
#' @param d Character. Column name of the binary treatment (0/1).
#' @param m Character. Column name of the mediator: numeric, with at least two
#'   levels, in the order in which the treatment can move it.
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
#'   `d_y` (values of the outcome) and `n`.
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
  if (!is.numeric(M)) stop("`", m, "` must be numeric.")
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

  # P(Y = y, M = k | D = d) and the influence function of each, y within k.
  cell <- (M - 1L) * d_y + Y
  hit <- matrix(0, n, K * d_y)
  hit[cbind(seq_len(n), cell)] <- 1
  arm <- function(v) {
    i <- as.numeric(D) == v
    p <- colMeans(hit[i, , drop = FALSE])
    list(p = p, IF = i * sweep(hit, 2L, p) * (n / sum(i)))
  }
  a0 <- arm(0)
  a1 <- arm(1)
  cl <- if (is.null(cluster)) NULL else df[[cluster]][use]
  vcov_of <- function(IF) {
    if (!is.null(cl)) IF <- rowsum(IF, cl) * (length(unique(cl)) / n)
    stats::cov(IF) / nrow(IF)
  }

  res <- if (K == 2L) {
    low <- seq_len(d_y)
    sgn <- rep(c(1, -1), each = d_y)           # D takes from M = 1, adds to M = 2
    .cox_shi_simple(sgn * (a1$p - a0$p),
                    vcov_of(sweep(a1$IF - a0$IF, 2L, sgn, `*`)), alpha)
  } else {
    to_m <- diag(K)[rep(seq_len(K), each = d_y), ]   # cells -> levels of M
    moments <- function(x0, x1) {
      m0 <- x0 %*% to_m
      m1 <- x1 %*% to_m
      cbind(m0, m1, -m0, -m1, x1 - x0)
    }
    .cox_shi_nuisance(as.numeric(moments(t(a0$p), t(a1$p))),
                      vcov_of(moments(a0$IF, a1$IF)), K, d_y, alpha)
  }
  c(res, list(method = "CS", K = K, d_y = d_y, n = n))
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
  e <- eigen((sigma + t(sigma)) / 2, symmetric = TRUE)
  A <- diag(length(Y))
  b <- rep(0, length(Y))
  x <- Y
  if (min(e$values) < tol) {
    # Only the part that varies: A x - b = Y, with x = t(A) Y.
    i <- which(e$values > tol)
    if (!length(i)) stop("The cell probabilities do not vary.", call. = FALSE)
    A <- e$vectors[, i, drop = FALSE]
    x <- as.numeric(crossprod(A, Y))
    b <- as.numeric(A %*% x) - Y
    sigma <- diag(e$values[i], length(i))
  }
  inv <- solve(sigma)
  qp <- quadprog::solve.QP(2 * inv, 2 * inv %*% x, -t(A), -b)
  gap <- x - qp$solution
  stat <- sum(gap * (inv %*% gap))
  slack <- as.numeric(A %*% qp$solution) - b
  binding <- abs(slack) < 1e-5
  dof <- sum(binding)
  if (dof == 0L) {
    return(list(reject = FALSE, test_stat = stat, cv = 0, pval = 1, df = 0L))
  }
  scale <- 1
  V <- A %*% sigma %*% t(A)
  # A cell that is empty with and without treatment always binds, but has no
  # variance to refine with ('TestMechs' divides two rounding errors there).
  if (dof == 1L && V[binding, binding] > 1e-10 * max(diag(V))) {
    s <- sqrt(V[binding, binding])
    den <- s * sqrt(diag(V)) - V[, binding]
    ok <- !binding & den > 0
    if (any(ok)) scale <- 2 * stats::pnorm(min((-s * slack / den)[ok]))
  }
  cv <- stats::qchisq(1 - alpha * scale, dof)
  list(reject = stat > cv, test_stat = stat, cv = cv,
       pval = min(1, stats::pchisq(stat, dof, lower.tail = FALSE) / scale),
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
  x <- as.numeric(crossprod(B, beta))
  shift <- as.numeric(B %*% x) - beta
  inv <- diag(1 / e$values[i], length(i))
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
  stat <- sum((x - x0) * (inv %*% (x - x0)))
  x0[abs(x0) < tol] <- 0

  # Degrees of freedom (Cox & Shi 2023, section A.3.1): which inequalities hold
  # with equality whatever the nuisance parameters.
  done <- function(dof) {
    cv <- stats::qchisq(1 - alpha, dof)
    list(reject = dof > 0L && stat > cv, test_stat = stat, cv = cv,
         pval = if (dof > 0L) stats::pchisq(stat, dof, lower.tail = FALSE) else 1,
         df = dof)
  }
  lp <- function(obj, mat, rhs) {
    Rglpk::Rglpk_solve_LP(obj, mat, rep("==", nrow(mat)), rhs)
  }
  gap <- shift - as.numeric(B %*% x0)
  base <- rbind(t(A), rep(1, n_ineq))
  v <- lp(gap, base, c(rep(0, n_nuis), 1))
  if (v$status != 0 || v$optimum >= 5e-5) return(done(0L))
  never <- vapply(seq_len(n_ineq), function(j) {
    s <- lp(-(seq_len(n_ineq) == j), rbind(t(A), gap, rep(1, n_ineq)),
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
