# ============================================================================
# fect_mc: matrix completion (Athey et al. 2021).
#
# Parts adapted from 'fect' (MIT licence, (c) 2022 Yiqing Xu), ported to R
# in 2026: .fect_mc_iter, .fect_fe_iter, .fect_ife_iter, .fect_initial_fit
# and .fect_mc_cv_fect. See inst/COPYRIGHTS.
#
# Algorithm: iterative soft-thresholded SVD.
#
#   Y_complete = Y on control cells; Y_hat_old on treated cells.
#   repeat:
#     Y_complete = U D V^T   (full SVD of the n_units x n_periods matrix)
#     D_st = pmax(D - lambda, 0)         (soft-threshold)
#     Y_hat = U D_st V^T
#     update Y_complete: treated cells <- Y_hat[treated], control unchanged
#   until convergence (max |Y_hat - Y_hat_old| < tol).
#
# Counterfactual: Y_hat at treated cells. ATT = mean(Y - Y_hat) over treated.
#
# Picking lambda: in the reference fect package this is done by k-fold
# cross-validation over a grid. Here we accept a user-supplied lambda
# for now (default = a heuristic based on the SVD of the controls
# matrix). CV-based selection is a follow-up.
#
# The CUDA path reuses the same SVD primitive as fect_ife.
# ============================================================================


# Default lambda heuristic: a fraction of the largest singular value of
# the controls-only matrix. Conservative shrinkage; users should
# typically grid-search.
#' @keywords internal
#' @noRd
.fect_mc_default_lambda <- function(Y, M, frac = 0.1) {
  frac * .fect_mc_sigma_max(Y, M)
}


# Largest singular value of the matrix ACTUALLY being penalised, i.e. the
# residual after two-way fixed effects.
#
# The penalty must be scaled to the low-rank part, not to the level. The
# old version ran svd() on the raw outcome matrix with treated cells
# zeroed, so sigma_max -- and therefore lambda -- grew with the location
# of Y. That left the estimator level-dependent even once the fit itself
# removed fixed effects: on a known-zero DGP the ATT still drifted from
# -0.0321 to -0.0244 as a constant was added to the outcome.
#' @keywords internal
#' @noRd
.fect_mc_sigma_max <- function(Y, M) {
  Z <- Y
  obs <- !is.na(Z) & (M == 0L)
  fill <- if (any(obs)) mean(Z[obs]) else 0
  Z[M == 1L] <- NA_real_
  Z[is.na(Z)] <- fill
  R <- Z - .fect_mc_twoway(Z)
  s <- svd(R, nu = 0L, nv = 0L)
  mx <- max(s$d)
  if (!is.finite(mx) || mx <= 0) 0 else mx
}
# Cross-validated lambda selection for fect_mc.
#
# The held-out cells must look like the cells we actually have to
# predict. The treated block is a CONTIGUOUS RUN at the end of a unit's
# untreated history, so validation uses a rolling origin: for each unit,
# hold out the last `cv_nobs` untreated observations, then shift the
# origin back one period per fold.
#
# The previous version held out RANDOM SCATTERED control cells. A
# low-rank model interpolates isolated holes far more easily than it
# extrapolates a block, so scattered-hole MSE is minimised at too little
# shrinkage and the selected lambda left spurious factors in. On a DGP
# with NO factor structure, where full shrinkage is correct:
#
#   scattered CV -> lambda 3.15, keeps 3 singular values, ATT -0.031349
#   rolling CV   -> lambda 8.77, keeps 0 singular values, ATT -0.024425
#   fect                                                  ATT -0.024427
#
# Note fect works in lambda / (T * N) units, so its reported
# `lambda.cv` corresponds to `lambda * T * N` here.
#' @keywords internal
#' @noRd
.fect_mc_cv_lambda <- function(Y, M, n_grid = 10L, cv_nobs = 3L,
                                folds = 3L, tol = 1e-6, max_iter = 200L,
                                seed = 1L) {
  n_units   <- nrow(Y)
  n_periods <- ncol(Y)
  sigma_max <- .fect_mc_sigma_max(Y, M)
  if (!is.finite(sigma_max) || sigma_max <= 0) return(0.1)
  lambdas <- exp(seq(log(0.01 * sigma_max), log(sigma_max),
                     length.out = n_grid))

  # Rolling-origin hold-out sets, built once and reused for every lambda
  # so the grid is compared on identical cells.
  #
  # Only EVER-TREATED units are validated on. They are the units whose
  # counterfactuals have to be predicted, and their prediction task is
  # extrapolation past the end of a short untreated run. Never-treated
  # units have a full history, so holding out their last few periods is
  # a much easier, interpolation-like problem -- and because they are
  # usually the majority, including them dominates the MSE and selects
  # too little shrinkage. Measured against fect, with validation on all
  # units vs ever-treated only:
  #     long histories   all units lambda 0.244 -> ATT -0.027469
  #                      treated   lambda 5.257 -> ATT -0.024425  (fect -0.024427)
  #     short histories  treated   lambda 4.161 -> ATT +0.014847  (fect +0.014847)
  ever_treated <- rowSums(M == 1L, na.rm = TRUE) > 0L
  holds <- vector("list", folds)
  for (fd in seq_len(folds)) {
    idx <- integer(0)
    for (i in seq_len(n_units)) {
      if (!ever_treated[i]) next
      un <- which(M[i, ] == 0L & !is.na(Y[i, ]))
      if (length(un) < cv_nobs + fd) next
      last <- un[length(un) - (fd - 1L)]
      take <- un[un <= last & un > last - cv_nobs]
      idx <- c(idx, (take - 1L) * n_units + i)
    }
    holds[[fd]] <- idx
  }
  if (!length(unlist(holds))) return(.fect_mc_default_lambda(Y, M))

  cv_mse <- vapply(lambdas, function(lambda) {
    err <- numeric(0)
    for (fd in seq_len(folds)) {
      hold <- holds[[fd]]
      if (!length(hold)) next
      M_cv <- M
      M_cv[hold] <- 1L
      fit <- .fect_mc_fit(Y, M_cv, lambda = lambda,
                          tol = tol, max_iter = max_iter)
      e <- Y[hold] - fit$Y_hat[hold]
      err <- c(err, e[is.finite(e)])
    }
    if (length(err)) mean(err^2) else NA_real_
  }, numeric(1))

  if (all(is.na(cv_mse))) return(.fect_mc_default_lambda(Y, M))
  lambdas[which.min(cv_mse)]
}


# fect's matrix-completion fit, ported from fect 2.4.1 (MIT licence;
# src/mc.cpp inter_fe_mc -> src/ife_sub.cpp fe_ad_inter_iter with r = 1,
# force = "two-way"), in its T x N orientation. `II` is 1 on the cells the
# fit uses (observed and untreated). From Y0, each pass fills the other
# cells with the current fit, takes the grand, unit and period means of the
# filled matrix, soft-thresholds the singular values of the demeaned matrix
# divided by N T at `lambda`, and adds the two parts back up; it stops when
# the relative Frobenius change of the fit is at most `tol`, or after
# max_iter + 1 passes.
#' @keywords internal
#' @noRd
.fect_mc_iter <- function(y, Y0, II, lambda, tol, max_iter) {
  TT <- nrow(y); N <- ncol(y); nt <- N * TT
  out <- II == 0L
  fit <- fit_old <- Y0
  dif <- 1; niter <- 0L; nz <- 0L; low <- 0
  while (dif > tol && niter <= max_iter) {
    YY <- y; YY[out] <- fit[out]
    mu <- mean(YY); a <- colMeans(YY); x <- rowMeans(YY)
    FEadd <- outer(x, a, "+") - mu
    s <- svd((YY - FEadd) / nt)
    dd <- pmax(s$d - lambda, 0); nz <- sum(dd > 0)
    L <- (s$u %*% (dd * t(s$v))) * nt
    low <- sum(abs(L))
    fit <- FEadd + L
    dif <- sqrt(sum((fit - fit_old)^2)) / (sqrt(sum(fit_old^2)) + 1e-10)
    fit_old <- fit; niter <- niter + 1L
  }
  # fect's validF (ife_sub.cpp fe_ad_inter_iter): the last pass's
  # soft-thresholded part is not all zero, accu(abs()) >= 1e-10. A
  # singular value a rounding error above lambda counts in `nz`, not here.
  list(fit = fit, niter = niter, dif = dif, n_nonzero = nz, validF = low >= 1e-10)
}

# fect's fits for methods "fe" and "ife", ported from fect 2.4.1 (MIT
# licence; src/ife.cpp inter_fe_ub -> src/ife_sub.cpp fe_ad_iter for r = 0,
# fe_ad_inter_iter with mc = 0 for r > 0; force = "two-way"), in its T x N
# orientation and from .fect_initial_fit, as fect starts them.
#   "fe":  each pass fills the cells with II == 0 from the fit and takes
#          the grand, unit and period means of the filled matrix; it stops
#          when the relative Frobenius change of the fit is at most `tol`,
#          after at most 501 passes (fect's literal cap: max.iteration is
#          not read on this path).
#   "ife": the same, plus r factors of the demeaned filled matrix E: the
#          leading eigenvectors of E E' / (N T) when T < N (factors times
#          sqrt(T), loadings E' F / T), else of E' E / (N T) (loadings
#          times sqrt(N), factors E L / N); it stops when both the fit
#          and its factor part change by at most `tol` (relative Frobenius),
#          or after max_iter + 1 passes.
#' @keywords internal
#' @noRd
.fect_fe_iter <- function(y, Y0, II, tol) {
  out <- II == 0L
  fit <- fit_old <- Y0
  dif <- 1; niter <- 0L
  while (dif > tol && niter <= 500L) {
    YY <- y; YY[out] <- fit[out]
    fit <- outer(rowMeans(YY), colMeans(YY), "+") - mean(YY)
    dif <- sqrt(sum((fit - fit_old)^2)) / sqrt(sum(fit_old^2))
    if (!is.finite(dif)) dif <- 0
    fit_old <- fit; niter <- niter + 1L
  }
  list(fit = fit, niter = niter, dif = dif)
}

#' @keywords internal
#' @noRd
.fect_ife_iter <- function(y, Y0, II, r, tol, max_iter) {
  TT <- nrow(y); N <- ncol(y); nt <- N * TT
  out <- II == 0L
  fit <- fit_old <- Y0
  inter_old <- matrix(0, TT, N)
  dif <- 1; niter <- 0L
  while (dif > tol && niter <= max_iter) {
    YY <- y; YY[out] <- fit[out]
    FEadd <- outer(rowMeans(YY), colMeans(YY), "+") - mean(YY)
    E <- YY - FEadd
    if (TT < N) {
      U <- svd(tcrossprod(E) / nt, nu = r, nv = 0L)$u
      Fm <- U * sqrt(TT); Lm <- crossprod(E, Fm) / TT
    } else {
      U <- svd(crossprod(E) / nt, nu = r, nv = 0L)$u
      Lm <- U * sqrt(N); Fm <- (E %*% Lm) / N
    }
    inter <- Fm %*% t(Lm)
    fit <- FEadd + inter
    dif <- sqrt(sum((fit - fit_old)^2)) / (sqrt(sum(fit_old^2)) + 1e-10)
    n_old <- sqrt(sum(inter_old^2))
    if (n_old > 1e-10) dif <- max(dif, sqrt(sum((inter - inter_old)^2)) / n_old)
    inter_old <- inter; fit_old <- fit; niter <- niter + 1L
  }
  list(fit = fit, niter = niter, dif = dif)
}

# fect's initialFit for force = "two-way" without covariates: the
# least-squares unit-plus-period fit on the cells with II == 1
# (feols(y ~ 1 | unit + time) there), predicted on every cell; a unit or
# period without such a cell gets the mean of those cells.
#
# fect gets it from fixest, whose fixed effects stop at fixest's own
# tolerance, not at the exact solution. The EM steps then start from
# there, and at fect's default tol (1e-5) they stop after a few passes,
# so the start shows in the estimate: on unbalanced cells (a placebo
# test, missing cells) by up to 2e-7. With fixest installed (it is
# whenever fect is) the start is fixest's, as in fect; otherwise it is
# the exact least-squares fit, by alternating means.
#' @keywords internal
#' @noRd
.fect_initial_fit <- function(y, II) {
  TT <- nrow(y); N <- ncol(y)
  ctl <- which(II == 1L)
  if (length(ctl) && requireNamespace("fixest", quietly = TRUE)) {
    dr <- data.frame(y = c(y), id.1 = rep(seq_len(N), each = TT),
                     id.2 = rep(seq_len(TT), N))
    m <- tryCatch(fixest::feols(y ~ 1 | id.1 + id.2, data = dr[ctl, ],
                                fixef.rm = "none", notes = FALSE,
                                nthreads = 1L),
                  error = function(e) NULL)
    if (!is.null(m)) {
      Y0 <- matrix(stats::predict(m, newdata = dr), TT, N)
      bad <- !is.finite(Y0)
      if (any(bad)) {
        mu <- mean(y[ctl], na.rm = TRUE)
        Y0[bad] <- if (is.finite(mu)) mu else 0
      }
      return(Y0)
    }
  }
  ti <- (ctl - 1L) %% TT + 1L; ui <- (ctl - 1L) %/% TT + 1L
  yc <- y[ctl]
  fu <- factor(ui, levels = seq_len(N)); ft <- factor(ti, levels = seq_len(TT))
  a <- numeric(N); b <- numeric(TT)
  for (it in seq_len(100000L)) {
    a_old <- a; b_old <- b
    a <- as.numeric(tapply(yc - b[ti], fu, mean)); a[is.na(a)] <- 0
    b <- as.numeric(tapply(yc - a[ui], ft, mean)); b[is.na(b)] <- 0
    if (max(abs(a - a_old), abs(b - b_old)) < 1e-14) break
  }
  Y0 <- outer(b, a, "+")
  Y0[, tabulate(ui, N) == 0L] <- NA_real_
  Y0[tabulate(ti, TT) == 0L, ] <- NA_real_
  Y0[!is.finite(Y0)] <- if (length(yc)) mean(yc) else 0
  Y0
}

# fect's own cross-validation of lambda (fect 2.4.1: fect_cv() for
# method = "mc" with its defaults cv.method = "rolling", criterion =
# "mspe", cv.rule = "1se", k = 20, cv.prop = 0.1, cv.nobs = 3,
# cv.buffer = 1, nlambda = 10), so that a call without `lambda` gives
# what fect gives. Its folds are drawn from the session's random-number
# stream, as fect's are (fect sets no seed when se = FALSE): after the
# same set.seed(), the two draw the same folds.
#
#   - Grid: the singular values of the control cells' residual from
#     .fect_initial_fit, divided by N T; 9 values from the largest down
#     over 3 decades, then 0.
#   - Folds (.build_cv_mask_rolling): in each of k folds, 10% of the units
#     with at least min_T0 + cv.nobs untreated periods; for each, cv.nobs
#     consecutive periods after its first min_T0 are held out and scored,
#     the period before them and every later one are left out of the fit.
#   - Each lambda, from the largest: pooled MSPE of the held-out cells over
#     the folds, its SE the folds' spread; a lambda is the new best if it
#     beats the best by more than 1%; the search stops after three values
#     that do not, following a best. Then the 1-SE rule: the largest
#     lambda whose MSPE is within one SE of the smallest.
#   - Every fit, the folds' and the final one, is .fect_mc_iter at
#     max(tol, 1e-3) from .fect_initial_fit, as fect's.
#
# Returns NULL when no unit has enough untreated periods, else the
# selected lambda (on fect's scale) and the final fit (T x N).
#' @keywords internal
#' @noRd
.fect_mc_cv_fect <- function(Y, M, min_T0 = 5L, k = 20L, cv_prop = 0.1,
                             cv_nobs = 3L, cv_buffer = 1L, nlambda = 10L,
                             tol = 1e-3, max_iter = 1000L) {
  N <- nrow(Y); TT <- ncol(Y); nt <- N * TT
  cv_tol <- max(tol, 1e-3)
  II <- t(!is.na(Y) & M == 0L) * 1L          # fect's T x N orientation
  D  <- t(M)
  y  <- t(Y); y[is.na(y)] <- 0
  Y0 <- .fect_initial_fit(y, II)
  R <- y - Y0; R[II == 0L] <- 0
  eig <- svd(R / nt, nu = 0L, nv = 0L)$d
  lmax <- log10(max(eig)); lby <- 3 / (nlambda - 2)
  lambda <- c(10^(lmax - (seq_len(nlambda - 1L) - 1L) * lby), 0)

  # Rolling folds (fect's .build_cv_mask_rolling, seed = NULL).
  onset <- apply(D, 2L, function(v) { w <- which(v >= 1); if (length(w)) min(w) else NA })
  elig <- lapply(seq_len(N), function(j) {
    o <- which(II[, j] == 1L)
    if (!is.na(onset[j])) o <- o[o < onset[j]]
    o
  })
  units <- which(lengths(elig) >= (min_T0 + cv_nobs))
  if (!length(units)) return(NULL)
  n_s <- max(1L, as.integer(round(cv_prop * length(units))))
  folds <- vector("list", k)
  for (f in seq_len(k)) {
    smp <- if (n_s >= length(units)) units else units[sort(sample.int(length(units), n_s))]
    cv_id <- est_id <- integer(0)
    for (j in smp) {
      o <- elig[[j]]; n_o <- length(o)
      valid <- seq.int(min_T0 + 1L, n_o - cv_nobs + 1L)
      if (!length(valid)) next
      a_i <- valid[sample.int(length(valid), 1L)]
      hold <- o[a_i:(a_i + cv_nobs - 1L)]
      buf <- if (cv_buffer > 0L) o[max(1L, a_i - cv_buffer):(a_i - 1L)] else integer(0)
      drop <- if (a_i + cv_nobs <= n_o) o[(a_i + cv_nobs):n_o] else integer(0)
      base <- (j - 1L) * TT
      cv_id <- c(cv_id, base + hold, base + buf, base + drop)
      est_id <- c(est_id, base + hold)
    }
    cv_id <- sort(unique(cv_id))
    II_cv <- II; II_cv[cv_id] <- 0L
    folds[[f]] <- list(II = II_cv, est = sort(unique(est_id)),
                       Y0 = .fect_initial_fit(y, II_cv))
  }

  mspe <- rep(1e20, nlambda); se <- rep(NA_real_, nlambda)
  lam_cv <- NA_real_; brk_chk <- 0L; brk_cnt <- 0L
  for (i in seq_len(nlambda)) {
    res <- lapply(folds, function(fd) {
      fit <- .fect_mc_iter(y, fd$Y0, fd$II, lambda[i], cv_tol, max_iter)$fit
      y[fd$est] - fit[fd$est]
    })
    pooled <- mean(unlist(res)^2)
    per <- vapply(res, function(r) mean(r^2), numeric(1))
    per <- per[is.finite(per)]
    se_i <- if (length(per) > 1L) stats::sd(per) / sqrt(length(per)) else 0
    if ((min(mspe) - pooled) > 0.01 * min(mspe)) {
      lam_cv <- lambda[i]; brk_chk <- 0L; brk_cnt <- 0L
    } else if (i > 1L && identical(lam_cv, lambda[i - 1L])) {
      brk_chk <- 1L; brk_cnt <- 0L
    }
    if (brk_chk == 1L) brk_cnt <- brk_cnt + 1L
    mspe[i] <- pooled; se[i] <- se_i
    if (brk_cnt == 3L) break
  }
  # 1-SE rule (fect's .fect_apply_cv_rule, rule = "1se").
  ok <- is.finite(mspe)
  i_min <- min(which(ok & mspe == min(mspe[ok])))
  thr <- mspe[i_min] + (if (is.finite(se[i_min])) se[i_min] else 0)
  lam <- lambda[min(which(ok & mspe <= thr))]
  c(list(lambda = lam), .fect_mc_iter(y, Y0, II, lam, cv_tol, max_iter))
}


# Soft-threshold a vector: max(x - lambda, 0).
#' @keywords internal
#' @noRd
.soft_threshold <- function(x, lambda) {
  pmax(x - lambda, 0)
}


# CUDA wrapper for one soft-thresholded-SVD step. Phase-1 wiring for
# task #80: returns Y_hat (m x n) and the count of non-zero singular
# values, or NULL if anything goes wrong.
#' @keywords internal
#' @noRd
.fect_svd_softthreshold_cuda <- function(Y_complete, lambda) {
  if (!isTRUE(tryCatch(didgpu_has_cuda_support(),
                       error = function(e) FALSE))) return(NULL)
  result <- tryCatch(
    didgpu_cuda_fect_svd_softthreshold_r(Y_complete = Y_complete,
                                           lambda = lambda),
    error = function(e) NULL)
  if (is.null(result)) return(NULL)
  if (is.null(result$Y_hat)) return(NULL)
  list(Y_hat = result$Y_hat,
       n_nonzero = as.integer(result$n_nonzero %||% NA_integer_))
}
# Exact additive two-way fixed effects of a COMPLETE matrix.
#
#   FE[i, t] = rowMean_i + colMean_t - grandMean
#
# Closed form (no iteration needed once the matrix has no missing
# cells). Adding a constant c to Z raises rowMean, colMean and
# grandMean each by c, so FE rises by c + c - c = c: the residual
# Z - FE is invariant to the level, which is what makes the MC
# estimator location-invariant.
#' @keywords internal
#' @noRd
.fect_mc_twoway <- function(Z) {
  gm <- mean(Z)
  a  <- rowMeans(Z) - gm
  x  <- colMeans(Z) - gm
  outer(a, rep(1, ncol(Z))) + outer(rep(1, nrow(Z)), x) + gm
}


# MC fit: two-way fixed effects PLUS an iterative soft-thresholded SVD
# of the residual.
#
# Athey et al. (2021) estimate Y = L + unit FE + time FE, penalising the
# nuclear norm of L ALONE. Penalising the raw outcome matrix instead
# shrinks the level, so the imputed counterfactual is biased toward zero
# and ATT = mean(Y - Y_hat) over treated cells inherits the units' level.
# That made the estimator depend on the location of Y: on a known-zero
# DGP, adding 100 to the outcome moved the reported ATT from +0.27 to
# +2.55, while fe, ife and fect::fect all returned -0.024 at every level.
# On a positive, trending outcome it manufactured large, monotonically
# rising, significant effects where fe and ife both found a null.
#
# Each iteration therefore:
#   1. takes two-way fixed effects off the current complete matrix,
#   2. soft-thresholds the SVD of the RESIDUAL,
#   3. adds the fixed effects back to form Y_hat,
#   4. re-imputes the treated cells from Y_hat.
#
# `use_cuda_svd`: when TRUE the SVD + soft-threshold step runs on the GPU
# via .fect_svd_softthreshold_cuda, applied to the residual so the GPU and
# host paths stay numerically identical. If any CUDA call fails, the
# function silently switches back to host svd() for the rest of the fit.
#' @keywords internal
#' @noRd
.fect_mc_fit <- function(Y, M, lambda = NULL, tol = 1e-5, max_iter = 500L,
                          use_cuda_svd = FALSE) {
  n_units   <- nrow(Y)
  n_periods <- ncol(Y)
  if (is.null(lambda)) lambda <- .fect_mc_default_lambda(Y, M)

  # Initialise Y_complete: control cells = Y, treated cells seeded from
  # the two-way fit on the controls so the first residual is sensible.
  Y_complete <- Y
  obs <- !is.na(Y_complete) & (M == 0L)
  seed_fill <- if (any(obs)) mean(Y_complete[obs]) else 0
  Y_complete[M == 1L] <- NA_real_
  Y_complete[is.na(Y_complete)] <- seed_fill

  Y_hat <- matrix(seed_fill, n_units, n_periods)
  prev_Y_hat <- Y_hat
  n_nz <- 0L
  delta <- NA_real_

  for (iter in seq_len(max_iter)) {
    FE <- .fect_mc_twoway(Y_complete)
    R  <- Y_complete - FE

    L_new <- NULL
    if (use_cuda_svd) {
      cuda_res <- .fect_svd_softthreshold_cuda(R, lambda)
      if (!is.null(cuda_res)) {
        L_new <- cuda_res$Y_hat
        n_nz  <- cuda_res$n_nonzero
      } else {
        use_cuda_svd <- FALSE   # disable for remainder of fit
      }
    }
    if (is.null(L_new)) {
      s <- svd(R)
      D_st <- .soft_threshold(s$d, lambda)
      nz <- D_st > 0
      n_nz <- sum(nz)
      if (any(nz)) {
        L_new <- s$u[, nz, drop = FALSE] %*%
                 diag(D_st[nz], sum(nz), sum(nz)) %*%
                 t(s$v[, nz, drop = FALSE])
      } else {
        L_new <- matrix(0, n_units, n_periods)
      }
    }

    Y_hat <- FE + L_new
    # Re-impute the treated cells; control cells keep their observed
    # values, and genuinely missing control cells follow Y_hat too.
    Y_complete[M == 1L] <- Y_hat[M == 1L]
    miss <- is.na(Y) & (M == 0L)
    if (any(miss)) Y_complete[miss] <- Y_hat[miss]

    delta <- max(abs(Y_hat - prev_Y_hat))
    prev_Y_hat <- Y_hat
    if (is.finite(delta) && delta < tol) break
  }

  list(Y_hat = Y_hat, lambda = lambda,
       iter = iter, delta = delta,
       converged = isTRUE(is.finite(delta) && delta < tol),
       n_nonzero_singular = as.integer(n_nz))
}



# Compute ATT + per-event-time effects from a fitted MC model.
#' @keywords internal
#' @noRd
.fect_mc_compute_att <- function(Y, M, fit, event_time, effects = NULL) {
  n_units   <- nrow(Y)
  n_periods <- ncol(Y)
  Y_hat <- fit$Y_hat
  residual <- Y - Y_hat
  treated_mask <- (M == 1L) & !is.na(Y) & !is.na(Y_hat)
  ate <- mean(residual[treated_mask], na.rm = TRUE)
  n_treated <- sum(treated_mask)

  ev_results <- .fect_event_effects(residual, treated_mask, event_time, effects)

  list(ate = ate, n_treated = n_treated,
       Y_hat = Y_hat, residual = residual,
       per_event = ev_results)
}


# Per-iter mc fit.
#' @keywords internal
#' @noRd
.fect_mc_one_iter <- function(df, args, iter_seed) {
  df_use <- if (iter_seed == 0L) df else .fect_boot_resample(df, args, iter_seed - args$boot_off)
  mats <- .fect_build_matrices(df_use, args$outcome, args$group,
                                 args$time, args$treatment)
  t0 <- Sys.time()
  # mc ALWAYS runs fect's own fit on the CPU, as fe and ife do. The CUDA
  # path (cuSOLVER soft-thresholded SVD) drives the older solver
  # .fect_mc_fit, not fect's iteration: on 2500-4000 units x 60-100
  # periods its estimates were 2e-7 to 7e-7 from fect's, and it took 3-7 s
  # against 0.4-0.6 s. The kernel stays for direct use and testing.
  use_cuda <- FALSE
  # Lambda selection: if user passed one, use it directly. Otherwise,
  # cross-validate on iter 0 (the point estimate) and reuse that lambda
  # for all bootstrap iters — full CV per bootstrap iter would be
  # prohibitively expensive.
  # `lambda` is on fect's scale throughout (fect soft-thresholds the
  # singular values of the demeaned matrix divided by N T); the old solver
  # .fect_mc_fit, still used on the GPU, takes it times N T.
  nt <- nrow(mats$Y) * ncol(mats$Y)
  cv <- NULL
  lam <- if (!is.null(args$lambda)) {
    args$lambda
  } else {
    cached <- attr(df, "didgpu_mc_lambda_cv")
    if (!is.null(cached)) {
      cached
    } else if (iter_seed == 0L) {
      # CV on the point-estimate panel, as fect does it (.fect_mc_cv_fect),
      # whose final fit is then the estimate, as in fect; the old
      # rolling-origin CV where fect's cannot run (no unit with enough
      # untreated periods).
      # fect draws the folds from the session RNG, except that with
      # standard errors (se = TRUE) and a seed it first sets the seed:
      # set.seed(seed), then registerDoRNG(seed), which leaves the same
      # state, on its default parallel path (set.seed(seed + 1) with
      # parallel = FALSE). didgpu drew from the session in both cases, so
      # a seeded bootstrap fit could pick another lambda than fect's.
      if (isTRUE(args$bootstrap_reps > 0L) && !is.null(args$seed))
        set.seed(args$seed)
      cv <- .fect_mc_cv_fect(mats$Y, mats$M, min_T0 = args$min_T0 %||% 5L,
                             tol = args$tol %||% 1e-5,
                             max_iter = args$max_iter %||% 1000L)
      # fect's replicate streams start from the state its CV leaves.
      if (isTRUE(args$bootstrap_reps > 0L) && !is.null(args$seed) &&
          exists(".Random.seed", envir = globalenv(), inherits = FALSE))
        data.table::setattr(df, "didgpu_boot_rng", get(".Random.seed", envir = globalenv()))
      # No unit with min_T0 + cv_nobs untreated periods: fect stops (its
      # .build_cv_mask_rolling); didgpu ran a rolling-origin CV of its own
      # and reported a lambda and an estimate fect does not give.
      if (is.null(cv))
        stop(sprintf(paste0(".build_cv_mask_rolling: no eligible units have ",
                            "enough observations (need >= min.T0 + cv.nobs = %d). ",
                            "Pass `lambda` to fit without cross-validation."),
                     as.integer((args$min_T0 %||% 5L) + 3L)), call. = FALSE)
      l <- cv$lambda
      data.table::setattr(df, "didgpu_mc_lambda_cv", l)
      l
    } else {
      .fect_mc_default_lambda(mats$Y, mats$M) / nt
    }
  }
  fit <- if (use_cuda) {
    .fect_mc_fit(mats$Y, mats$M, lambda = lam * nt,
                 tol = args$tol %||% 1e-5,
                 max_iter = args$max_iter %||% 500L,
                 use_cuda_svd = TRUE)
  } else {
    if (is.null(cv)) {
      y <- t(mats$Y); II <- t(!is.na(mats$Y) & mats$M == 0L) * 1L
      y[is.na(y)] <- 0
      # fect refits a bootstrap replicate with hasF = validF of the point
      # fit (fect_boot -> fect_mc): when that kept no singular value, the
      # replicate is the two-way fixed-effects fit (inter_fe_mc with
      # hasF = 0, which is fect's "fe" iteration). didgpu refitted the
      # penalised model, which could keep a factor, so its SEs differed.
      if (iter_seed != 0L && identical(attr(df, "didgpu_mc_validF"), FALSE)) {
        f0 <- .fect_fe_iter(y, .fect_initial_fit(y, II), II, tol = args$tol %||% 1e-5)
        cv <- list(fit = f0$fit, niter = f0$niter, dif = f0$dif, n_nonzero = 0L)
      } else {
        cv <- .fect_mc_iter(y, .fect_initial_fit(y, II), II, lam,
                            tol = args$tol %||% 1e-5,
                            max_iter = args$max_iter %||% 500L)
      }
    }
    if (iter_seed == 0L)
      data.table::setattr(df, "didgpu_mc_validF", isTRUE(cv$validF %||% (cv$n_nonzero > 0L)))
    # A cross-validated fit stops at fect's CV tolerance, max(tol, 1e-3).
    ftol <- if (is.null(args$lambda) && iter_seed == 0L && !is.null(cv$lambda))
      max(args$tol %||% 1e-5, 1e-3) else (args$tol %||% 1e-5)
    list(Y_hat = t(cv$fit), lambda = lam * nt, iter = cv$niter,
         delta = cv$dif, tol = ftol,
         converged = isTRUE(is.finite(cv$dif) && cv$dif <= ftol),
         n_nonzero_singular = as.integer(cv$n_nonzero))
  }
  res <- .fect_mc_compute_att(mats$Y, mats$M, fit, mats$event_time,
                           effects = args$effects)
  wall <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

  n_eff_effects <- if (is.null(res$per_event)) integer(0)
                    else res$per_event$n_eff
  n_inc_effects <- if (is.null(res$per_event)) integer(0)
                    else res$per_event$n_switchers
  effects_vec <- if (is.null(res$per_event)) numeric(0)
                  else res$per_event$effects

  list(
    effects        = effects_vec,
    ate            = res$ate,
    placebos       = numeric(0),
    n_effects      = length(effects_vec),
    n_placebos     = 0L,
    n_inc_effects  = n_inc_effects,
    n_inc_placebos = integer(0),
    n_eff_effects  = n_eff_effects,
    n_eff_placebos = integer(0),
    iter_seed      = as.integer(iter_seed),
    wall_seconds   = wall,
    backend        = if (use_cuda) "cuda" else "r",
    fect_method    = "mc",
    fect_iter      = fit$iter,
    fect_delta     = fit$delta,
    fect_lambda    = fit$lambda / nt,   # on fect's scale, as `lambda`
    fect_tol       = fit$tol %||% (args$tol %||% 1e-5),
    fect_n_nonzero = fit$n_nonzero_singular,
    fect_boot_rng  = if (iter_seed == 0L) attr(df, "didgpu_boot_rng"),
    fect_validF    = if (iter_seed == 0L) attr(df, "didgpu_mc_validF")
  )
}
