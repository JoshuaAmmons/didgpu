# ============================================================================
# fect_fe: counterfactual ATT via two-way fixed effects.
#
# Algorithm (Liu, Wang & Xu 2024, simplified):
#   1. Build the (n_units x n_periods) outcome matrix Y and treatment
#      mask M (1 = treated, 0 = control).
#   2. Fit alpha_i (unit FE) + xi_t (time FE) on CONTROL cells only,
#      by iterative demeaning:
#         repeat:
#           Y_c = Y with M = 1 cells masked out
#           alpha_i = mean(Y_c[i, ] - xi_t,  na.rm = TRUE)
#           xi_t    = mean(Y_c[, t] - alpha_i, na.rm = TRUE)
#         until alpha + xi changes < tol.
#   3. Predict Y_hat[i, t] = alpha_i + xi_t for treated cells.
#   4. ATT = mean of (Y[i, t] - Y_hat[i, t]) over treated cells.
#   5. Per-event-time effects: ATT split by (t - F_g).
#
# This is the simplest fect estimator. The two harder ones — ife
# (interactive fixed effects, Bai 2009) and mc (matrix completion,
# Athey et al. 2021) — both reduce to the same primitive (iterative
# soft-thresholded SVD on the controls matrix), which is what the GPU
# path is for: dense SVD on the GPU via cuSOLVER's batched SVDJ.
#
# The CUDA kernel for the demeaning step is in src/cuda_fect_fe.cu
# (scaffolded; compiles when nvcc + headers are present).
# ============================================================================


# Reshape a long panel (one row per (group, time)) into wide matrices
# Y and M used by the fect kernel.
#' @keywords internal
#' @noRd
.fect_build_matrices <- function(df, outcome, group, time, treatment) {
  d <- data.table::as.data.table(df)
  # Resolve the column vectors BEFORE subsetting. `[.data.table` evaluates
  # its `i` expression with the table's COLUMNS in scope, so a user column
  # named `outcome` / `group` / `time` / `treatment` shadows the argument
  # holding that column's NAME and get() receives a vector instead of a
  # string: "invalid first argument" for a numeric column, "first argument
  # has length > 1" for a character one. Ordinary analysis frames carry
  # columns with exactly these names.
  .didgpu_keep <- !is.na(d[[group]]) & !is.na(d[[time]])
  d <- d[.didgpu_keep, ]
  data.table::setorderv(d, c(group, time))
  units   <- sort(unique(d[[group]]))
  periods <- sort(unique(d[[time]]))
  n_units   <- length(units)
  n_periods <- length(periods)
  Y <- matrix(NA_real_, n_units, n_periods,
              dimnames = list(as.character(units), as.character(periods)))
  M <- matrix(0L, n_units, n_periods,
              dimnames = list(as.character(units), as.character(periods)))
  # Vectorised fill: build row / col indices once.
  ri <- match(d[[group]], units)
  ci <- match(d[[time]],  periods)
  idx <- ri + (ci - 1L) * n_units
  Y[idx] <- as.numeric(d[[outcome]])
  M[idx] <- as.integer(d[[treatment]] > 0)
  M[is.na(M)] <- 0L
  known <- matrix(FALSE, n_units, n_periods)
  known[idx] <- TRUE
  # fect's I.D: the treatment is observed (rows without an outcome included).
  dobs <- matrix(FALSE, n_units, n_periods)
  dobs[idx[!is.na(d[[treatment]])]] <- TRUE
  # A period's effect is identified only by its untreated observations, so
  # fect leaves out the periods without any ("There are not any observations
  # under control").
  no_control <- colSums(M == 0L & !is.na(Y)) == 0L
  if (any(no_control)) {
    Y <- Y[, !no_control, drop = FALSE]
    M <- M[, !no_control, drop = FALSE]
    known <- known[, !no_control, drop = FALSE]
    dobs <- dobs[, !no_control, drop = FALSE]
  }
  list(Y = Y, M = M, event_time = .fect_event_time(M, known), units = units, dobs = dobs,
       periods = periods[!no_control], periods_dropped = periods[no_control])
}


# fect's event time (its get_term()), for every cell: 1, 2, ... in the periods
# of a treated spell, ..., -1, 0 in the untreated periods before one, NA in a
# spell that was under way at the unit's first period and after the last one. A
# period the unit is not seen in takes the status of the one before.
#' @keywords internal
#' @noRd
.fect_event_time <- function(M, known) {
  n_periods <- ncol(M)
  E <- matrix(NA_integer_, nrow(M), n_periods)
  if (!n_periods) return(E)
  S <- M
  S[!known] <- NA_integer_
  for (t in seq_len(n_periods)[-1L]) {
    gap <- is.na(S[, t])
    S[gap, t] <- S[gap, t - 1L]
    start <- which(S[, t] == 1L & S[, t - 1L] == 0L)
    stay  <- which(S[, t] == 1L & S[, t - 1L] == 1L)
    E[start, t] <- 1L
    E[stay, t]  <- E[stay, t - 1L] + 1L
  }
  for (t in rev(seq_len(n_periods - 1L))) {
    last <- which(S[, t] == 0L & S[, t + 1L] == 1L)
    more <- which(S[, t] == 0L & S[, t + 1L] == 0L)
    E[last, t] <- 0L
    E[more, t] <- E[more, t + 1L] - 1L
  }
  E
}


# Are all the cells in `want` predicted from data that can be compared? `fit`
# marks the cells the model is fitted on. Units and periods that no chain of such
# cells links have levels of their own, and an estimate across them is whatever
# the starting values give. 'fect' says nothing then.
#' @keywords internal
#' @noRd
.fect_warn_unlinked <- function(fit, want) {
  unit <- seq_len(nrow(fit))
  n_t <- ncol(fit)
  at <- which(fit, arr.ind = TRUE)
  if (!nrow(at) || !any(want)) return(invisible(NULL))
  repeat {
    period <- rep(Inf, n_t)
    m <- tapply(unit[at[, 1L]], at[, 2L], min)
    period[as.integer(names(m))] <- m
    new <- unit
    m <- tapply(period[at[, 2L]], at[, 1L], min)
    new[as.integer(names(m))] <- m
    if (identical(as.numeric(new), as.numeric(unit))) break
    unit <- new
  }
  w <- which(want, arr.ind = TRUE)
  off <- sum(unit[w[, 1L]] != period[w[, 2L]])
  if (off > 0L) {
    warning("The untreated observations fall into groups of units and periods ",
            "with nothing in common, so ", off, " of the ", nrow(w),
            " effects that are averaged are not identified. The estimate is ",
            "arbitrary.", call. = FALSE)
  }
  invisible(NULL)
}


# Mean residual of the treated cells at event times 1..effects.
#' @keywords internal
#' @noRd
.fect_event_effects <- function(residual, treated_mask, event_time, effects) {
  if (is.null(effects) || effects < 1L) return(NULL)
  eff <- rep(NA_real_, effects)
  n_eff <- integer(effects)
  for (k in seq_len(effects)) {
    cells <- which(treated_mask & event_time == k)
    n_eff[k] <- length(cells)
    if (length(cells)) eff[k] <- mean(residual[cells])
  }
  list(effects = eff, n_eff = n_eff, n_switchers = n_eff)
}


# Iterative two-way demeaning on the controls-only matrix.
# Returns (alpha, xi) such that Y_hat[i, t] = alpha[i] + xi[t].
#' @keywords internal
#' @noRd
.fect_fe_fit <- function(Y, M, tol = 1e-5, max_iter = 500L) {
  n_units   <- nrow(Y)
  n_periods <- ncol(Y)
  # Mask treated cells with NA so they're ignored.
  Y_c <- Y
  Y_c[M == 1L] <- NA_real_

  alpha <- numeric(n_units)
  xi    <- numeric(n_periods)
  prev_loss <- Inf

  for (iter in seq_len(max_iter)) {
    # Update alpha: row mean of (Y_c - xi) over non-NA cells.
    # Vectorised: subtract xi column-wise, then rowMeans with na.rm.
    R <- Y_c - matrix(xi, n_units, n_periods, byrow = TRUE)
    alpha_new <- rowMeans(R, na.rm = TRUE)
    # If a unit has 0 controls (all post-treatment), rowMeans returns NaN.
    alpha_new[is.nan(alpha_new)] <- 0

    # Update xi: column mean of (Y_c - alpha).
    R <- Y_c - matrix(alpha_new, n_units, n_periods, byrow = FALSE)
    xi_new <- colMeans(R, na.rm = TRUE)
    xi_new[is.nan(xi_new)] <- 0

    # Convergence: max abs change in alpha + xi.
    delta <- max(max(abs(alpha_new - alpha)), max(abs(xi_new - xi)))
    alpha <- alpha_new
    xi    <- xi_new

    # Numerical loss for diagnostic: sum of squared control residuals.
    resid <- Y_c - alpha - matrix(xi, n_units, n_periods, byrow = TRUE)
    loss <- sum(resid^2, na.rm = TRUE)

    # Convergence is judged on the PARAMETERS. There used to be a second
    # break here on abs(loss - prev_loss) < tol, but `loss` is a SUM of
    # squared residuals, so its absolute change falls below a tol meant
    # for parameter units long before alpha and xi have settled. It fired
    # first in practice: on a 60x10 panel the fit exited after 6
    # iterations with delta = 2.0e-04, twenty times the requested 1e-05,
    # and reported itself done. That early exit is what kept method "fe"
    # 3.3e-05 away from fect::fect at default settings.
    prev_loss <- loss
    if (delta < tol) break
  }

  attr(alpha, "iter")  <- iter
  attr(alpha, "delta") <- delta
  list(alpha = alpha, xi = xi, iter = iter, delta = delta)
}


# Compute per-event-time ATT from a fitted (alpha, xi) and the panel.
# Returns a list with overall ATT, per-event-time ATT, sample sizes.
#' @keywords internal
#' @noRd
.fect_compute_att <- function(Y, M, fit, event_time, effects = NULL) {
  alpha <- fit$alpha
  xi    <- fit$xi
  Y_hat <- alpha + matrix(xi, nrow(Y), ncol(Y), byrow = TRUE)
  residual <- Y - Y_hat   # = Y - Y(0)_hat, this IS the treatment effect estimate
  # Overall ATT: mean of residual over treated cells.
  treated_mask <- (M == 1L) & !is.na(Y) & !is.na(Y_hat)
  ate <- mean(residual[treated_mask], na.rm = TRUE)
  n_treated <- sum(treated_mask)

  ev_results <- .fect_event_effects(residual, treated_mask, event_time, effects)

  list(ate = ate,
       n_treated = n_treated,
       Y_hat = Y_hat,
       residual = residual,
       per_event = ev_results)
}


# R-side implementation of one fect_fe fit (one bootstrap iter).
# Returns a list with the same shape as a didgpu cell: ate, effects,
# n_eff_effects, etc.
#' @keywords internal
#' @noRd
.fect_fe_one_iter <- function(df, args, iter_seed) {
  df_use <- if (iter_seed == 0L) df else .fect_boot_resample(df, args, iter_seed - args$boot_off)
  mats <- .fect_build_matrices(df_use, args$outcome, args$group,
                                 args$time, args$treatment)
  t0 <- Sys.time()
  # Backend dispatch: CUDA if available + requested AND the matrix is
  # large enough to amortise GPU overhead. The fect_fe kernel does a
  # per-iteration D2H copy for its convergence check, so it has the
  # same small-matrix pathology as the SVD path (see BENCHMARKS.md);
  # the size gate keeps backend = "cuda" from ever being slower than
  # the R demeaning loop.
  # Like ife, fe ALWAYS runs fect's own fit on the CPU. The CUDA kernel
  # (src/cuda_fect_fe.cu) demeans with its own start and stopping rule, so
  # at fect's tol it stops elsewhere: on 2500-4000 units x 60-100 periods
  # its estimates were 5e-7 to 1e-6 from fect's, which the CPU fit matches
  # to 1e-13, and it was no faster (0.4-3.6 s against 0.5 s). The kernel
  # stays for direct use and testing.
  use_cuda <- FALSE
  # A kernel that fails on the device (e.g. out of memory on a shared
  # GPU) falls back to the CPU fit, which computes the same thing.
  cuda_res <- if (use_cuda) tryCatch(
    didgpu_cuda_fect_fe_r(mats$Y, mats$M,
                          tol = args$tol %||% 1e-5,
                          max_iter = args$max_iter %||% 500L),
    error = function(e) {
      if (!grepl("CUDA fect_fe kernel failed", conditionMessage(e), fixed = TRUE)) stop(e)
      if (iter_seed == 0L) {
        message("[didgpu] ", conditionMessage(e), .cuda_error_hint(conditionMessage(e)),
                "; computing this fit on the CPU instead.")
      }
      NULL
    }) else NULL
  if (!is.null(cuda_res)) {
    fit <- list(alpha = cuda_res$alpha,
                xi = cuda_res$xi,
                iter = cuda_res$iter,
                delta = cuda_res$delta)
    res <- .fect_compute_att(mats$Y, mats$M, fit,
                             mats$event_time, effects = args$effects)
  } else {
    # fect's own fit (.fect_fe_iter), so that a call gives fect's numbers
    # at the same tol.
    y <- t(mats$Y); II <- t(!is.na(mats$Y) & mats$M == 0L) * 1L
    y[is.na(y)] <- 0
    it <- .fect_fe_iter(y, .fect_initial_fit(y, II), II, tol = args$tol %||% 1e-5)
    fit <- list(Y_hat = t(it$fit), iter = it$niter, delta = it$dif)
    res <- .fect_mc_compute_att(mats$Y, mats$M, fit,
                                mats$event_time, effects = args$effects)
  }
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
    fect_method    = "fe",
    fect_iter      = fit$iter,
    fect_delta     = fit$delta
  )
}
