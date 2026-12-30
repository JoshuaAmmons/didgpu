# ============================================================================
# Robustness diagnostics for fect estimators.
#
# Two diagnostics, both standard in the fect / HonestDiD literature:
#
# 1. Placebo tests (`didgpu_fect_placebo`):
#    Refit the fect estimator pretending the M pre-treatment periods
#    immediately before F_g are "treated." If the estimated effect at
#    those PLACEBO cells is significantly different from zero, the
#    parallel-trends / no-anticipation assumption is suspect.
#
#    Output: per-placebo-horizon effect, SE, joint test p-value across
#    all placebos. Standard interpretation: small p-values are bad
#    (reject parallel trends); large p-values are reassuring but NOT
#    a proof.
#
# 2. Equivalence tests (`didgpu_fect_equivalence`):
#    Reverse the testing logic. Instead of H0: effect = 0, test
#    H0: |effect| > delta for a user-supplied tolerance delta.
#    REJECTING this null lets us conclude the placebo deviation is
#    below delta — i.e., the panel passes the user's bar for "close
#    enough to parallel trends."
#
#    Output: per-placebo-horizon equivalence p-value at the chosen
#    delta; an inverted-CI version reports the smallest delta at which
#    the panel passes.
#
# Both diagnostics share the placebo-fitting machinery defined here.
# ============================================================================


#' Placebo (pre-treatment) test for a fect model, as fect(placeboTest = TRUE)
#'
#' Leaves the last `n_placebos` periods before treatment out of the fit,
#' together with the treated ones, and predicts them from the rest, as
#' `fect(placeboTest = TRUE)` does. The effects in those periods should be
#' close to zero if the identifying assumption holds.
#'
#' Units with fewer than `min_T0` untreated periods besides the ones under test
#' are left out, so units treated early do not take part.
#'
#' @param df A panel data.frame (the same one used to fit).
#' @param outcome,group,time,treatment Column names.
#' @param method One of `"fe"`, `"ife"`, `"mc"`.
#' @param n_placebos Integer. Number of pre-treatment placebos to test
#'   per unit. Default `3L`. Equivalent to the `placebo` option in the
#'   fect package.
#' @param r,lambda,tol,max_iter Method-specific args forwarded to the
#'   underlying fit (see [didgpu_fect()]); defaults are fect's. As in
#'   `fect(placeboTest = TRUE)`, `"mc"` needs a `lambda`: there is no
#'   cross-validation in a placebo test.
#' @param bootstrap_reps Integer. Number of bootstrap replicates for
#'   SE estimation. Default `0L` = no bootstrap, SEs are NA.
#' @param seed Integer. Bootstrap seed.
#' @param backend Not used: the placebo fits run on the CPU, as
#'   [didgpu_fect()]'s do. Kept for compatibility.
#' @param min_T0 Minimum number of untreated periods a unit needs outside
#'   the placebo periods. The default is that of [didgpu_fect()]: 1 for
#'   `"fe"`, 5 for `"ife"` and `"mc"`.
#' @return A data.frame with one row per placebo horizon: `horizon`
#'   (negative, -1 = the period just before treatment), `estimate`,
#'   `se`, `p_value` (test of H0: estimate = 0), `n_cells` (the cells it
#'   averages), plus a `joint_p`
#'   attribute giving the joint p-value across all placebos.
#'
#' @examples
#' p <- didgpu_simulate_panel(n_units = 60L, n_periods = 12L,
#'                             tau_profile = c(0.5, 1.0), seed = 17L)
#' pl <- didgpu_fect_placebo(p, "Y", "unit", "period", "D",
#'                            method = "fe", n_placebos = 2L)
#' pl
#'
#' @export
didgpu_fect_placebo <- function(
    df, outcome, group, time, treatment,
    method = c("fe", "ife", "mc"),
    n_placebos = 3L,
    r = 2L, lambda = NULL,
    tol = 1e-5, max_iter = 5000L,
    bootstrap_reps = 0L, seed = 1L,
    backend = "auto", min_T0 = NULL) {

  method <- match.arg(method)
  n_placebos <- as.integer(n_placebos)
  stopifnot(n_placebos >= 1L)

  min_T0 <- .fect_min_T0(min_T0, method)
  df <- .fect_drop_units(df, outcome, group, time, treatment, min_T0)$df

  # One placebo fit, as fect(placeboTest = TRUE): the last `n_placebos` periods
  # before treatment leave the fit together with the treated ones, and their
  # residuals are the placebo effects. A unit left with fewer than min_T0
  # periods goes too; its level could only come from the periods under test.
  # fect(placeboTest = TRUE) has no cross-validation: "mc" needs a lambda.
  if (method == "mc" && is.null(lambda)) {
    stop("Placebo test cannot be performed while doing cross-validation.",
         call. = FALSE)
  }
  validF <- TRUE
  placebo_fit <- function(data, point = FALSE, boot = FALSE) {
    none <- list(estimate = rep(NA_real_, n_placebos),
                 n_cells = integer(n_placebos))
    mats <- .fect_build_matrices(data, outcome, group, time, treatment)
    horizon <- mats$event_time - 1L               # -1: the last one before
    held <- mats$M == 0L & !is.na(horizon) & horizon >= -n_placebos
    left <- mats$M == 0L & !is.na(mats$Y) & !held
    keep <- rowSums(left) >= min_T0
    ever <- rowSums(mats$M) > 0L
    if (!any(keep & ever)) {
      if (point) stop("All treated units have been removed in the placebo ",
                      "test. Use a smaller n_placebos.", call. = FALSE)
      return(none)
    }
    if (any(colSums(left[keep, , drop = FALSE]) == 0L)) {
      if (point) stop("Some periods have no untreated observation left. Use a ",
                      "smaller n_placebos.", call. = FALSE)
      return(none)
    }
    Y <- mats$Y[keep, , drop = FALSE]
    held <- held[keep, , drop = FALSE]
    horizon <- horizon[keep, , drop = FALSE]
    out <- 1L * (held | mats$M[keep, , drop = FALSE] == 1L)
    if (point) .fect_warn_unlinked(out == 0L & !is.na(Y), held & !is.na(Y))
    # fect's own fits from fect's starting fit (see .fect_fe_iter), with
    # `lambda` on fect's scale.
    y <- t(Y); II <- t(out == 0L & !is.na(Y)) * 1L
    y[is.na(y)] <- 0
    Y0 <- .fect_initial_fit(y, II)
    fit <- switch(method,
      fe  = .fect_fe_iter(y, Y0, II, tol = tol)$fit,
      ife = .fect_ife_iter(y, Y0, II, r = r, tol = tol, max_iter = max_iter)$fit,
      mc  = if (boot && !validF) .fect_fe_iter(y, Y0, II, tol = tol)$fit else {
        f <- .fect_mc_iter(y, Y0, II, lambda, tol = tol, max_iter = max_iter)
        if (point) validF <<- isTRUE(f$validF)
        f$fit
      })
    if (point) attr(none, "boot") <- list(units = rownames(Y), D = t(mats$M[keep, , drop = FALSE]) * 1,
                                         I = t(!is.na(Y)) * 1, II = II,
                                         I.D = t(mats$dobs[keep, , drop = FALSE]) * 1)
    Y_hat <- t(fit)
    for (h in seq_len(n_placebos)) {
      cells <- which(held & horizon == -h & !is.na(Y))
      none$n_cells[h] <- length(cells)
      if (length(cells)) none$estimate[h] <- mean((Y - Y_hat)[cells])
    }
    none
  }

  point <- placebo_fit(df, point = TRUE)
  point$horizons <- -seq_len(n_placebos)

  # Bootstrap SEs (cluster on group).
  if (bootstrap_reps > 0L) {
    # fect's replicates (fect_boot, as in didgpu_fect()): drawn from the units
    # the placebo fit keeps, every period covered by an untreated cell that is
    # not under test, replicate b from fect's b-th random-number stream of
    # `seed`; "mc" refitted as two-way FE when the fit kept no factor.
    # didgpu resampled all units with draws of its own.
    bt <- attr(point, "boot")
    dfk <- df[as.character(df[[group]]) %in% bt$units, , drop = FALSE]
    boot_mat <- t(vapply(seq_len(bootstrap_reps), function(b) {
      ids <- .fect_boot_ids(bt$D, bt$I, seed, b, II = bt$II, I.D = bt$I.D)
      df_b <- .fect_boot_rows(dfk, group, time, bt$units, ids)
      placebo_fit(df_b, boot = TRUE)$estimate
    }, numeric(n_placebos)))
    if (n_placebos == 1L) boot_mat <- t(boot_mat)
    se <- apply(boot_mat, 2L, function(col) {
      if (sum(!is.na(col)) >= 2L) stats::sd(col, na.rm = TRUE) else NA_real_
    })
  } else {
    se <- rep(NA_real_, n_placebos)
  }

  z <- ifelse(is.na(se) | se == 0, NA_real_, point$estimate / se)
  p_value <- ifelse(is.na(z), NA_real_, 2 * stats::pnorm(-abs(z)))

  out <- data.frame(
    horizon  = point$horizons,
    estimate = point$estimate,
    se       = se,
    p_value  = p_value,
    n_cells  = point$n_cells,
    stringsAsFactors = FALSE
  )
  # Joint p-value: chi-square of the placebo vector against the
  # bootstrap covariance (if available) at the standard 5% level.
  joint_p <- NA_real_
  if (bootstrap_reps > 0L && all(!is.na(point$estimate))) {
    V <- tryCatch(stats::cov(boot_mat, use = "complete.obs"),
                  error = function(e) NULL)
    if (!is.null(V) && all(is.finite(diag(V)))) {
      inv_V <- tryCatch(solve(V), error = function(e) NULL)
      if (!is.null(inv_V)) {
        wald <- as.numeric(point$estimate %*% inv_V %*% point$estimate)
        if (is.finite(wald) && wald >= 0) {
          joint_p <- 1 - stats::pchisq(wald, df = n_placebos)
        }
      }
    }
  }
  attr(out, "joint_p") <- joint_p
  attr(out, "method")  <- method
  class(out) <- c("didgpu_fect_placebo", class(out))
  out
}


#' Equivalence test on fect placebos
#'
#' Tests H0: |effect at placebo horizon h| > delta for a user-supplied
#' tolerance delta. REJECTING this null lets us conclude the placebo
#' deviation is below delta. Implemented as a two-one-sided-tests
#' (TOST) procedure on the bootstrap distribution.
#'
#' @param placebo_result A data.frame returned by [didgpu_fect_placebo()]
#'   with non-NA `se` (i.e., from a run with `bootstrap_reps > 0`).
#' @param delta Numeric. The equivalence margin.
#' @return The input data.frame augmented with `equivalence_p` (the
#'   TOST p-value: small means the placebo deviation IS below delta)
#'   and `passes_at_delta` (logical, TRUE if equivalence_p < 0.05).
#'
#' @examples
#' \donttest{
#' p <- didgpu_simulate_panel(n_units = 60L, n_periods = 12L,
#'                             tau_profile = c(0.5, 1.0), seed = 17L)
#' pl <- didgpu_fect_placebo(p, "Y", "unit", "period", "D",
#'                            method = "fe", n_placebos = 2L,
#'                            bootstrap_reps = 30L, seed = 1L)
#' eq <- didgpu_fect_equivalence(pl, delta = 0.5)
#' eq
#' }
#' @export
didgpu_fect_equivalence <- function(placebo_result, delta) {
  stopifnot(inherits(placebo_result, "didgpu_fect_placebo"))
  stopifnot(is.numeric(delta), length(delta) == 1L, delta > 0)
  if (any(is.na(placebo_result$se))) {
    warning("Equivalence test requires bootstrap SEs. Some placebo SEs ",
            "are NA; corresponding equivalence p-values will be NA.")
  }
  # TOST: p1 = P(estimate <= -delta), p2 = P(estimate >= +delta).
  # Combined: equivalence_p = max(P(Z > (delta - estimate)/se),
  #                               P(Z > (delta + estimate)/se))
  est <- placebo_result$estimate
  se  <- placebo_result$se
  p1 <- stats::pnorm((delta - est) / se, lower.tail = FALSE)
  p2 <- stats::pnorm((delta + est) / se, lower.tail = FALSE)
  eq_p <- pmax(p1, p2)
  out <- placebo_result
  out$equivalence_p   <- eq_p
  out$passes_at_delta <- eq_p < 0.05
  attr(out, "delta") <- delta
  out
}


#' Print method for didgpu_fect_placebo
#' @param x A placebo-test result.
#' @param ... Unused.
#' @return The input invisibly.
#' @export
print.didgpu_fect_placebo <- function(x, ...) {
  cat(sprintf("didgpu_fect placebo test (method = '%s')\n",
              attr(x, "method")))
  print(as.data.frame(x), row.names = FALSE)
  jp <- attr(x, "joint_p")
  if (!is.null(jp) && !is.na(jp)) {
    cat(sprintf("\nJoint test of placebos: chi-sq p = %.4g\n", jp))
  }
  cat(strrep("-", 50), "\n", sep = "")
  cat("Interpretation:\n")
  cat("  Small p_value at a horizon = reject the null that the\n")
  cat("  pre-treatment effect was zero (parallel-trends concern).\n")
  cat("  For equivalence testing at a user-supplied delta, see\n")
  cat("  didgpu_fect_equivalence().\n")
  invisible(x)
}
