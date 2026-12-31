# ============================================================================
# HonestDiD: Rambachan & Roth (2023) sensitivity analysis for DiD.
#
# Standard event-study DiD requires a parallel-trends assumption that
# is fundamentally untestable. Pre-trend tests have power problems --
# even if pre-trend coefficients are statistically insignificant, real
# violations of parallel trends can still bias post-treatment estimates.
#
# HonestDiD reverses the framing. Instead of "do the pre-trends look
# OK?", it asks: "given the pre-trend evidence, what RANGE of post-
# treatment effects is consistent with at most a delta-bounded
# violation of parallel trends?"
#
# Two standard restrictions on the violation:
#   - "M" (smoothness): consecutive-period changes in the violation
#                       are bounded by M
#   - "RM" (relative magnitudes): the post-treatment violation is
#                                  bounded by RM times the max pre-
#                                  treatment deviation
#
# This wrapper takes a fitted didgpu_result OR didgpu_cs_result with
# event-study output and a covariance matrix and dispatches to the
# reference HonestDiD package's createSensitivityResults_* functions.
#
# Reference: Rambachan, A. and Roth, J. (2023). "A More Credible
# Approach to Parallel Trends." Review of Economic Studies 90(5).
# ============================================================================


#' Sensitivity analysis for a fitted event-study DiD
#'
#' Given a fitted didgpu / didgpu_cs result with both pre- and post-
#' treatment event-study coefficients, runs the Rambachan-Roth (2023)
#' sensitivity analysis: bound the post-treatment estimate under a
#' user-specified restriction on the magnitude of pre-trend violations,
#' and report the "breakdown" parameter -- the smallest violation
#' that would flip the substantive conclusion.
#'
#' The covariance between all the estimates is used. With a [didgpu_cs()] fit
#' the result is the one HonestDiD's authors give for a 'did' event study
#' (`honest_did()` in HonestDiD's README), which uses 100 grid points for
#' `"RM"` where `createSensitivityResults_relativeMagnitudes()` itself uses
#' 1000; a [didgpu()] fit gets HonestDiD's own defaults. Pass `gridPoints` to
#' change it.
#'
#' @param fit A `didgpu_result` with at least one placebo, or a
#'   `didgpu_cs_result` fitted with `base_period = "universal"`.
#' @param event_post Integer. Which post-treatment event-time to bound.
#'   Default `1L`.
#' @param method One of `"M"` (smoothness; bound consecutive-period
#'   violations) or `"RM"` (relative magnitudes; bound by Mbar times
#'   the largest pre-trend deviation). Default `"RM"`, with `Mbar` from 0 to 2;
#'   HonestDiD's `honest_did()` defaults to smoothness (`"M"`) with its own grid.
#' @param Mbar Numeric vector. Grid of restriction values to test.
#'   For `"M"`, this is the smoothness bound in outcome units; for
#'   `"RM"`, the multiplier on the largest pre-trend.
#'   Default `c(0, 0.5, 1, 1.5, 2)`.
#' @param alpha Numeric. Significance level. Default `0.05`.
#' @param ci_level Numeric in (0, 100): the confidence level in percent, an
#'   alternative to `alpha` (`alpha = 1 - ci_level / 100`). Give one of the two.
#' @param ... Further arguments for HonestDiD's
#'   `createSensitivityResults_relativeMagnitudes()` (`"RM"`) or
#'   `createSensitivityResults()` (`"M"`), such as `monotonicityDirection`,
#'   `biasDirection` or `gridPoints`.
#' @return A `didgpu_honest_did_result`: data.frame with one row per
#'   Mbar value: `Mbar`, `lb` (lower bound of robust CI), `ub`,
#'   `crosses_zero` (TRUE if CI includes 0; the conclusion is fragile).
#'   Attributes: `attr(x, "breakdown")`, the smallest Mbar at which the CI
#'   includes zero, and `method`, `alpha`, `event_post`, `original_estimate`,
#'   `original_se`.
#'
#' @references
#' Rambachan, A. and Roth, J. (2023). "A More Credible Approach to
#' Parallel Trends." *Review of Economic Studies* 90(5): 2555-2591.
#'
#' @examples
#' \donttest{
#' p <- didgpu_simulate_panel(n_units = 100L, n_periods = 6L,
#'                             min_treat_period = 4L, max_treat_period = 5L,
#'                             tau_profile = c(0.5, 1.0),
#'                             seed = 17L)
#' fit <- didgpu_cs(p, "Y", "unit", "period", "D",
#'                   est_method = "OR", base_period = "universal",
#'                   backend = "r", verbose = FALSE)
#' sens <- didgpu_honest_did(fit, event_post = 1L,
#'                            method = "RM",
#'                            Mbar = 0.5)
#' print(sens)
#' }
#' @export
didgpu_honest_did <- function(
    fit, event_post = 1L,
    method   = c("RM", "M"),
    Mbar     = c(0, 0.5, 1, 1.5, 2),
    alpha    = 0.05,
    ci_level = 100 * (1 - alpha), ...) {
  if (!requireNamespace("HonestDiD", quietly = TRUE)) {
    stop("didgpu_honest_did requires the HonestDiD package. ",
         "Install with install.packages('HonestDiD').")
  }
  method <- match.arg(method)
  # `ci_level` was documented as an alternative to `alpha` but never read:
  # ci_level = 90 gave 95% bounds. Given alone, it now sets alpha.
  if (!missing(ci_level)) {
    if (!is.numeric(ci_level) || length(ci_level) != 1L || !is.finite(ci_level) ||
        ci_level <= 0 || ci_level >= 100)
      stop("`ci_level` must be a number in (0, 100).", call. = FALSE)
    if (!missing(alpha) && !isTRUE(all.equal(alpha, 1 - ci_level / 100)))
      stop("Give `alpha` or `ci_level`, not both.", call. = FALSE)
    alpha <- 1 - ci_level / 100
  }
  stopifnot(is.numeric(Mbar), all(Mbar >= 0))
  event_post <- as.integer(event_post)
  stopifnot(event_post >= 1L)

  # Extract event-study coefficients + covariance from the fit.
  es <- .honest_extract_event_study(fit)
  if (is.null(es)) {
    stop("Could not extract event-study coefficients from `fit`. ",
         "Make sure the fit includes pre-treatment placebos.")
  }
  betahat <- es$beta
  sigma   <- es$Sigma
  num_pre <- es$num_pre
  num_post <- es$num_post
  if (event_post > num_post) {
    stop(sprintf("event_post = %d exceeds the number of post-treatment ",
                  event_post),
         sprintf("event-times in fit (%d).", num_post))
  }
  if (num_pre < 1L) {
    stop("HonestDiD needs at least one pre-treatment event time besides the ",
         "reference period.", call. = FALSE)
  }

  # Dispatch to the appropriate HonestDiD function, with the arguments
  # honest_did() of HonestDiD's README passes for a 'did' event study.
  args <- list(betahat = betahat, sigma = sigma, numPrePeriods = num_pre,
               numPostPeriods = num_post,
               l_vec = .honest_l_vec(num_post, event_post), alpha = alpha)
  if (method == "RM") {
    args$Mbarvec <- Mbar
    if (inherits(fit, "didgpu_cs_result")) args$gridPoints <- 100
  } else {
    args$Mvec <- Mbar
  }
  args <- utils::modifyList(args, list(...))
  hd_res <- do.call(if (method == "RM")
    HonestDiD::createSensitivityResults_relativeMagnitudes else
    HonestDiD::createSensitivityResults, args)

  out <- data.frame(
    Mbar         = if (method == "RM") hd_res$Mbar else hd_res$M,
    lb           = hd_res$lb,
    ub           = hd_res$ub,
    crosses_zero = (hd_res$lb <= 0) & (hd_res$ub >= 0),
    stringsAsFactors = FALSE
  )
  # Find the smallest Mbar at which the CI includes zero (breakdown).
  bd_idx <- which(out$crosses_zero)
  breakdown <- if (length(bd_idx) > 0L) out$Mbar[min(bd_idx)] else NA_real_

  attr(out, "method")    <- method
  attr(out, "alpha")     <- alpha
  attr(out, "event_post") <- event_post
  attr(out, "breakdown") <- breakdown
  attr(out, "original_estimate") <- betahat[num_pre + event_post]
  attr(out, "original_se")       <- sqrt(diag(sigma))[num_pre + event_post]
  class(out) <- c("didgpu_honest_did_result", class(out))
  out
}


# Build the linear-combination vector l_vec that picks out the desired
# post-treatment event-time from the betahat vector. l_vec is length
# num_post and is 1 at event_post, 0 elsewhere (we report the bounds
# for a single event-time).
#' @keywords internal
#' @noRd
.honest_l_vec <- function(num_post, event_post) {
  v <- numeric(num_post)
  v[event_post] <- 1
  v
}


# Extract event-study coefficients (betahat) and covariance (Sigma)
# from a didgpu_result or didgpu_cs_result. The required ordering is
# (pre placebos: oldest first, ..., -1) then (post effects: 1, 2, ..., k).
#' @keywords internal
#' @noRd
.honest_extract_event_study <- function(fit) {
  if (inherits(fit, "didgpu_cs_result")) {
    # What HonestDiD's authors do with a did event study (honest_did.AGGTEobj).
    if (!identical(fit$args$base_period, "universal")) {
      stop("Use a universal base period for didgpu_honest_did(): refit with ",
           "didgpu_cs(..., base_period = \"universal\"). With a varying one the ",
           "pre-treatment estimates are period-to-period changes, not ",
           "deviations from the period before treatment.", call. = FALSE)
    }
    # The full event study: the window options of didgpu_cs_aggregate() are
    # not applied here.
    keep <- setdiff(names(fit$args), c("verbose", "min_e", "max_e", "balance_e"))
    ev <- .cs_aggregate(fit$att_gt, "event", c(fit$args[keep],
                                               list(verbose = FALSE)))
    # The period before treatment is zero by construction, so it goes.
    ev <- ev[ev$event_time != -1L, , drop = FALSE]
    e  <- ev$event_time
    if (any(diff(c(e[e < -1L], -1L)) != 1) || any(diff(c(-1L, e[e >= 0L])) != 1)) {
      stop("didgpu_honest_did() needs an event study with consecutive ",
           "event times.", call. = FALSE)
    }
    a <- fit$att_gt
    psi <- lapply(e, function(k) {
      .cs_level_se(a$event_time == k & !is.na(a$att), a, attr(a, "IF_per_cell"),
                   attr(a, "units"), attr(a, "F_g_per_unit"),
                   length(attr(a, "units")), fun = .cs_agg_if)
    })
    if (!length(psi) || any(vapply(psi, length, 1L) < 2L)) {
      stop("This fit does not carry the influence functions that ",
           "didgpu_honest_did() needs; refit it with didgpu_cs().", call. = FALSE)
    }
    psi <- do.call(cbind, psi)
    return(list(beta = ev$estimate, Sigma = crossprod(psi) / nrow(psi)^2,
                num_pre = sum(e < -1L), num_post = sum(e >= 0L)))
  }
  if (inherits(fit, "didgpu_result")) {
    # didgpu() result with placebos.
    ef <- as.numeric(fit$results$Effects[, "Estimate"])
    pl <- if (fit$results$N_Placebos > 0L)
            rev(as.numeric(fit$results$Placebos[, "Estimate"])) else numeric(0)
    if (length(pl) < 1L) return(NULL)
    beta <- c(pl, ef)
    # The covariance of the estimates, which come as effects, then placebos
    # from the nearest to the furthest.
    n_e <- length(ef)
    ord <- c(n_e + rev(seq_along(pl)), seq_len(n_e))
    V <- as.matrix(fit$coef$vcov)
    if (nrow(V) != length(beta) || !all(is.finite(V))) {
      stop("This fit has no finite covariance matrix of its estimates (some ",
           "effects or placebos have no standard error); refit with fewer ",
           "effects or placebos.", call. = FALSE)
    }
    Sigma <- unname(V[ord, ord, drop = FALSE])
    return(list(beta = beta, Sigma = Sigma,
                num_pre = length(pl),
                num_post = length(ef)))
  }
  NULL
}


#' Print method for didgpu_honest_did_result
#' @param x A `didgpu_honest_did_result`.
#' @param ... Unused.
#' @return The input invisibly.
#' @export
print.didgpu_honest_did_result <- function(x, ...) {
  cat(sprintf("HonestDiD sensitivity (method = '%s', event_post = %d)\n",
              attr(x, "method"), attr(x, "event_post")))
  cat(sprintf("  original estimate: %.4f (SE %.4f)\n",
              attr(x, "original_estimate"),
              attr(x, "original_se")))
  print(as.data.frame(x), row.names = FALSE)
  bd <- attr(x, "breakdown")
  cat(sprintf("\nBreakdown (smallest Mbar at which CI includes 0): %s\n",
              if (is.na(bd)) "NA (conclusion holds across the grid)"
              else sprintf("%.3f", bd)))
  invisible(x)
}
