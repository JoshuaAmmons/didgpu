# ============================================================================
# didgpu_cs_continuous(): Callaway, Goodman-Bacon & Sant'Anna (2024)
# difference-in-differences with a CONTINUOUS treatment (dose).
#
# With a continuous dose D and a comparison group (never- / not-yet-treated,
# D = 0), the method estimates the dose-response curve nonparametrically:
#   ATT(d)  = E[dY | D = d] - E[dY | D = 0]        (level effect at dose d)
#   ACRT(d) = d/dd ATT(d)                          (causal response / slope)
# where dY is the within-unit outcome change from the base to the treatment
# period. E[dY | D = d] is fit by a B-spline regression of dY on a spline
# basis of the (positive) dose; ATT(d) subtracts the comparison group's mean
# change; ACRT(d) is the analytic spline derivative times the slope
# coefficients. This follows contdid::cont_did (0.1.3 and later).
#
# Native reimplementation: the spline BASIS uses splines2 (the same library
# contdid uses), but the DiD logic,
# dose-response, ATT/ACRT extraction and inference are didgpu's own. SEs are
# from a unit-level multiplier (Rademacher) bootstrap.
#
# Scope: a single treated cohort vs a never-treated (D = 0) comparison, base
# period = (adoption - 1), treatment period = adoption. This is the canonical
# continuous-DiD design (and matches contdid on 2-period data). Cross-checked
# against contdid::cont_did.
#
# Reference: Callaway, Goodman-Bacon & Sant'Anna (2024), "Difference-in-
# Differences with a Continuous Treatment", NBER WP 32117.
# ============================================================================

#' Knot placement at interior quantiles of the (positive) dose.
#' @keywords internal
#' @noRd
.cd_knots_quantile <- function(x, num_knots) {
  if (num_knots <= 0L) return(numeric(0))
  stats::quantile(x, probs = seq(0, 1, length.out = num_knots + 2L))[
    -c(1L, num_knots + 2L)]
}


#' Callaway-Goodman-Bacon-Sant'Anna (2024) continuous-treatment DiD
#'
#' Estimates the continuous-treatment dose-response: the level effect
#' \eqn{ATT(d)} and the causal response (slope) \eqn{ACRT(d) = ATT'(d)} of a
#' continuous dose, comparing dose-\eqn{d} units to a never-treated (dose 0)
#' comparison group via a within-unit before/after change. The dose-response
#' is fit by a B-spline regression; ATT(d) subtracts the comparison mean
#' change and ACRT(d) is the analytic spline derivative. Standard errors come
#' from a unit-level multiplier bootstrap.
#'
#' @details
#' Native reimplementation: the spline basis uses \pkg{splines2} (the same
#' library \pkg{contdid} uses, so the basis matches bit-for-bit), but the DiD
#' logic, dose-response and ATT/ACRT extraction are didgpu's own. Scope: a
#' single treated cohort vs a never-treated comparison (the canonical
#' continuous-DiD design), and only its first treated period is used. On two
#' periods the point estimates are those of `contdid::cont_did`; with more
#' periods after treatment, `contdid` averages over all of them.
#'
#' @param df A data.frame / data.table panel.
#' @param yname,dname,gname,tname,idname Character column names: outcome,
#'   continuous dose, cohort (0 = never-treated; positive = adoption period),
#'   time, and unit id.
#' @param dvals Numeric dose values at which to report the curve. Default:
#'   quantiles 0.1..0.99 of the positive doses.
#' @param degree B-spline degree (default 3, cubic).
#' @param num_knots Number of interior knots (default 0). Knots are placed at
#'   interior quantiles of the positive dose.
#' @param control_group Only `"nevertreated"` (the default) is implemented;
#'   another value stops.
#' @param bootstrap_reps Multiplier-bootstrap replicates for SEs (default
#'   200; 0 to skip).
#' @param ci_level Confidence level in percent (default 95).
#' @param seed Bootstrap RNG seed.
#' @param verbose Logical.
#' @return A `didgpu_cs_continuous_result`: a list with `dose` (the dvals),
#'   `att.d`, `acrt.d` (and their SEs / CIs when bootstrapped), `overall_att`,
#'   `overall_acrt`, and `args`.
#' @references Callaway, B., Goodman-Bacon, A. & Sant'Anna, P.H.C. (2024).
#'   Difference-in-Differences with a Continuous Treatment. NBER WP 32117.
#' @seealso [didgpu_cs()] for the binary staggered estimator.
#' @examples
#' \donttest{
#' if (requireNamespace("contdid", quietly = TRUE) &&
#'     requireNamespace("splines2", quietly = TRUE)) {
#'   d <- contdid::simulate_contdid_data(n = 400, num_time_periods = 2)
#'   didgpu_cs_continuous(d, "Y", "D", "G", "time_period", "id",
#'                        degree = 3, num_knots = 2, bootstrap_reps = 0)
#' }
#' }
#' @export
didgpu_cs_continuous <- function(df, yname, dname, gname, tname, idname,
                                 dvals = NULL, degree = 3L, num_knots = 0L,
                                 control_group = "nevertreated",
                                 bootstrap_reps = 200L, ci_level = 95,
                                 seed = 1L, verbose = TRUE) {
  if (!requireNamespace("splines2", quietly = TRUE))
    stop("didgpu_cs_continuous requires the 'splines2' package for the ",
         "B-spline basis. Install it with install.packages('splines2').")
  for (nm in c("yname", "dname", "gname", "tname", "idname")) {
    v <- get(nm)
    if (!is.character(v) || length(v) != 1L || !nzchar(v))
      stop("`", nm, "` must be a single non-empty column name.")
    if (!v %in% names(df)) stop("column not in df: ", v)
  }
  # control_group was accepted and ignored; only the never-treated are used.
  if (!identical(control_group, "nevertreated"))
    stop("Only control_group = \"nevertreated\" is implemented.", call. = FALSE)
  degree <- as.integer(degree); num_knots <- as.integer(num_knots)
  # Fixed column names: inside `[` a column hides a local variable of the
  # same name, so the user's names must not reach it.
  d <- data.table::data.table(Y_XX = df[[yname]], D_XX = df[[dname]],
                              G_XX = df[[gname]], T_XX = df[[tname]],
                              id_XX = df[[idname]])
  # A unit observed twice in a period: contdid fails ("non-conformable
  # arrays"); stop with did's message, as didgpu_cs() does, among the rows with
  # an id and a period, before rows with a missing outcome are dropped.
  if (anyDuplicated(d[!is.na(id_XX) & !is.na(T_XX)], by = c("id_XX", "T_XX")) > 0L)
    stop("The value of idname must be unique (by tname). Some units are ",
         "observed more than once in a period.", call. = FALSE)
  # A row without an id belongs to no unit (it was pooled into one).
  d <- d[!is.na(Y_XX) & !is.na(G_XX) & !is.na(T_XX) & !is.na(id_XX)]
  # ptetools' setup_pte checks, with its messages.
  tp <- unique(d$T_XX)
  if (!(is.numeric(tp) && all(tp == floor(tp)) && all(tp > 0)))
    stop("time periods must be positive integers (numeric, integer-valued, and > 0).",
         call. = FALSE)
  # A cohort first treated after the last period is
  # never treated, and any other cohort must be one of the periods.
  if (nrow(d)) d[G_XX > max(T_XX), G_XX := 0]
  if (any(d$G_XX != 0 & !d$G_XX %in% d$T_XX))
    stop("Every value of gname must be 0 (never treated) or one of the ",
         "time periods in tname.", call. = FALSE)

  # Treated cohort(s): positive gname. Canonical case: a single cohort.
  cohorts <- sort(unique(d$G_XX[d$G_XX > 0]))
  if (length(cohorts) == 0L) stop("no treated cohort (all gname <= 0).")
  if (length(cohorts) > 1L)
    stop("didgpu_cs_continuous currently supports a single treated cohort ",
         "vs a never-treated comparison. Got cohorts: ",
         paste(cohorts, collapse = ", "), ".")
  g <- cohorts[1L]
  # The period before g, as in ptetools (periods need not be one apart).
  base_period <- max(c(-Inf, d$T_XX[d$T_XX < g]))
  if (!is.finite(base_period))
    stop("No treated group has a base period: each group needs 1 period(s) ",
         "more than anticipation = 0 before it is first treated.", call. = FALSE)
  if (any(d$T_XX > g)) {
    warning("didgpu_cs_continuous uses only the first treated period (", g,
            "); contdid averages over all periods after treatment.",
            call. = FALSE)
  }

  # Per-unit before/after change dY = Y(post=g) - Y(base=g-1); dose zeroed
  # for the comparison group (gname == 0), matching contdid's 2x2 subset.
  wide <- d[T_XX %in% c(base_period, g),
            # The dose of the earlier period, as contdid reads it from the
            # first period (setup_pte_cont); before, the first row in the
            # data's order.
            list(Y = Y_XX[1L], G = G_XX[1L], D = D_XX[which.min(T_XX)],
                 dy = Y_XX[match(g, T_XX)] - Y_XX[match(base_period, T_XX)]),
            by = "id_XX"]
  wide <- wide[!is.na(dy)]
  wide[, dose := D * (G == g)]
  treated <- wide[dose > 0]
  comp    <- wide[G == 0]
  if (nrow(treated) < degree + num_knots + 1L)
    stop("too few treated units for the requested spline (degree + knots).")
  if (nrow(comp) == 0L)
    stop("Every unit is treated at the same time and none is untreated, so ",
         "ATT(d) and other level parameters are not identified (contdid's ",
         "slope-only estimate is not available in didgpu).", call. = FALSE)

  knots <- .cd_knots_quantile(treated$dose, num_knots)
  if (is.null(dvals))
    dvals <- as.numeric(stats::quantile(treated$dose,
                                        probs = seq(0.1, 0.99, length.out = 5L)))
  comp_mean <- mean(comp$dy)

  # One basis everywhere: the boundary knots are the range of the positive
  # doses. Left to its default, splines2 takes them from whatever it is
  # evaluated at, so `dvals` would get a different basis from the one fitted.
  # contdid did that before 0.1.3 (its issue 16), and so did this function.
  bknots <- range(treated$dose)
  basis  <- function(x) cbind(1, splines2::bSpline(
    x, degree = degree, knots = knots, Boundary.knots = bknots, intercept = FALSE))
  dbasis <- function(x) cbind(0, splines2::dbs(
    x, degree = degree, knots = knots, Boundary.knots = bknots, intercept = FALSE))

  X    <- basis(treated$dose)
  beta <- qr.solve(X, treated$dy)
  P_att  <- basis(dvals)
  P_acrt <- dbasis(dvals)
  pt <- list(
    att  = as.numeric(P_att %*% beta) - comp_mean,
    acrt = as.numeric(P_acrt %*% beta),
    att_overall  = mean(as.numeric(X %*% beta)) - comp_mean,
    acrt_overall = mean(as.numeric(dbasis(treated$dose) %*% beta)))

  res <- list(dose = dvals, att.d = pt$att, acrt.d = pt$acrt,
              overall_att = pt$att_overall, overall_acrt = pt$acrt_overall,
              att.d_se = NA, acrt.d_se = NA)

  bootstrap_reps <- as.integer(bootstrap_reps)
  if (bootstrap_reps > 0L) {
    nt <- nrow(treated); nc <- nrow(comp)
    # Each unit's contribution to the estimates (units in rows): the spline
    # coefficients for the treated, the mean change for the comparison group.
    # A draw is the sum of the contributions times random signs, so its
    # variance is the sum of their squares.
    if_beta <- t(solve(crossprod(X), t(X * as.numeric(treated$dy - X %*% beta))))
    if_att  <- if_beta %*% t(P_att)
    if_acrt <- if_beta %*% t(P_acrt)
    if_comp <- (comp$dy - comp_mean) / nc
    set.seed(seed)
    batt <- matrix(NA_real_, bootstrap_reps, length(dvals))
    bacr <- matrix(NA_real_, bootstrap_reps, length(dvals))
    for (b in seq_len(bootstrap_reps)) {
      xi_t <- sample(c(-1, 1), nt, replace = TRUE)
      xi_c <- sample(c(-1, 1), nc, replace = TRUE)
      batt[b, ] <- as.numeric(xi_t %*% if_att) - sum(xi_c * if_comp)
      bacr[b, ] <- as.numeric(xi_t %*% if_acrt)
    }
    res$att.d_se  <- apply(batt, 2L, stats::sd)
    res$acrt.d_se <- apply(bacr, 2L, stats::sd)
    z <- stats::qnorm(1 - (1 - ci_level / 100) / 2)
    res$att.d_lower  <- pt$att  - z * res$att.d_se
    res$att.d_upper  <- pt$att  + z * res$att.d_se
    res$acrt.d_lower <- pt$acrt - z * res$acrt.d_se
    res$acrt.d_upper <- pt$acrt + z * res$acrt.d_se
  }

  res$args <- list(yname = yname, dname = dname, gname = gname, tname = tname,
                   idname = idname, degree = degree, num_knots = num_knots,
                   knots = knots, cohort = g, n_treated = nrow(treated),
                   n_comparison = nrow(comp), ci_level = ci_level)
  class(res) <- c("didgpu_cs_continuous_result", "list")
  if (verbose) print(res)
  invisible(res)
}


#' Print method for didgpu_cs_continuous_result
#' @param x A `didgpu_cs_continuous_result`.
#' @param ... Unused.
#' @return `x`, invisibly.
#' @export
print.didgpu_cs_continuous_result <- function(x, ...) {
  cat("Callaway-Goodman-Bacon-Sant'Anna (2024) continuous-treatment DiD\n")
  cat(sprintf("  cohort %s vs never-treated; %d treated, %d comparison units\n",
              x$args$cohort, x$args$n_treated, x$args$n_comparison))
  cat(sprintf("  B-spline degree %d, %d interior knots\n",
              x$args$degree, x$args$num_knots))
  tab <- data.frame(dose = x$dose, ATT = x$att.d, ACRT = x$acrt.d)
  if (!all(is.na(x$att.d_se))) { tab$ATT_se <- x$att.d_se; tab$ACRT_se <- x$acrt.d_se }
  cat("\nDose-response:\n"); print(round(tab, 5), row.names = FALSE)
  cat(sprintf("\n  Overall ATT = %.5f   Overall ACRT = %.5f\n",
              x$overall_att, x$overall_acrt))
  cat("  ATT(d): level effect at dose d.  ACRT(d): marginal causal response.\n")
  invisible(x)
}
