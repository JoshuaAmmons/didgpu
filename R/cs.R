# ============================================================================
# Callaway & Sant'Anna (2021): "Difference-in-Differences with Multiple Time
# Periods" — the dominant DiD framework when treatment is staggered across
# cohorts.
#
# Reference: Callaway, B. and Sant'Anna, P. (2021), "Difference-in-Differences
# with multiple time periods", Journal of Econometrics 225(2): 200-230.
# R package: `did` by Brantly Callaway (https://github.com/bcallaway11/did).
#
# Core object: ATT(g, t) = the average treatment effect on units first
# treated at time g, evaluated at calendar time t (t >= g). The CS framework
# decomposes the panel into these (g, t) cells, estimates each one robustly
# (using only never-treated or not-yet-treated units as controls — never
# cohorts that switched at different times), and then aggregates ATT(g, t)
# into more interpretable summaries:
#
#   - Event-study:    ATT^es(e) = weighted avg of ATT(g, g+e) over g
#   - Group-specific: ATT^g(g) = weighted avg of ATT(g, t) for t >= g
#   - Calendar time:  ATT^c(t) = weighted avg of ATT(g, t) for g <= t
#   - Overall:        ATT^O = weighted avg over all (g, t) cells
#
# Three inner estimators for each ATT(g, t):
#   - "OR"  (outcome regression): regress Y change on covariates, controls only
#   - "IPW" (inverse probability weighting): weight by Pr(treated | X)
#   - "DR"  (doubly robust): combines OR + IPW; preferred in practice
#
# Control groups:
#   - "never": never-treated only (simplest, requires never-treated to exist)
#   - "notyet": not-yet-treated as of time t (more flexible)
#
# GPU acceleration targets:
#   1. The per-(g, t) inner regressions — embarrassingly parallel across cells
#   2. The bootstrap loop (B=1000 typical for inference)
#   3. The aggregation step (linear combinations across (g, t) cells)
#
# STATUS: scaffolded; OR + never-treated implementation is real (see
# R/cs_or.R), other methods stub out with a clear roadmap.
# ============================================================================


#' Estimate Callaway-Sant'Anna (2021) staggered-treatment DiD
#'
#' Estimates group-time average treatment effects ATT(g, t) for each
#' cohort g (defined by first-treatment period) and each post-treatment
#' time t >= g, then aggregates into the requested summary.
#'
#' Three inner estimators (`est_method`):
#' \itemize{
#'   \item `"OR"` (outcome regression): fit a linear model of
#'         the outcome change on covariates among controls only;
#'         predict counterfactual for treated; ATT = mean of
#'         (observed - predicted) over treated cohort cells.
#'   \item `"IPW"` (inverse-probability weighting): weight treated and
#'         control cells by inverse propensity score.
#'   \item `"DR"` (doubly robust, the default, as in did): combines OR and
#'         IPW; consistent if either model is correct.
#' }
#'
#' Four aggregation schemes (`aggregation`):
#' \itemize{
#'   \item `"event"` (default): event-study, indexed by event-time e = t - g.
#'   \item `"group"`: per-cohort average effect over post-treatment periods.
#'   \item `"calendar"`: per-calendar-time average over cohorts already treated.
#'   \item `"overall"`: single scalar summary, the weighted average of
#'         all post-treatment (g, t) cells.
#' }
#'
#' @param df A panel data.frame.
#' @param outcome,group,time,treatment Column names. `treatment` must be
#'   binary (0/1). `group` may be numeric or text; 'did' refuses text ids,
#'   but didgpu takes them and gives the numbers of the same panel with
#'   numeric ids.
#' @param control_group Either `"never"` (never-treated; default) or
#'   `"notyet"` (not-yet-treated). Without never-treated units the last
#'   treated cohort takes their place, and the periods from its treatment
#'   on are left out, as in did.
#' @param est_method One of `"DR"`, `"OR"`, `"IPW"`. Default `"DR"`, as
#'   `did::att_gt()`'s `est_method = "dr"`.
#' @param aggregation One of `"event"`, `"group"`, `"calendar"`,
#'   `"overall"`. Default `"event"`. Use [didgpu_cs_aggregate()] to
#'   compute additional aggregations from a single fit.
#' @param covariates Optional character vector of time-invariant
#'   covariate column names for OR / IPW / DR adjustment.
#' @param bootstrap_reps Integer. Number of bootstrap reps for SE
#'   estimation. Default `0L`: analytic SEs, did's with `bstrap = FALSE`.
#'   `did::att_gt()` reports multiplier-bootstrap SEs by default
#'   (`bstrap = TRUE`, random draws); didgpu does not reproduce those draws.
#' @param bootstrap_kind One of `"cluster"` (resample units, refit per
#'   rep) or `"multiplier"` (multiplier wild bootstrap on the
#'   influence functions; much faster for large B). Default `"cluster"`.
#' @param ci_level Numeric in (0, 100). Default `95`.
#' @param seed Integer.
#' @param backend One of `"auto"` (the default), `"r"`, `"cuda"`. `"auto"` and
#'  `"r"` run in R, so the bootstrap SEs for a given `seed` are the same on
#'  every machine. `"cuda"` runs the bootstraps on the GPU when one is
#'  available: they resample the influence functions with their own draws,
#'  so their SEs differ from R's by bootstrap noise. Estimates and analytic
#'  SEs are the same on every backend. Without CUDA, or with `weight`,
#'  `"cuda"` runs in R; `"cpu"` and `"reference"` (names [didgpu()] takes) run
#'  in R.
#' @param verbose Logical. Print progress per (g, t).
#' @param base_period `"varying"` (the default, as in `did::att_gt`) or
#'   `"universal"`. Under `"varying"` a pre-treatment cell compares period
#'   `t` with the period before it; under `"universal"` every cell is
#'   compared with the last period before `g`, and that period's own cell
#'   is reported as exactly 0. Post-treatment cells, and so the overall
#'   ATT, are identical under both.
#' @param allow_unbalanced_panel Logical, as in `did::att_gt`. On an
#'   unbalanced panel, `FALSE` (the default) first drops every unit not
#'   observed in all periods; `TRUE` keeps them and uses the
#'   repeated-cross-section estimators of Sant'Anna and Zhao (2020), as
#'   `did` does. Ignored on a balanced panel.
#' @param first_treat Optional name of a column holding the period each
#'   unit is first treated, 0 if never -- `did::att_gt`'s `gname`. If
#'   omitted, the cohort is inferred as the first period in which the unit
#'   is observed with `treatment == 1`. That is identical on a balanced
#'   panel, but under `allow_unbalanced_panel = TRUE` a unit whose adoption
#'   period is unobserved would land in a later cohort, so pass it there
#'   (a warning says so when it matters).
#' @param anticipation Number of periods before treatment in which units
#'   may already respond, as `did::att_gt`'s `anticipation` (default 0).
#'   Cohort g's post-treatment cells are compared with period g - a - 1,
#'   not-yet-treated controls must be untreated a periods later, and the
#'   pre-test uses only event times before -a.
#' @param weight Optional name of a column of sampling weights, as
#'  `did::att_gt`'s `weightsname`: non-negative with a positive mean. Each
#'  cell's estimator uses them as DRDID does (normalized to mean 1); when
#'  they change over time a panel cell takes them from the earlier of its two
#'  periods, as did does by default (its `fix_weights` options are not
#'  offered), and an unbalanced panel gives each row its own. The
#'  aggregations weight cohorts by their weighted size (`w_cohort` in
#'  `att_gt`). Weighted fits run in R.
#' @return An object of class `didgpu_cs_result`:
#'   \itemize{
#'     \item `att_gt`: long-form data.frame of ATT(g, t) estimates.
#'     \item `aggregation`: the chosen aggregation summary
#'           (event-study / group / calendar / overall).
#'     \item `placebo`: the pre-treatment test: `per_event` (pre-treatment
#'           cells by event time, as did's dynamic aggregation) and
#'           `wald_stat` and `joint_pval` (did's Wald pre-test; NA where it has
#'           none).
#'     \item `args`: the canonical args bundle (for re-aggregation).
#'   }
#'
#' @references
#' Callaway, B. and Sant'Anna, P. (2021). "Difference-in-Differences
#' with multiple time periods." *Journal of Econometrics* 225(2): 200-230.
#' @examples
#' \donttest{
#' p <- didgpu_simulate_panel(n_units = 100L, n_periods = 12L,
#'                             tau_profile = c(0.5, 1.0), seed = 17L)
#' fit <- didgpu_cs(p, "Y", "unit", "period", "D",
#'                   est_method = "OR", aggregation = "event",
#'                   bootstrap_reps = 0L, backend = "r", verbose = FALSE)
#' print(fit)
#' }
#' @export
didgpu_cs <- function(
    df, outcome, group, time, treatment,
    control_group = c("never", "notyet"),
    est_method    = c("DR", "OR", "IPW"),
    aggregation   = c("event", "group", "calendar", "overall"),
    covariates    = NULL,
    bootstrap_reps = 0L,
    bootstrap_kind = c("cluster", "multiplier"),
    ci_level      = 95,
    seed          = 1L,
    backend       = "auto",
    verbose       = TRUE,
    base_period   = c("varying", "universal"),
    allow_unbalanced_panel = FALSE,
    first_treat   = NULL,
    anticipation  = 0,
    weight        = NULL) {
  bootstrap_kind <- match.arg(bootstrap_kind)
  base_period    <- match.arg(base_period)

  control_group <- match.arg(control_group)
  est_method    <- match.arg(est_method)
  aggregation   <- match.arg(aggregation)

  # Arg validation.
  stopifnot(is.data.frame(df) || data.table::is.data.table(df))
  for (nm in c("outcome", "group", "time", "treatment")) {
    v <- get(nm)
    if (!is.character(v) || length(v) != 1L || !nzchar(v)) {
      stop("`", nm, "` must be a single non-empty character column name.")
    }
    if (!v %in% names(df)) stop("column not in df: ", v)
  }
  if (!is.null(first_treat)) {
    if (!is.character(first_treat) || length(first_treat) != 1L ||
        !first_treat %in% names(df)) {
      stop("`first_treat` must name a column of df (did's `gname`: the ",
           "period a unit is first treated, 0 if never).")
    }
  }
  # did's own checks (pre_process_did2.R): its periods and cohorts are
  # numbers. A Date or text time column would count event time in days or
  # fail inside the estimator, so stop as did does.
  if (!is.numeric(df[[time]])) {
    stop("The time variable '", time, "' must be numeric. Please convert it.",
         call. = FALSE)
  }
  if (!is.null(first_treat) && !is.numeric(df[[first_treat]])) {
    stop("The group variable '", first_treat,
         "' must be numeric. Please convert it.", call. = FALSE)
  }
  # did (pre_process_did2.R:99-103) stops when a unit is observed twice in
  # a period, among the rows whose id and period are present; didgpu used
  # to drop both copies and carry on.
  .ok <- !is.na(df[[group]]) & !is.na(df[[time]])
  .id_t <- data.table::data.table(df[[group]][.ok], df[[time]][.ok])
  if (anyDuplicated(.id_t) > 0L) {
    stop("The value of idname must be unique (by tname). Some units are ",
         "observed more than once in a period.", call. = FALSE)
  }
  rm(.id_t, .ok)
  if (!is.null(covariates)) {
    miss <- setdiff(covariates, names(df))
    if (length(miss)) stop("covariates not in df: ", paste(miss, collapse = ", "))
  }
  bootstrap_reps <- as.integer(bootstrap_reps)
  seed <- as.integer(seed)

  # Sampling weights (did's `weightsname`), with did's checks.
  if (!is.null(weight)) {
    if (!is.character(weight) || length(weight) != 1L || !weight %in% names(df))
      stop("`weight` must name a column of df (did's `weightsname`).", call. = FALSE)
    wv <- df[[weight]]
    if (!is.numeric(wv)) stop("The weights variable '", weight, "' must be numeric.", call. = FALSE)
    # did checks the weights on the rows it keeps: those with a finite
    # outcome, period and weight, an id, a treatment and complete covariates.
    keep <- is.finite(df[[outcome]]) & is.finite(as.numeric(df[[time]])) & is.finite(wv) &
      !is.na(df[[group]]) & !is.na(df[[treatment]])
    for (cv in intersect(covariates, names(df))) keep <- keep & !is.na(df[[cv]])
    wv <- wv[keep]
    if (any(wv < 0, na.rm = TRUE) || isTRUE(mean(wv, na.rm = TRUE) <= 0))
      stop("The weights variable '", weight, "' must be non-negative with a positive mean.", call. = FALSE)
    rng <- tapply(wv, .exact_id(df[[group]][keep]), function(v) diff(range(v, na.rm = TRUE)))
    if (any(rng > .Machine$double.eps^0.5, na.rm = TRUE))
      message("Time-varying weights detected. For balanced panel data, the default ",
              "behavior uses the weight from the earlier of the two time periods in ",
              "each 2x2 comparison (the base period for post-treatment cells); for ",
              "unbalanced panel data, each observation carries its own ",
              "period-specific weight.")
  }

  # did's checks and note on anticipation (utility_functions.R, att_gt.R).
  if (!is.numeric(anticipation))
    stop("anticipation must be numeric. Please convert it.", call. = FALSE)
  if (length(anticipation) != 1L || is.na(anticipation) || !is.finite(anticipation))
    stop("anticipation must be a single finite non-missing number. Please check your arguments.", call. = FALSE)
  if (anticipation < 0 || anticipation != round(anticipation))
    stop("anticipation must be a non-negative whole number. Please check your arguments.", call. = FALSE)
  if (anticipation > 0)
    message("Note: anticipation = ", anticipation, ". Never-treated units (with group status 0 or Inf) ",
            "are assumed to never anticipate treatment. Anticipation only applies to eventually-treated units.")

  # Resolve backend. didgpu()'s names are accepted; anything else (a typo)
  # used to run in R without a word.
  if (!is.character(backend) || length(backend) != 1L ||
      !backend %in% c("auto", "r", "cuda", "cpu", "reference"))
    stop("`backend` must be \"auto\", \"r\" or \"cuda\".", call. = FALSE)
  cuda_ok <- isTRUE(tryCatch(didgpu_has_cuda_support(),
                              error = function(e) FALSE))
  # "auto" is the R backend: its bootstraps give the same SEs on every
  # machine. The GPU bootstraps resample the influence functions with their
  # own draws, so they are used only when asked for.
  # The GPU paths take no weights.
  resolved_backend <- if (identical(backend, "cuda") && cuda_ok && is.null(weight)) "cuda" else "r"

  args <- list(
    outcome = outcome, group = group, time = time, treatment = treatment,
    control_group = control_group, est_method = est_method,
    aggregation = aggregation, covariates = covariates,
    bootstrap_reps = bootstrap_reps,
    bootstrap_kind = bootstrap_kind,
    ci_level = ci_level,
    seed = seed, backend = resolved_backend,
    base_period = base_period,
    allow_unbalanced_panel = isTRUE(allow_unbalanced_panel),
    first_treat = first_treat,
    anticipation = anticipation,
    weight = weight,
    verbose = verbose
  )

  # All three methods (OR / IPW / DR) and both control groups
  # (never / notyet) now go through the unified .cs_compute_att_gt
  # dispatcher. Covariates supported across all three.
  # The estimation code never sees the user's column names (.safe_columns).
  safe <- .safe_columns(df, args)
  # Numeric unit ids become 1, 2, ... in their sorted order. The estimation code
  # keys units by as.character(), which keeps 15 significant digits, so
  # numeric ids such as 1e15 + 1 and 1e15 + 2 were taken for one unit.
  safe$df[[safe$args$group]] <- .exact_id(safe$df[[safe$args$group]])
  att_gt <- .cs_compute_att_gt(safe$df, safe$args, verbose = verbose)
  if (bootstrap_reps > 0L) {
    boot_kind <- args$bootstrap_kind %||% "cluster"
    if (boot_kind == "multiplier") {
      att_gt <- .cs_multiplier_bootstrap_se(att_gt, args, verbose = verbose)
    } else if (identical(args$backend, "cuda")) {
      # GPU IF-shortcut cluster bootstrap. Falls back to the per-rep
      # R recomputation if CUDA returns NULL.
      att_gt_cuda <- .cs_cluster_bootstrap_cuda(att_gt, args)
      att_gt <- if (!is.null(att_gt_cuda)) att_gt_cuda
                else .cs_bootstrap_se(safe$df, safe$args, att_gt, verbose = verbose)
    } else {
      att_gt <- .cs_bootstrap_se(safe$df, safe$args, att_gt, verbose = verbose)
    }
  } else {
    att_gt <- .cs_analytic_cell_se(att_gt, args)
  }
  agg <- .cs_aggregate(att_gt, aggregation, args)
  placebo <- .cs_placebo_test(att_gt, args)
  out <- structure(list(
    att_gt      = att_gt,
    aggregation = agg,
    placebo     = placebo,
    args        = args
  ), class = c("didgpu_cs_result", "list"))
  return(out)
}


#' Re-aggregate a fitted didgpu_cs result with a different scheme
#'
#' The counterpart of `did::aggte()`, with its window options. Like
#' `aggte()`, the `"event"`, `"group"` and `"calendar"` aggregations also
#' carry did's overall summary: the average of the post-treatment event
#' times, the cohort-share weighted average of the cohorts, or the average
#' of the calendar periods. It is the `"overall"` attribute of
#' `fit$aggregation` (`overall.att` and `overall.se` in did), and is printed.
#'
#' @param fit A `didgpu_cs_result` object.
#' @param aggregation One of `"event"`, `"group"`, `"calendar"`, `"overall"`
#'   (did's `"dynamic"`, `"group"`, `"calendar"` and `"simple"`).
#' @param min_e,max_e The shortest and longest event time e = t - g, in the
#'   panel's time units, to keep, as in `did::aggte()`. They bound the event
#'   times of `"event"` and the cells of `"group"` and `"overall"`. Default
#'   `-Inf` and `Inf`.
#' @param balance_e Optional event time (`"event"` only): keep only the
#'   cohorts with an estimate at every event time from 0 to `balance_e`,
#'   so that each event time averages the same cohorts, as in
#'   `did::aggte()`.
#' @return The same `didgpu_cs_result` with a new `aggregation` slot.
#'   `"calendar"` ignores `min_e`, `max_e` and `balance_e`, and `"group"`
#'   and `"overall"` ignore `balance_e`, with a warning, as did does.
#' @details The window options follow did's development version
#'   (2.5.1.906 on GitHub). did 2.5.1 on CRAN ignores `min_e` for `"group"`
#'   and `"overall"`, counts `max_e` there in periods rather than time
#'   units, and keeps under `balance_e` every cohort observed long enough
#'   even if it lacks an estimate at some event time; the results differ
#'   from it in those cases, and on irregularly spaced periods.
#' @examples
#' \donttest{
#' p <- didgpu_simulate_panel(n_units = 100L, n_periods = 8L, seed = 3L)
#' fit <- didgpu_cs(p, "Y", "unit", "period", "D", backend = "r",
#'                  verbose = FALSE)
#' ev <- didgpu_cs_aggregate(fit, "event", min_e = -2, max_e = 3)
#' attr(ev$aggregation, "overall")
#' }
#' @export
didgpu_cs_aggregate <- function(fit, aggregation = c("event", "group",
                                                       "calendar", "overall"),
                                min_e = -Inf, max_e = Inf, balance_e = NULL) {
  stopifnot(inherits(fit, "didgpu_cs_result"))
  aggregation <- match.arg(aggregation)
  for (nm in c("min_e", "max_e")) {
    v <- get(nm)
    if (!is.numeric(v) || length(v) != 1L || is.na(v)) {
      stop("`", nm, "` must be a single number.", call. = FALSE)
    }
  }
  if (!is.null(balance_e) && (!is.numeric(balance_e) ||
      length(balance_e) != 1L || is.na(balance_e) || balance_e < 0 ||
      balance_e != round(balance_e))) {
    stop("`balance_e` must be a non-negative whole number.", call. = FALSE)
  }
  args <- fit$args
  args$min_e <- if (is.finite(min_e) || min_e > 0) min_e
  args$max_e <- if (is.finite(max_e) || max_e < 0) max_e
  args$balance_e <- balance_e
  agg <- .cs_aggregate(fit$att_gt, aggregation, args)
  fit$aggregation <- agg
  args$aggregation <- aggregation
  fit$args <- args
  fit
}


#' Print method for didgpu_cs_result
#' @param x A `didgpu_cs_result`.
#' @param ... Unused.
#' @return The input invisibly.
#' @export
print.didgpu_cs_result <- function(x, ...) {
  cat(sprintf("Callaway-Sant'Anna estimate (method = '%s', controls = '%s')\n",
              x$args$est_method, x$args$control_group))
  cat(sprintf("  %d ATT(g, t) cells across %d cohort(s)\n",
              nrow(x$att_gt), length(unique(x$att_gt$g))))
  cat(sprintf("  bootstrap reps  : %d\n", x$args$bootstrap_reps %||% 0L))
  cat(sprintf("\nAggregation: %s\n", x$args$aggregation))
  print(x$aggregation)
  ov <- attr(x$aggregation, "overall")
  if (!is.null(ov)) {
    cat(sprintf("\nOverall summary of ATT's based on %s aggregation:\n",
                c(event = "event-study", group = "group/cohort",
                  calendar = "calendar time")[[x$args$aggregation]]))
    print(ov, row.names = FALSE)
  }
  cat("\nFor a different aggregation: didgpu_cs_aggregate(fit, 'event'|'group'|'calendar'|'overall')\n")
  invisible(x)
}


.cs_not_implemented <- function(est_method, control_group) {
  stop(sprintf(
    paste("didgpu_cs(est_method = '%s', control_group = '%s') is",
          "scaffolded but not yet implemented.\nv1 supports OR + never-",
          "treated controls + no covariates. Roadmap:\n",
          "  1. OR with covariates (linear regression on Y change ~ X)\n",
          "  2. IPW (inverse propensity weight)\n",
          "  3. DR (doubly-robust, the preferred CS estimator)\n",
          "  4. control_group = 'notyet' (use not-yet-treated as controls)\n",
          "Reference: did package by Brantly Callaway."),
    est_method, control_group), call. = FALSE)
}


# Without a bootstrap, the analytic SE of each ATT(g,t) from its influence
# function, as did::att_gt(bstrap = FALSE) reports it: that of an
# aggregation of the one cell (whose weight correction is then zero), so
# that unbalanced panels map the influence function onto units as the
# aggregations do; NA when it is zero.
#' @keywords internal
#' @noRd
.cs_analytic_cell_se <- function(att_gt, args) {
  IF <- attr(att_gt, "IF_per_cell")
  units <- attr(att_gt, "units")
  if (is.null(att_gt) || !nrow(att_gt) || length(IF) != nrow(att_gt) ||
      is.null(units)) {
    return(att_gt)
  }
  se <- vapply(seq_len(nrow(att_gt)), function(k) {
    if (is.na(att_gt$att[k])) return(NA_real_)
    .cs_level_se(seq_len(nrow(att_gt)) == k, att_gt, IF, units,
                 attr(att_gt, "F_g_per_unit"), length(units))
  }, numeric(1))
  se <- .cs_se_or_na(se)
  z <- stats::qnorm(0.5 + (args$ci_level %||% 95) / 200)
  att_gt$se <- se
  att_gt$ci_low  <- att_gt$att - z * se
  att_gt$ci_high <- att_gt$att + z * se
  att_gt
}
