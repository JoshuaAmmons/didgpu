# ============================================================================
# didgpu_fect: counterfactual-prediction DiD estimators
#
# Companion family of estimators to the de Chaisemartin / D'Haultfoeuille
# core in `didgpu()`. fect (Liu, Wang, Xu 2024) estimates Y(0) for
# treated units using a model fit on controls only, then reports
# ATT = mean over (group, time) treated cells of (Y_observed - Y_predicted).
#
# Three estimation methods:
#   "fe"  — two-way fixed effects (iterative demeaning until convergence)
#   "ife" — interactive fixed effects (Bai 2009): low-rank factor model
#           Y = u_i + v_t + lambda_i' F_t + epsilon  with r factors,
#           fit by alternating between demeaning and a rank-r SVD
#   "mc"  — matrix completion (Athey et al. 2021): low-rank recovery
#           via nuclear-norm soft-thresholding on the controls-only matrix
#
# All three benefit from GPU acceleration:
#   - "fe":  iterated weighted sums (group/time fixed-effect updates)
#   - "ife": dense SVD inside each iteration → cuSOLVER cusolverDnDgesvdj
#   - "mc":  soft-thresholded SVD per iteration → same kernel as ife
#
# Status: scaffolded. The R-side public API is stable; the actual
# estimation logic is not yet implemented — each method raises a
# NotImplementedError with a roadmap message. Once implemented, the
# CUDA / Rcpp+Eigen backends compose with the same checkpoint /
# resume / parallel-bootstrap infrastructure that didgpu() already uses.
#
# Design notes for the eventual implementation:
#   - Panel preparation reuses .prep_panel() with adjustments (need the
#     control-only matrix Y_c, the treatment mask M, and a balanced
#     time index — same primitives).
#   - The bootstrap loop reuses .cluster_resample() and the per-cell
#     checkpoint format (one .rds per bootstrap rep, manifest.csv).
#   - The orchestrator reuses didgpu()'s outer loop almost verbatim;
#     only the per-cell fit function differs.
#   - The S3 result class is `didgpu_fect_result`, parallel to
#     `didgpu_result`. The print / coef / confint / vcov / plot methods
#     inherit from a shared base.
# ============================================================================


#' Counterfactual-prediction DiD estimators (fect family)
#'
#' Fits one of three counterfactual-prediction estimators (Liu, Wang, Xu
#' 2024) on a panel and returns an estimate of the average treatment
#' effect on the treated (ATT) along with placebo-style robustness
#' diagnostics. The three methods differ in how they model the
#' counterfactual outcome Y(0):
#'
#' \itemize{
#'   \item `"fe"`  — two-way fixed effects (unit + time FE), no factor
#'         loadings. Fast; requires the strict parallel-trends
#'         assumption.
#'   \item `"ife"` — interactive fixed effects (Bai 2009): unit FE +
#'         time FE + `r` latent factors `lambda_i' F_t`. Relaxes
#'         parallel trends to allow unit-specific time-varying
#'         confounders.
#'   \item `"mc"`  — matrix completion (Athey et al. 2021): low-rank
#'         recovery of the control-only outcome matrix via
#'         nuclear-norm soft-thresholding. No need to choose `r`
#'         in advance.
#' }
#'
#' All three share the per-cell checkpoint + resume + parallel
#' bootstrap infrastructure of [didgpu()].
#'
#' @details
#' Periods in which no unit is untreated are left out with a warning, as in
#' 'fect': nothing identifies their period effect. If every unit is treated in
#' the end, the last periods are like that. A row with a missing outcome is not
#' an untreated period, but its treatment still counts for the timing. A missing
#' treatment is an error.
#'
#' @inheritParams didgpu
#' @param method One of `"fe"`, `"ife"`, `"mc"`. Default `"fe"`.
#' @param min_T0 Integer. Minimum number of UNTREATED periods a unit
#'   must have to be kept. A unit's counterfactual is identified only
#'   from its untreated observations: the unit fixed effect needs at
#'   least one, an r-factor loading needs several. Units below the
#'   threshold are dropped with a warning and the count is returned as
#'   `$n_units_dropped`. `NULL` (the default) follows fect's rule: `1`
#'   for `method = "fe"`, `5` for `"ife"` and `"mc"`. Because the
#'   defaults differ by method, `method = "ife", r = 0` does NOT
#'   generally equal `method = "fe"`; they fit different samples. Pass
#'   `min_T0 = 1` to make them agree. Mirrors `min.T0` in fect.
#' @param r Integer. For method `"ife"`, the number of latent factors.
#'   Default `2L`. Ignored for `"fe"` and `"mc"`.
#' @param lambda Numeric or NULL. For method `"mc"`, the nuclear-norm
#'   penalty parameter, on the scale of `fect::fect()`'s `lambda`: the
#'   singular values of the residual outcome matrix divided by N T are
#'   soft-thresholded at `lambda`. If NULL (default), chosen by
#'   cross-validation over a default grid. Ignored for `"fe"` and `"ife"`.
#' @param tol Numeric. Convergence tolerance for the iterative methods
#'   (`"fe"`, `"ife"`, `"mc"`): the relative change of the fit between
#'   passes, as in `fect::fect()`. Default `1e-5`, fect's default since
#'   'fect' 2.4.5, so the
#'   default call gives fect's numbers; a smaller value fits closer to
#'   the least-squares solution. With `method = "mc"` and `lambda`
#'   chosen by cross-validation the fit stops at `max(tol, 1e-3)`, as in
#'   fect.
#' @param max_iter Integer. Maximum iterations for `"ife"` and `"mc"`
#'   (fect's `max.iteration`; `"fe"` stops after 500, as in fect).
#'   Default `5000L`, fect's default since 'fect' 2.4.5.
#' @param verbose Logical. Print one line per completed cell. Default TRUE.
#' @param bootstrap_reps Integer. Number of bootstrap iterations (fect's
#'   `nboots`; default 200, as in fect). The replicates are fect's: treated,
#'   control and reversing units are drawn separately, each replicate from the
#'   random-number stream `fect(se = TRUE, seed = )` gives it on its default
#'   (parallel) path, so the SEs are fect's.
#' @param seed Integer. RNG seed for bootstrap iter 1 onward (iter 0 is
#'   the deterministic point estimate). Replicate j is drawn from fect's j-th
#'   random-number stream of `seed`.
#'   With `method = "mc"`, no `lambda` and `bootstrap_reps > 0`,
#'   the cross-validation folds are drawn after `set.seed(seed)`, as
#'   `fect(se = TRUE, seed = )` does; with `bootstrap_reps = 0` they
#'   come from the session's random-number stream, as with
#'   `fect(se = FALSE)`.
#'
#' @return An object of class `didgpu_fect_result` — same general shape
#'   as `didgpu_result`: the effects table and the ATE, with the same S3
#'   methods. It has no placebos; [didgpu_fect_placebo()] runs fect's placebo
#'   test.
#'
#' @references
#' - Liu, L., Wang, Y., and Xu, Y. (2024). "A practical guide to
#'   counterfactual estimators for causal inference with time-series
#'   cross-sectional data." *American Journal of Political Science*.
#' - Bai, J. (2009). "Panel data models with interactive fixed
#'   effects." *Econometrica* 77 (4): 1229-1279.
#' - Athey, S., Bayati, M., Doudchenko, N., Imbens, G., and Khosravi, K.
#'   (2021). "Matrix completion methods for causal panel data models."
#'   *JASA* 116 (536): 1716-1730.
#'
#' @examples
#' p <- didgpu_simulate_panel(n_units = 40L, n_periods = 12L, seed = 17L)
#' p$D <- as.integer(p$D >= 0.5)
#' fit <- didgpu_fect(p, outcome = "Y", group = "unit",
#'                    time = "period", treatment = "D",
#'                    method = "fe", bootstrap_reps = 5L, verbose = FALSE)
#' print(fit)
#'
#' @export
didgpu_fect <- function(
    df,
    outcome,
    group,
    time,
    treatment,
    method         = c("fe", "ife", "mc"),
    min_T0         = NULL,
    effects        = 1L,
    r              = 2L,
    lambda         = NULL,
    tol            = 1e-5,
    max_iter       = 5000L,
    bootstrap_reps = 200L,
    seed           = 1L,
    checkpoint_dir = NULL,
    backend        = "auto",
    n_workers      = 1L,
    verbose        = TRUE) {

  method <- match.arg(method)

  # Common arg validation (mirrors didgpu()).
  stopifnot(is.data.frame(df) || data.table::is.data.table(df))
  for (nm in c("outcome", "group", "time", "treatment")) {
    v <- get(nm)
    if (!is.character(v) || length(v) != 1L || !nzchar(v)) {
      stop("`", nm, "` must be a single non-empty character column name.")
    }
    if (!v %in% names(df)) stop("column not in df: ", v)
  }
  effects <- as.integer(effects %||% 1L)
  bootstrap_reps <- as.integer(bootstrap_reps)
  seed <- as.integer(seed)
  n_workers <- as.integer(n_workers)

  # All three methods (fe, ife, mc) are now implemented.

  # Resolve backend: cuda > r. CUDA fect kernel is in src/cuda_fect_fe.cu;
  # if not built, fall back to the r-side reference implementation.
  cuda_ok <- isTRUE(tryCatch(didgpu_has_cuda_support(),
                              error = function(e) FALSE))
  resolved_backend <- if (backend %in% c("auto", "cuda") && cuda_ok) "cuda"
                       else "r"

  # Canonical args bundle. `placebo = 0L` is fixed for fect: placebos
  # aren't part of the fect_fe estimator (no pre-period DID concept).
  # Kept in the bundle so didgpu_init_checkpoint can use the same meta
  # schema as didgpu().
  args <- list(
    outcome = outcome, group = group, time = time, treatment = treatment,
    method = method, effects = effects, placebo = 0L,
    r = r, lambda = lambda,
    tol = tol, max_iter = max_iter,
    bootstrap_reps = bootstrap_reps, seed = seed,
    boot_off = if (isTRUE(seed < 0)) 0L else seed,   # see didgpu()
    backend = resolved_backend
  )

  # Per-iter fit closure: pick the right implementation.
  fit_one <- switch(method,
    fe  = .fect_fe_one_iter,
    ife = .fect_ife_one_iter,
    mc  = .fect_mc_one_iter,
    stop("unknown method")
  )

  # ---- drop units with too few untreated periods (min_T0) --------------
  # A unit's counterfactual is only identified from its UNTREATED
  # observations: the unit fixed effect needs at least one, and an
  # r-factor loading needs several. fect applies a minimum and drops the
  # rest (fect.default):
  #
  #     method "fe"                        -> min.T0 = 1
  #     method "ife" / "mc" / "both" / ...  -> min.T0 = 5
  #
  # didgpu kept every unit and extrapolated, which is where the large
  # errors came from. On a 100-unit panel with a strong 2-factor
  # structure and a true ATT of 1.0, method "ife" returned -0.177 with
  # all units and +0.977 once the 16 units with fewer than 5 untreated
  # periods were dropped -- the same 84 units fect keeps.
  #
  # This subsumes the always-treated case: those units have zero
  # untreated periods and fail any min_T0 >= 1. Retaining them put their
  # whole LEVEL into the residual (a known-zero DGP reported +1.63).
  min_T0 <- .fect_min_T0(min_T0, method)
  .kept <- .fect_drop_units(df, outcome, group, time, treatment, min_T0)
  df <- .kept$df
  # The mc backend caches its cross-validated lambda on `df` by reference
  # (data.table::setattr) for the bootstrap replicates of THIS call. `df`
  # can be the caller's own data frame, so the cache is cleared before and
  # after: a stale one made a later call on the same data skip its CV.
  data.table::setattr(df, "didgpu_mc_lambda_cv", NULL)
  on.exit(data.table::setattr(df, "didgpu_mc_lambda_cv", NULL), add = TRUE)
  data.table::setattr(df, "didgpu_mc_validF", NULL)
  on.exit(data.table::setattr(df, "didgpu_mc_validF", NULL), add = TRUE)
  data.table::setattr(df, "didgpu_boot_rng", NULL)
  on.exit(data.table::setattr(df, "didgpu_boot_rng", NULL), add = TRUE)
  n_units_dropped  <- .kept$n_dropped
  n_always_treated <- .kept$n_always_treated

  args$min_T0 <- min_T0
  .mats <- .fect_build_matrices(df, outcome, group, time, treatment)
  periods_dropped <- .mats$periods_dropped
  if (length(periods_dropped)) {
    if (!any(.mats$M == 1L & !is.na(.mats$Y))) {
      stop("No treated observation is left: no unit is untreated in any period ",
           "with treated units, so the effect is not identified.", call. = FALSE)
    }
    warning("didgpu_fect: left out the period(s) without an untreated ",
            "observation: ", paste(periods_dropped, collapse = ", "), ". The ",
            "effects there are not identified. This matches fect.",
            call. = FALSE)
  }

  .fect_warn_unlinked(.mats$M == 0L & !is.na(.mats$Y),
                      .mats$M == 1L & !is.na(.mats$Y))

  ph <- .panel_hash(df, outcome, group, time, treatment)

  # ---- checkpoint init / load ----
  if (!is.null(checkpoint_dir)) {
    manifest_path <- file.path(checkpoint_dir, "manifest.csv")
    if (file.exists(manifest_path)) {
      chk <- didgpu_load_checkpoint(checkpoint_dir)
      .fect_check_meta(chk$meta, ph, args)
      manifest <- chk$manifest
      if (verbose) {
        message(sprintf("[didgpu_fect] resuming %s: %d/%d cells already done",
                        checkpoint_dir, nrow(manifest), bootstrap_reps + 1L))
      }
    } else {
      pkgv <- tryCatch(as.character(utils::packageVersion("didgpu")),
                       error = function(e) "0.0.0.dev")
      meta <- c(args, list(panel_hash = ph, package_version = pkgv,
                           fect_rev = .fect_cell_rev))
      didgpu_init_checkpoint(checkpoint_dir, meta)
      manifest <- .empty_manifest()
    }
  } else {
    manifest <- .empty_manifest()
  }

  # ---- iter plan ----
  todo <- .cells_todo(manifest, bootstrap_reps)
  n_total <- bootstrap_reps + 1L
  n_done0 <- n_total - length(todo)

  in_memory <- list()
  diag0 <- NULL          # convergence diagnostics of the point estimate
  store <- function(iter, value, k) {
    if (!is.null(checkpoint_dir)) {
      .save_cell(checkpoint_dir, b = iter, value = value,
                 wall_seconds = value$wall_seconds_total)
    } else {
      in_memory[[as.character(iter)]] <<- value
    }
    if (verbose) {
      message(sprintf("[didgpu_fect] cell b=%-5d  %.2fs   (%d/%d total)",
                      iter, value$wall_seconds_total, n_done0 + k, n_total))
    }
  }
  timed_fit <- function(iter) {
    t0 <- Sys.time()
    value <- fit_one(df, args, if (iter == 0L) 0L else (args$boot_off + iter))
    value$wall_seconds_total <- as.numeric(difftime(Sys.time(), t0,
                                                    units = "secs"))
    value
  }
  if (0L %in% todo) {
    value <- timed_fit(0L)
    # The solver reports iter / delta / lambda per cell, but nothing
    # used to surface them, so a caller could not tell a converged fit
    # from one that exhausted max_iter. Keep the point estimate's.
    diag0 <- list(
      iter      = value$fect_iter      %||% NA_integer_,
      delta     = value$fect_delta     %||% NA_real_,
      converged = if (!is.null(value$fect_delta) && is.finite(value$fect_delta))
                    isTRUE(value$fect_delta <= (value$fect_tol %||% args$tol %||% 1e-5)) else NA,
      tol       = value$fect_tol %||% args$tol %||% NA_real_,
      max_iter  = args$max_iter %||% NA_integer_,
      lambda    = value$fect_lambda    %||% NA_real_,
      n_nonzero_singular = value$fect_n_nonzero %||% NA_integer_
    )
    store(0L, value, 1L)
  } else if (method == "mc" && !is.null(checkpoint_dir) && length(todo)) {
    # Resumed with the point estimate on disk: its cross-validated lambda
    # and whether it kept a factor are what the replicates are refitted
    # with (they used the default lambda, and the penalised fit).
    c0 <- file.path(checkpoint_dir, "cells", "b0000.rds")
    v0 <- if (file.exists(c0)) readRDS(c0) else NULL
    v0 <- v0$value %||% v0
    if (!is.null(v0$fect_lambda) && is.null(lambda))
      data.table::setattr(df, "didgpu_mc_lambda_cv", as.numeric(v0$fect_lambda))
    vf <- v0$fect_validF %||% (if (!is.null(v0$fect_n_nonzero)) v0$fect_n_nonzero > 0L)
    if (!is.null(vf)) data.table::setattr(df, "didgpu_mc_validF", isTRUE(vf))
    if (!is.null(v0$fect_boot_rng))
      data.table::setattr(df, "didgpu_boot_rng", v0$fect_boot_rng)
  }
  boot <- setdiff(todo, 0L)
  done <- length(todo) - length(boot)
  if (n_workers > 1L && length(boot) > 1L) {
    # As in didgpu(): workers load the copy of didgpu this session uses, every
    # replicate sets its own seed, and the cells are stored here.
    cl <- parallel::makeCluster(min(n_workers, length(boot)))
    on.exit(parallel::stopCluster(cl), add = TRUE)
    load_here <- function(lib) {
      suppressMessages(library("didgpu", lib.loc = lib, character.only = TRUE))
      NULL
    }
    environment(load_here) <- globalenv()
    parallel::clusterCall(cl, load_here, dirname(find.package("didgpu")))
    run <- function(iter, df, args, seed, name) {
      f <- utils::getFromNamespace(name, "didgpu")
      t0 <- Sys.time()
      v <- f(df, args, args$boot_off + iter)
      v$wall_seconds_total <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
      v
    }
    environment(run) <- globalenv()
    # In batches, so that a crash loses at most one.
    for (b in split(boot, (seq_along(boot) - 1L) %/% (8L * length(cl)))) {
      got <- parallel::parLapplyLB(cl, b, run, df = df, args = args, seed = seed,
                                   name = sprintf(".fect_%s_one_iter", method))
      for (k in seq_along(b)) { done <- done + 1L; store(b[k], got[[k]], done) }
    }
  } else {
    for (iter in boot) { done <- done + 1L; store(iter, timed_fit(iter), done) }
  }

  # ---- aggregate (re-use didgpu's aggregator) ----
  cells <- if (!is.null(checkpoint_dir)) {
    didgpu_aggregate_cells(checkpoint_dir)
  } else {
    in_memory
  }
  result <- .aggregate_to_result(cells, args, ph)
  result$checkpoint_dir <- if (!is.null(checkpoint_dir)) {
    normalizePath(checkpoint_dir, winslash = "/", mustWork = FALSE)
  } else NA_character_
  result$method <- method
  result$n_always_treated_dropped <- n_always_treated
  result$n_units_dropped <- n_units_dropped
  result$min_T0 <- min_T0
  result$periods_dropped <- periods_dropped
  result$diagnostics <- diag0
  if (!is.null(diag0) && identical(diag0$converged, FALSE)) {
    warning(sprintf(
      paste0("didgpu_fect(method = '%s') did not converge: delta = %.3g ",
             "after %s iterations (tol = %.3g). Raise max_iter or loosen ",
             "tol; the estimate may be unreliable."),
      method, diag0$delta, format(diag0$iter), diag0$tol), call. = FALSE)
  }
  class(result) <- c("didgpu_fect_result", "didgpu_result", "list")
  result
}


# .fect_ife_one_iter and .fect_mc_one_iter live in R/fect_ife.R and R/fect_mc.R.

# What a checkpoint must share with the call that resumes it. The revision goes
# up when a cell's contents change meaning:
#   2  ife is the least-squares fit; cells without a revision are older
#   3  periods without an untreated observation are left out, event time per spell
#   4  fect's bootstrap replicates (stratified draws, doRNG streams, validF refits)
.fect_cell_rev <- 4L
#' @keywords internal
#' @noRd
.fect_check_meta <- function(meta, panel_hash, args) {
  again <- " Use a new checkpoint_dir, or delete this one."
  if (!isTRUE(as.integer(meta$fect_rev) == .fect_cell_rev)) {
    stop("This checkpoint was written by a different version of didgpu_fect(), ",
         "whose estimates may differ.", again, call. = FALSE)
  }
  same <- function(a, b) {
    if (is.null(a) || !length(a)) a <- NA
    if (is.null(b) || !length(b)) b <- NA
    isTRUE(all.equal(if (is.numeric(b)) as.numeric(a) else as.character(a),
                     if (is.numeric(b)) as.numeric(b) else as.character(b)))
  }
  for (k in c("outcome", "group", "time", "treatment", "method", "effects", "r",
              "lambda", "min_T0", "tol", "max_iter", "seed")) {
    if (!same(meta[[k]], args[[k]])) {
      stop("This checkpoint was written with a different `", k, "`.", again,
           call. = FALSE)
    }
  }
  # Last: another method or setting also keeps other units.
  if (!same(meta$panel_hash, panel_hash)) {
    stop("This checkpoint was written for different data.", again, call. = FALSE)
  }
  invisible(TRUE)
}


# ----------------------------------------------------------------------------
# Per-method stubs. Each raises a clear NotImplemented with a roadmap
# pointer. Once implementation lands, these become the per-cell fit
# functions (one bootstrap rep) and the orchestrator (didgpu_fect)
# wires them through the existing checkpoint / parallel infrastructure.
# ----------------------------------------------------------------------------

# Retained as a sentinel for any future method names that get added to
# the public dispatcher before their implementation lands. All three
# current methods (fe, ife, mc) ARE implemented.
.not_implemented_fect <- function(method) {
  stop(sprintf(
    "didgpu_fect(method = '%s') is not yet implemented.", method),
    call. = FALSE)
}


# fect's checks on its input (fect.default): the treatment is 0/1, with both
# values present; it, the unit and the period are never missing; and units or
# periods without a single outcome leave the sample. A row without an outcome
# otherwise stays, because its treatment still dates the unit's first treated
# period.
#' @keywords internal
#' @noRd
.fect_check_input <- function(df, outcome, group, time, treatment) {
  # fect reads a factor id or time column as its labels, in sorted order
  # (fect.default: as.character(), then as.factor()); the level order is not
  # used. A factor whose levels were not in that order put the periods out of
  # order, and the effects by event time came out NA.
  for (v in unique(c(group, time))) {
    if (is.factor(df[[v]])) df[[v]] <- as.character(df[[v]])
  }
  # Numeric ids as 1, 2, ... (see .exact_id): fect, and didgpu before, took
  # ids such as 1e15 + 1 and 1e15 + 2 for one unit.
  df[[group]] <- .exact_id(df[[group]])
  # fect checks this first (fect.default), on every row, a missing id or
  # period included; didgpu used to keep one copy of a duplicated row.
  if (anyDuplicated(paste(df[[group]], "_", df[[time]], sep = "")) > 0L) {
    stop("Observations are not uniquely defined by unit and time indicators.",
         call. = FALSE)
  }
  for (v in c(treatment, group, time)) {
    if (anyNA(df[[v]])) {
      stop("Missing values in variable \"", v, "\". Remove those rows first.",
           call. = FALSE)
    }
  }
  if (!setequal(unique(as.numeric(df[[treatment]])), c(0, 1))) {
    stop("Error values in variable \"", treatment, "\": the treatment must be ",
         "0 or 1, with both present.", call. = FALSE)
  }
  seen <- !is.na(df[[outcome]])
  keep <- df[[group]] %in% df[[group]][seen] & df[[time]] %in% df[[time]][seen]
  if (all(keep)) df else df[keep, , drop = FALSE]
}


# Drop the units with fewer than `min_T0` untreated periods (see didgpu_fect()).
#' @keywords internal
#' @noRd
.fect_drop_units <- function(df, outcome, group, time, treatment, min_T0) {
  df <- .fect_check_input(df, outcome, group, time, treatment)
  .grp_vec <- as.character(df[[group]])
  .trt_vec <- df[[treatment]]
  # Only periods with an outcome count: the others say nothing about the unit.
  .n_untreated <- tapply(.trt_vec == 0 & !is.na(df[[outcome]]), .grp_vec, sum)
  .drop <- names(.n_untreated)[.n_untreated < min_T0]
  n_units_dropped  <- length(.drop)
  n_always_treated <- sum(.n_untreated < 1L)
  if (n_units_dropped > 0L) {
    if (n_units_dropped == length(.n_untreated)) {
      stop(sprintf(paste0("every unit has fewer than min_T0 = %d untreated ",
                          "periods, so no counterfactual is identified."),
                   min_T0), call. = FALSE)
    }
    if (all(.grp_vec[.trt_vec != 0] %in% .drop)) {
      stop(sprintf(paste0("All treated units have been removed: each has fewer ",
                          "than min_T0 = %d untreated periods. Please specify ",
                          "a smaller min_T0."), min_T0), call. = FALSE)
    }
    df <- df[!.grp_vec %in% .drop, , drop = FALSE]
    warning(sprintf(
      paste0("didgpu_fect: dropped %d unit(s) with fewer than min_T0 = %d ",
             "untreated period(s)%s. Their counterfactuals are not ",
             "identified from their own history; retaining them biases the ",
             "ATT. This matches fect's min.T0 rule (1 for \"fe\", 5 for ",
             "\"ife\"/\"mc\")."),
      n_units_dropped, min_T0,
      if (n_always_treated > 0L)
        sprintf(", of which %d are always-treated", n_always_treated) else ""),
      call. = FALSE)
  }
  list(df = df, n_dropped = n_units_dropped, n_always_treated = n_always_treated)
}


#' @keywords internal
#' @noRd
.fect_min_T0 <- function(min_T0, method) {
  if (is.null(min_T0)) min_T0 <- if (identical(method, "fe")) 1L else 5L
  min_T0 <- as.integer(min_T0)
  if (length(min_T0) != 1L || is.na(min_T0) || min_T0 < 1L) {
    stop("`min_T0` must be a positive integer.", call. = FALSE)
  }
  min_T0
}


# ---- fect's bootstrap draw ---------------------------------------------------
# fect(se = TRUE, seed = s) on its default (parallel) path resamples, for
# replicate j, from the random-number stream doRNG gives task j: set.seed(s),
# then the generator switched to "L'Ecuyer-CMRG" (stream 1), each next stream
# parallel::nextRNGStream() of the one before (rngtools::RNGseq). With
# method "mc" and a cross-validated lambda, fect's CV runs between the
# set.seed(seed) and the replicates, and registerDoRNG() seeds only once:
# stream 1 is then the generator switched from the state the CV leaves
# (`base`). In that
# stream it draws the units of each class with replacement (fect_boot):
# controls, then treated, then units whose treatment reverses, again until
# every period has an untreated observation; the replicate is the treated
# draw, then the controls (reversing units first). didgpu resampled all units
# together with its own draws, so its SEs were other numbers than fect's.
#' @keywords internal
#' @noRd
.fect_boot_stream <- function(seed, iter, base = NULL) {
  ge <- globalenv()
  had <- exists(".Random.seed", envir = ge, inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = ge) else NULL
  kind <- RNGkind()
  on.exit({
    suppressWarnings(RNGkind(kind[1L], kind[2L], kind[3L]))
    if (had) assign(".Random.seed", old, envir = ge)
    else if (exists(".Random.seed", envir = ge, inherits = FALSE))
      rm(".Random.seed", envir = ge)
  })
  if (!is.null(base)) {
    assign(".Random.seed", base, envir = ge)
    if (RNGkind()[1L] != "L'Ecuyer-CMRG") RNGkind("L'Ecuyer-CMRG")
  } else if (kind[1L] != "L'Ecuyer-CMRG") {
    set.seed(seed); RNGkind("L'Ecuyer-CMRG")
  } else {
    set.seed(seed, kind = "L'Ecuyer-CMRG")
  }
  s <- get(".Random.seed", envir = ge)
  for (i in seq_len(iter - 1L)) s <- parallel::nextRNGStream(s)
  list(stream = s, kind = c("L'Ecuyer-CMRG", kind[2L], kind[3L]))
}

#' @keywords internal
#' @noRd
.fect_boot_ids <- function(D, I, seed, iter, base = NULL, II = NULL, I.D = I) {
  TT <- nrow(D)
  if (is.null(II)) { II <- I; II[which(D == 1)] <- 0 }
  D.fake <- apply(D, 2, cumsum); if (is.null(dim(D.fake))) D.fake <- matrix(D.fake, nrow = TT)
  D.fake <- ifelse(D.fake > 0, 1, 0)
  # Whether there are reversals at all is fect.default's hasRevs, on the
  # cells whose treatment is observed (I.D); which units reverse is then
  # fect_boot's, on the cells whose outcome is (I). A treated cell without an
  # outcome is not a reversal: with I alone it made a third class of draws.
  D.fd <- D.fake; D.fd[which(I.D == 0)] <- 0
  hasRevs <- any(colSums(D.fd == D) != TT)
  D.fake[which(I == 0)] <- 0
  rev <- if (hasRevs) which(colSums(D.fake == D) != TT) else integer(0)
  co <- which(colSums(D) == 0)
  tr.all <- which(colSums(D) > 0)
  tr <- if (length(rev)) tr.all[!tr.all %in% rev] else tr.all
  Nco <- length(co); Ntr <- length(tr); Nrev <- length(rev)
  ok <- function(b) sum(rowSums(II[, b, drop = FALSE]) >= 1) == TT

  st <- .fect_boot_stream(seed, iter, base)
  ge <- globalenv()
  had <- exists(".Random.seed", envir = ge, inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = ge) else NULL
  kind <- RNGkind()
  on.exit({
    suppressWarnings(RNGkind(kind[1L], kind[2L], kind[3L]))
    if (had) assign(".Random.seed", old, envir = ge)
    else if (exists(".Random.seed", envir = ge, inherits = FALSE))
      rm(".Random.seed", envir = ge)
  })
  suppressWarnings(RNGkind(st$kind[1L], st$kind[2L], st$kind[3L]))
  assign(".Random.seed", st$stream, envir = ge)
  # fect's own calls, sample(x, n) included (a single control is x = 1:co).
  # fect redraws without end when no draw can cover every period; stop.
  tries <- 0L
  repeat {
    tries <- tries + 1L
    if (tries > 10000L)
      stop("No bootstrap draw gives every period an untreated observation ",
           "(10,000 draws tried; fect keeps drawing). Too few control units ",
           "for a bootstrap: set bootstrap_reps = 0.", call. = FALSE)
    if (Nrev == 0L) {
      if (Nco > 0L) {
        fake.co <- sample(co, Nco, replace = TRUE)
        fake.tr <- sample(tr, Ntr, replace = TRUE)
        b <- c(fake.tr, fake.co)
      } else b <- sample(tr, Ntr, replace = TRUE)
    } else if (Ntr > 0L) {
      if (Nco > 0L) {
        fake.co <- sample(co, Nco, replace = TRUE)
        fake.tr <- sample(tr, Ntr, replace = TRUE)
        fake.rev <- sample(rev, Nrev, replace = TRUE)
        b <- c(fake.rev, fake.tr, fake.co)
      } else {
        fake.tr <- sample(tr, Ntr, replace = TRUE)
        fake.rev <- sample(rev, Nrev, replace = TRUE)
        b <- c(fake.rev, fake.tr)
      }
    } else if (Nco > 0L) {
      fake.co <- sample(co, Nco, replace = TRUE)
      fake.rev <- sample(rev, Nrev, replace = TRUE)
      b <- c(fake.rev, fake.co)
    } else b <- sample(rev, Nrev, replace = TRUE)
    if (ok(b)) break
  }
  b
}

# The replicate panel: the drawn units in fect's order, each copy its own unit.
#' @keywords internal
#' @noRd
.fect_boot_resample <- function(df, args, iter) {
  mats <- .fect_build_matrices(df, args$outcome, args$group, args$time, args$treatment)
  D <- t(mats$M) * 1; I <- t(!is.na(mats$Y)) * 1
  b <- .fect_boot_ids(D, I, args$seed, iter, attr(df, "didgpu_boot_rng"), I.D = t(mats$dobs) * 1)
  .fect_boot_rows(df, args$group, args$time, rownames(mats$Y), b)
}

# Rows of the units drawn (`b`, positions in `units`), each copy its own unit.
#' @keywords internal
#' @noRd
.fect_boot_rows <- function(df, group, time, units, b) {
  rows <- split(seq_len(nrow(df)), factor(as.character(df[[group]]), levels = units))
  pick <- rows[b]
  out <- df[unlist(pick, use.names = FALSE), , drop = FALSE]
  out[[group]] <- rep(seq_along(b), lengths(pick))
  out <- out[order(out[[group]], out[[time]]), , drop = FALSE]
  rownames(out) <- NULL
  out
}
