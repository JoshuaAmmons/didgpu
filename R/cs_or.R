# ============================================================================
# Callaway-Sant'Anna ATT(g, t) computation. Loops over (cohort g, time t)
# cells and dispatches to the chosen inner estimator (OR / IPW / DR) on
# each cell.
#
# Includes pre-treatment cells (t < g) so the placebo / pre-trend test
# is a side-product of the same machinery.
# ============================================================================


# Per-cell ATT(g, t) computation for ALL (g, t) including pre-treatment
# placebos. Dispatches to .cs_inner_or / .cs_inner_ipw / .cs_inner_dr.
#' @keywords internal
#' @noRd
.cs_compute_att_gt <- function(df, args, verbose = TRUE) {
  d <- data.table::as.data.table(df)
  data.table::setnames(d,
    c(args$outcome, args$group, args$time, args$treatment),
    c("Y_XX", "G_XX", "T_XX", "D_XX"))
  d[, ord_XX := .I]                 # the user's row order, for did's messages
  # Sampling weights (1 without them), kept under a fixed name.
  # A copy, not a rename: the same column may also be a covariate.
  data.table::set(d, j = "W_XX",
                  value = if (is.null(args$weight)) 1 else as.numeric(d[[args$weight]]))
  data.table::setorder(d, G_XX, T_XX)

  # Covariates: keep them under their original names but pull as a
  # per-unit matrix later.
  cov_cols <- args$covariates
  has_cov <- !is.null(cov_cols) && length(cov_cols) > 0L

  # Per-unit first-treated period (Inf for never-treated).
  #
  # With `first_treat` (did's `gname`: the period a unit is first treated,
  # 0 or NA if never) the cohort is read from the data, exactly as did
  # does. Without it the cohort is inferred as the first period in which
  # the unit is OBSERVED with treatment == 1 -- which is the same thing on
  # a balanced panel, but not when the adoption-year row itself is
  # missing: the unit then lands in a later cohort. That is harmless when
  # units with gaps are dropped (the default, balancing, mode) and wrong
  # under allow_unbalanced_panel = TRUE, where it is warned about below.
  ft_col <- args$first_treat
  if (!is.null(ft_col)) {
    ft_raw <- as.numeric(df[[ft_col]])
    ft_by_row <- ft_raw[match(paste(d$G_XX, d$T_XX),
                              paste(df[[args$group]], df[[args$time]]))]
    d[, ft_row_XX := ft_by_row]
    d[, F_g_XX := {
        v <- ft_row_XX[!is.na(ft_row_XX)]
        if (!length(v) || v[1L] == 0) Inf else v[1L]
      }, by = G_XX]
    d[, ft_row_XX := NULL]
  } else {
    d[, F_g_XX := {
        if (any(D_XX == 1L, na.rm = TRUE))
          as.numeric(min(T_XX[D_XX == 1L], na.rm = TRUE))
        else Inf
      }, by = G_XX]
  }

  # ---- did's preprocessing (pre_process_did) -------------------------
  # Rows with a missing outcome, treatment or covariate are dropped first.
  keep_cols <- c("Y_XX", "T_XX", "D_XX", "W_XX", if (has_cov) cov_cols)
  # did drops rows with a missing or non-finite outcome, period or weight
  # (complete_finite_cases), and covariates that are not finite.
  fin_ok <- stats::complete.cases(d[, keep_cols, with = FALSE])
  for (v in keep_cols) if (is.numeric(d[[v]])) fin_ok <- fin_ok & is.finite(d[[v]])
  d <- d[fin_ok]
  # A cohort first treated after the last observed period is never
  # treated within the sample (did: asif_never_treated).
  # Anticipation (did's `anticipation`, a periods): a unit is affected from
  # g - a on, so every cutoff below moves by a.
  ant <- args$anticipation %||% 0
  d[is.finite(F_g_XX) & F_g_XX > max(T_XX) + ant, F_g_XX := Inf]
  # With not-yet-treated controls did leaves the cohort that stands in for
  # the never-treated under its own label; didgpu codes it Inf, and keeps
  # the label for did's small-group warning.
  d[, Glab_XX := ifelse(is.finite(F_g_XX), F_g_XX, 0)]
  # Without never-treated units nobody is left to compare with once the last
  # cohort is treated: did drops those periods, and that cohort only serves as
  # a comparison, "never" or "not yet" treated alike.
  last_as_never <- nrow(d) > 0L && all(is.finite(d$F_g_XX))
  latest_g <- NA_real_
  if (last_as_never) {
    latest <- latest_g <- max(d$F_g_XX)
    if (args$control_group == "never" && !isTRUE(args$in_bootstrap)) {
      warning("No never-treated group is available. The last treated cohort is ",
              "being coerced as 'never-treated' units, and data from periods ",
              "after that is being filtered out (no available comparison groups).",
              call. = FALSE)
    }
    d <- d[T_XX < latest - ant]
    if (nrow(d) == 0L) stop("No periods before the last treated cohort's treatment date (net of anticipation) remain. Check that 'gname' is measured on the same scale as 'tname'.", call. = FALSE)
    d[F_g_XX == latest, F_g_XX := Inf]
  }
  T_min <- min(d$T_XX)
  # Units already treated in the first period have no pre-period: did
  # drops them from the data entirely, so they are neither cohorts nor
  # controls, and do not count in n.
  first_treated <- unique(d$G_XX[is.finite(d$F_g_XX) & d$F_g_XX <= T_min + ant])
  if (length(first_treated)) {
    if (isTRUE(verbose)) {
      message(sprintf("[didgpu] Dropped %d units that were already treated in the first period.",
                      length(first_treated)))
    }
    d <- d[!G_XX %in% first_treated]
  }
  tlist <- sort(unique(d$T_XX))
  nT <- length(tlist)
  T_min <- tlist[1L]; T_max <- tlist[nT]
  # Balanced? Every unit observed in every period.
  per_unit <- d[, list(n = .N), by = G_XX]
  balanced <- all(per_unit$n == nT)
  allow_unb <- isTRUE(args$allow_unbalanced_panel)
  rc_mode <- !balanced && allow_unb
  if (rc_mode && is.null(ft_col)) {
    # A unit whose adoption period is unobserved gets a later inferred
    # cohort than its true one. Detect exactly that case.
    # Ambiguous exactly when the period just before the first observed
    # treated period is itself unobserved for that unit.
    late <- d[is.finite(F_g_XX), list(miss = {
                 k <- match(F_g_XX[1L], tlist)
                 !is.na(k) && k > 1L && !(tlist[k - 1L] %in% T_XX) }),
              by = G_XX]
    if (any(late$miss, na.rm = TRUE)) {
      warning("allow_unbalanced_panel = TRUE with cohorts inferred from `treatment`: ",
              sum(late$miss, na.rm = TRUE), " treated units have a gap right before ",
              "their first observed treated period, so their true cohort may be earlier. ",
              "did reads the cohort from its gname column; pass first_treat = <that column> ",
              "to match it.", call. = FALSE)
    }
  }
  if (!balanced && !allow_unb) {
    # did's default: convert to a balanced panel by dropping every unit
    # not observed in all periods (BMisc::makeBalancedPanel). didgpu used
    # to keep, cell by cell, whatever units happened to be observed in
    # both periods -- which matched neither of did's modes.
    keep_u <- per_unit$G_XX[per_unit$n == nT]
    n_drop <- nrow(per_unit) - length(keep_u)
    if (isTRUE(verbose)) {
      message(sprintf("[didgpu] Dropped %d units while converting to a balanced panel ", n_drop),
              "(as did::att_gt does by default); pass allow_unbalanced_panel = TRUE ",
              "for did's repeated-cross-section estimators instead.")
    }
    coh_before <- sort(unique(d$F_g_XX[is.finite(d$F_g_XX) & d$F_g_XX > T_min + ant]))
    d <- d[G_XX %in% keep_u]
    if (nrow(d) == 0L) stop("All units dropped converting to a balanced panel.")
    # did >= 2.5.1.906: a cohort that loses all its units is dropped with a
    # warning (did 2.5.1 stopped with an internal error).
    gone <- setdiff(coh_before, d$F_g_XX)
    if (length(gone) && !isTRUE(args$in_bootstrap)) {
      warning("Dropped cohort(s) ", paste(gone, collapse = ", "),
              " while converting to balanced panel; set allow_unbalanced_panel",
              " = TRUE to keep them.", call. = FALSE)
    }
    # did >= 2.5.1.906 checks again for a never-treated group after
    # balancing: if balancing dropped them all (or the last cohort that
    # stood in for them), the last remaining cohort becomes the comparison
    # group and the periods from its treatment on are dropped.
    if (all(is.finite(d$F_g_XX))) {
      latest <- latest_g <- max(d$F_g_XX)
      if (!isTRUE(args$in_bootstrap)) {
        warning("No never-treated group is available after converting to balanced ",
                "panel (set allow_unbalanced_panel = TRUE to keep the never-treated ",
                "units). ", if (args$control_group == "never")
                  "The last treated cohort is being coerced as 'never-treated' units"
                else "The last treated cohort is used only as a comparison group",
                ", and data from periods after that is being filtered out (no ",
                "available comparison groups).", call. = FALSE)
      }
      d <- d[T_XX < latest - ant]
      if (nrow(d) == 0L) stop("No periods before the last treated cohort's treatment date (net of anticipation) remain. Check that 'gname' is measured on the same scale as 'tname'.", call. = FALSE)
      d[F_g_XX == latest, F_g_XX := Inf]
      tlist <- sort(unique(d$T_XX))
      nT <- length(tlist)
      T_min <- tlist[1L]; T_max <- tlist[nT]
    }
  }

  units <- sort(unique(d$G_XX))
  n_units <- length(units)
  F_g_per_unit <- d[!duplicated(G_XX), F_g_XX]
  names(F_g_per_unit) <- as.character(d[!duplicated(G_XX), G_XX])
  F_g_per_unit <- F_g_per_unit[as.character(units)]

  cohorts <- sort(unique(d$F_g_XX[is.finite(d$F_g_XX) & d$F_g_XX > T_min + ant]))
  if (length(cohorts) == 0L) {
    if (!is.na(latest_g)) {
      stop("No valid groups: with no never-treated group, the last treated cohort ",
           "(first treated at ", latest_g, ") is used only as a comparison group ",
           "and no other treated cohort remains.", call. = FALSE)
    }
    stop("No valid groups. The variable in 'gname' should be expressed as the ",
         "time a unit is first treated (0 if never-treated).", call. = FALSE)
  }
  if (args$control_group == "never") {
    if (!any(!is.finite(F_g_per_unit))) {
      stop("control_group = 'never' requires at least one never-treated unit.")
    }
  }
  # did's size rule: warn about groups with fewer than 5 units plus one per
  # covariate, and stop if the never-treated are the comparison and one of them.
  # Groups are listed in the order they first appear in the data, as did does.
  if (!isTRUE(args$in_bootstrap)) {
    need  <- length(cov_cols) + 5L
    # As did counts them: rows per period, so a unit with gaps counts as less.
    lab <- if (args$control_group == "never")
      ifelse(is.finite(d$F_g_XX), d$F_g_XX, 0) else d$Glab_XX
    lab <- lab[order(d$ord_XX)]
    sizes <- table(factor(lab, levels = unique(lab))) / nT
    small <- names(sizes)[sizes < need]
    if (length(small)) {
      if ("0" %in% small && args$control_group == "never") {
        stop("The never-treated group is too small to serve as a reliable ",
             "control. Try setting `control_group = 'notyet'` to include ",
             "not-yet-treated units as controls.", call. = FALSE)
      }
      warning("Some groups in your dataset have very few observations, which ",
              "may cause estimation problems.\n  Check groups: ",
              paste(small, collapse = ","), ".", call. = FALSE)
    }
  }
  # Cohort sizes in UNITS: did weights every ATT(g,t) by its cohort's
  # share of units (pg in compute.aggte), not by the cell's row count.
  cohort_size <- table(F_g_per_unit[is.finite(F_g_per_unit)])
  # Each unit's weight in the aggregation, as did's compute.aggte takes it:
  # its first-period row on a panel, the mean of its rows otherwise; and the
  # cohorts' weighted sizes (did's pg = mean(w * 1{G = g})).
  if (!rc_mode) {
    r1 <- d$T_XX == tlist[1L]
    w_unit <- d$W_XX[r1][match(units, d$G_XX[r1])]
  } else w_unit <- rep(NA_real_, length(units))
  if (anyNA(w_unit)) {
    wm <- tapply(d$W_XX, d$G_XX, mean)
    w_unit[is.na(w_unit)] <- as.numeric(wm[as.character(units[is.na(w_unit)])])
  }
  fin <- is.finite(F_g_per_unit)
  cohort_w <- tapply(w_unit[fin], F_g_per_unit[fin], sum)
  # A 2x2 cell's weights are those of the earlier of its two periods (did's
  # default for weights that change over time).
  W_by_t <- lapply(split(d[, c("G_XX", "W_XX"), with = FALSE], d$T_XX),
                   function(x) stats::setNames(x$W_XX, as.character(x$G_XX)))

  # Factor and text covariates: did builds its covariates with
  # model.matrix(xformla) on the sample it keeps, after dropping factor
  # levels absent from it (pre_process_did2.R, get_did_tensors), so a factor
  # becomes dummies for all its levels but the first (polynomial contrasts
  # for an ordered factor) and text is read as a factor. didgpu passed the
  # columns on as they were and failed inside the estimator.
  if (has_cov && !all(vapply(cov_cols, function(v)
        is.numeric(d[[v]]) || is.logical(d[[v]]), logical(1)))) {
    mf <- as.data.frame(d[, cov_cols, with = FALSE])
    for (v in cov_cols) if (is.factor(mf[[v]])) mf[[v]] <- droplevels(mf[[v]])
    mm <- stats::model.matrix(
      stats::reformulate(paste0("`", cov_cols, "`")),
      data = stats::model.frame(stats::reformulate(paste0("`", cov_cols, "`")),
                                data = mf, na.action = stats::na.pass))
    mm <- mm[, colnames(mm) != "(Intercept)", drop = FALSE]
    new_cols <- paste0("cov", seq_len(ncol(mm)), "_XX")
    d[, (cov_cols) := NULL]
    d[, (new_cols) := as.data.frame(unname(mm))]
    cov_cols <- new_cols
  }
  if (has_cov) {
    # The covariates of a panel cell are those of the EARLIER of the two
    # periods it compares (did's compute.att_gt: period_mm[[min(t + tfac,
    # pret)]]): the base period, except for an early pre-treatment cell
    # under a universal base. didgpu used each unit's first period, which is
    # the same only when the covariates do not change over time.
    X_by_t <- lapply(split(d[, c("G_XX", cov_cols), with = FALSE], d$T_XX),
                     function(x) {
                       m <- as.matrix(x[, cov_cols, with = FALSE])
                       rownames(m) <- as.character(x$G_XX)
                       m
                     })
  }

  # ------------------------------------------------------------------
  # Pass 1: enumerate the cells exactly as did::att_gt does
  # (compute.att_gt), for both base periods:
  #   varying   (did's default): a pre-treatment cell compares period t
  #             with the period before it; cells run over every period
  #             but the first.
  #   universal: every cell compares with the last period before g, and
  #             the cell AT that period is reported as exactly 0.
  # Post-treatment cells use the last period before g either way. For the
  # not-yet-treated control group the threshold is the LATER of the two
  # periods compared -- under a universal base that is the base period
  # for an early pre-treatment cell, which didgpu previously got wrong.
  # ------------------------------------------------------------------
  bp <- args$base_period %||% "varying"
  tfac <- if (identical(bp, "universal")) 0L else 1L
  cell_meta <- list()
  cell_data <- list()
  for (g in cohorts) {
    pre_g <- utils::tail(which(tlist + ant < g), 1L)
    if (!length(pre_g)) next
    treated_units <- units[is.finite(F_g_per_unit) & F_g_per_unit == g]
    for (ti in seq_len(nT - tfac)) {
      cur <- tlist[ti + tfac]
      pret <- if (tfac == 0L) pre_g else ti
      if (g - ant <= cur) pret <- pre_g
      base <- tlist[pret]
      if (tfac == 0L && base == cur) {
        cell_meta[[length(cell_meta) + 1L]] <- list(
          g = g, t = cur, n_total = length(treated_units),
          n_treated = length(treated_units), n_control = NA_integer_,
          n_cohort = as.integer(cohort_size[as.character(g)]),
          w_cohort = as.numeric(cohort_w[as.character(g)]),
          units = treated_units, zero = TRUE)
        cell_data[[length(cell_data) + 1L]] <- list(zero = TRUE,
          units = treated_units)
        next
      }
      thr <- tlist[max(ti, pret) + tfac] + ant
      control_units <- if (args$control_group == "never") {
        units[!is.finite(F_g_per_unit)]
      } else {
        units[!is.finite(F_g_per_unit) |
              (F_g_per_unit > thr & F_g_per_unit != g)]
      }
      if (!rc_mode) {
        Y_base <- d[T_XX == base, list(G_XX, Y_pre = Y_XX)]
        Y_t    <- d[T_XX == cur,  list(G_XX, Y_t = Y_XX)]
        merged <- merge(Y_base, Y_t, by = "G_XX")
        merged[, delta_XX := Y_t - Y_pre]
        merged <- merged[!is.na(delta_XX)]
        merged <- merged[G_XX %in% c(treated_units, control_units)]
        if (nrow(merged) == 0L) next
        D_mask <- merged$G_XX %in% treated_units
        Xm <- if (has_cov)
          X_by_t[[as.character(min(base, cur))]][as.character(merged$G_XX), , drop = FALSE]
          else NULL
        cell_meta[[length(cell_meta) + 1L]] <- list(
          g = g, t = cur, n_total = nrow(merged),
          n_treated = sum(D_mask), n_control = sum(!D_mask),
          n_cohort = as.integer(cohort_size[as.character(g)]),
          w_cohort = as.numeric(cohort_w[as.character(g)]),
          units = merged$G_XX)
        cell_data[[length(cell_data) + 1L]] <- list(
          delta = merged$delta_XX, D_mask = D_mask, X = Xm,
          w = as.numeric(W_by_t[[as.character(min(base, cur))]][as.character(merged$G_XX)]),
          n_total = nrow(merged), units = merged$G_XX)
      } else {
        rows <- d[T_XX %in% c(base, cur) &
                    G_XX %in% c(treated_units, control_units)]
        if (nrow(rows) == 0L) next
        Dr <- as.numeric(rows$G_XX %in% treated_units)
        Xr <- if (has_cov) as.matrix(rows[, cov_cols, with = FALSE]) else NULL
        cell_meta[[length(cell_meta) + 1L]] <- list(
          g = g, t = cur, n_total = nrow(rows),
          n_treated = sum(Dr), n_control = sum(1 - Dr),
          n_cohort = as.integer(cohort_size[as.character(g)]),
          w_cohort = as.numeric(cohort_w[as.character(g)]),
          units = unique(rows$G_XX))
        cell_data[[length(cell_data) + 1L]] <- list(
          rc = TRUE, y = rows$Y_XX, post = as.numeric(rows$T_XX == cur),
          D = Dr, C = 1 - Dr, X = Xr, w = rows$W_XX, row_unit = rows$G_XX)
      }
    }
  }
  n_cells <- length(cell_meta)
  if (n_cells == 0L) {
    out <- data.frame(g = integer(), t = integer(), event_time = integer(),
                       att = numeric(), se = numeric(),
                       n_treated = integer(), n_control = integer())
    attr(out, "IF_per_cell") <- list()
    attr(out, "F_g_per_unit") <- F_g_per_unit
    attr(out, "last_as_never") <- last_as_never
    attr(out, "units")        <- units
    attr(out, "periods")      <- tlist
    return(out)
  }

  # ------------------------------------------------------------------
  # Pass 2: solve.
  # ------------------------------------------------------------------
  cuda_result <- NULL
  special <- any(vapply(cell_data, function(z) isTRUE(z$rc) || isTRUE(z$zero),
                        logical(1)))
  if (!special && identical(args$backend, "cuda") &&
      isTRUE(getOption("didgpu.cs_cuda_inner", FALSE))) {
    # OFF BY DEFAULT, deliberately. The batched CUDA inner kernel still
    # computes the OLD influence functions: treated-arm only, no
    # nuisance-estimation terms, wrong normalisers. Its ATT agrees with
    # the CPU path to ~4e-16, but its influence functions do not -- and
    # they now feed BOTH the multiplier bootstrap and the aggregation
    # SEs. Measured against did::att_gt() after the CPU rewrite, per-cell
    # max |dSE|:
    #     backend "r"    1.11e-16
    #     backend "cpu"  1.11e-16
    #     backend "cuda" 1.96e-01   <- the stale kernel
    # (23 Dec 2026, 1,500-4,000 units: SEs off by up to 1.6, and with a
    # covariate the IPW and DR ATTs themselves by up to 3.2.)
    #
    # Until src/ implements the DRDID influence functions on device (a
    # per-cell propensity Hessian inverse plus the OLS estimation-effect
    # term), CS routes through the validated CPU path so that every
    # backend returns identical numbers. Correctness before speed --
    # and the GPU is not winning for CS at realistic panel sizes anyway.
    # Re-enable for kernel development with
    # options(didgpu.cs_cuda_inner = TRUE).
    cuda_result <- .cs_inner_batched_cuda(
      cells     = cell_data,
      method    = args$est_method,
      all_units = units)
  }

  solver_atts <- numeric(n_cells)
  IF_list <- vector("list", n_cells)
  if (!is.null(cuda_result)) {
    # CUDA succeeded. Pull per-cell ATT from the returned vector and
    # per-cell influence vectors from the n_units x n_cells matrix.
    # Each cell only uses a subset of units; we project the column of
    # the IF matrix back onto each cell's unit list.
    unit_to_row <- stats::setNames(seq_along(units), as.character(units))
    for (c_idx in seq_len(n_cells)) {
      solver_atts[c_idx] <- cuda_result$att[c_idx]
      cell_units <- cell_meta[[c_idx]]$units
      if (!is.null(cuda_result$influence)) {
        rows <- unit_to_row[as.character(cell_units)]
        IF_list[[c_idx]] <- list(
          g = cell_meta[[c_idx]]$g, t = cell_meta[[c_idx]]$t,
          units = cell_units,
          IF    = as.numeric(cuda_result$influence[rows, c_idx]))
      } else {
        IF_list[[c_idx]] <- list(
          g = cell_meta[[c_idx]]$g, t = cell_meta[[c_idx]]$t,
          units = cell_units, IF = rep(NA_real_, length(cell_units)))
      }
    }
  } else {
    # R fallback: per-cell solve.
    guard <- list()
    for (c_idx in seq_len(n_cells)) {
      ce <- cell_data[[c_idx]]
      if (isTRUE(ce$zero)) {
        # The universal base period's own cell: 0 by construction, with a
        # zero influence function (did reports it the same way).
        solver_atts[c_idx] <- 0
        IF_list[[c_idx]] <- list(
          g = cell_meta[[c_idx]]$g, t = cell_meta[[c_idx]]$t,
          units = ce$units, IF = rep(0, length(ce$units)))
        next
      }
      # Cells did refuses to estimate. Neighbouring cells usually share their
      # units, so the last answer is reused when the inputs are the same.
      D_c <- if (isTRUE(ce$rc)) ce$D else as.numeric(ce$D_mask)
      P_c <- if (isTRUE(ce$rc)) ce$post else NULL
      W_c <- if (is.null(args$weight)) NULL else ce$w
      if (!identical(guard$D, D_c) || !identical(guard$X, ce$X) ||
          !identical(guard$W, W_c) || !identical(guard$P, P_c)) {
        guard <- list(D = D_c, X = ce$X, W = W_c, P = P_c,
                      why = .cs_cell_problem(args$est_method, ce$X, D_c,
                                             quiet = isTRUE(args$in_bootstrap),
                                             w = W_c, post = P_c))
      }
      if (!is.null(guard$why)) {
        solver_atts[c_idx] <- NA_real_
        IF_list[[c_idx]] <- list(
          g = cell_meta[[c_idx]]$g, t = cell_meta[[c_idx]]$t,
          units = cell_meta[[c_idx]]$units,
          IF = rep(NA_real_, length(cell_meta[[c_idx]]$units)))
        if (!isTRUE(args$in_bootstrap)) {
          warning(sprintf(guard$why, format(cell_meta[[c_idx]]$g),
                          format(cell_meta[[c_idx]]$t)), call. = FALSE)
        }
        next
      }
      if (isTRUE(ce$rc)) {
        rc <- .cs_rc_cell(args$est_method, ce$y, ce$post, ce$D, ce$C,
                          ce$X, ce$row_unit, n_units, w = ce$w)
        solver_atts[c_idx] <- as.numeric(rc$att)
        IF_list[[c_idx]] <- list(
          g = cell_meta[[c_idx]]$g, t = cell_meta[[c_idx]]$t,
          units = rc$units, IF = rc$IF)
        next
      }
      inner <- .cs_inner_dispatch(args$est_method, ce$delta, ce$D_mask,
                                    ce$X, ce$n_total, w = ce$w)
      solver_atts[c_idx] <- as.numeric(inner$att)
      IF_list[[c_idx]] <- list(
        g = cell_meta[[c_idx]]$g, t = cell_meta[[c_idx]]$t,
        units = cell_meta[[c_idx]]$units, IF = inner$IF)
    }
  }

  # ------------------------------------------------------------------
  # Assemble long-form result.
  # ------------------------------------------------------------------
  results <- lapply(seq_len(n_cells), function(c_idx) {
    m <- cell_meta[[c_idx]]
    data.frame(
      g = as.integer(m$g), t = as.integer(m$t),
      event_time = as.integer(m$t - m$g),
      att = solver_atts[c_idx], se = NA_real_,
      n_treated = as.integer(m$n_treated),
      n_control = as.integer(m$n_control),
      n_cohort  = as.integer(m$n_cohort %||% m$n_treated),
      w_cohort  = as.numeric(m$w_cohort %||% m$n_cohort %||% m$n_treated),
      stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, results)
  rownames(out) <- NULL
  attr(out, "IF_per_cell") <- IF_list
  attr(out, "F_g_per_unit") <- F_g_per_unit
  attr(out, "last_as_never") <- last_as_never
  attr(out, "units")        <- units
  attr(out, "periods")      <- tlist
  attr(out, "panel_mode")   <- if (rc_mode) "repeated_cross_section" else "panel"
  attr(out, "w_unit")       <- w_unit
  out
}


# Cluster bootstrap SE: resample units with replacement, recompute the
# long-form ATT(g, t) table on each rep, take SD across reps per cell.
#' @keywords internal
#' @noRd
.cs_bootstrap_se <- function(df, args, att_gt, verbose = TRUE) {
  B <- args$bootstrap_reps
  if (B <= 0L) return(att_gt)
  # Keep the panel a plain data.frame and resolve every column lookup
  # BEFORE indexing into it. `[.data.table` evaluates its `i` expression
  # with the table's COLUMNS in scope, so on a panel carrying a column
  # literally named `d` the local `d` was shadowed by the treatment
  # vector and `d[[args$group]]` became treatment[["g"]], failing with
  # "subscript out of bounds". Every panel whose treatment column is
  # named `d` crashed here -- and only here, since bootstrap_reps = 0
  # skips this function, which is why point estimates were unaffected.
  panel   <- as.data.frame(df, stringsAsFactors = FALSE)
  # Ids that are not numbers are coded first: a repeated draw is relabelled
  # by shifting its id, and shifting text gave NA, merging every repeated
  # draw into one unit.
  if (!is.numeric(panel[[args$group]]))
    panel[[args$group]] <- .id_code(panel[[args$group]])
  # Ranked (.exact_id), so the shift of repeated draws by max + 1 cannot land
  # on another unit when ids are zero or negative ("-3" + 21 = "18").
  panel[[args$group]] <- .exact_id(panel[[args$group]])
  grp_vec <- panel[[args$group]]
  # Units are drawn in sorted order, so the SEs do not depend on the order
  # of the rows (they did: unique() kept the order the units first appear in).
  units   <- sort(unique(grp_vec))
  # Row positions per unit, computed once. This also removes a full-panel
  # scan per (replicate x pick), which was O(B * n_units * nrow).
  rows_by_unit <- split(seq_len(nrow(panel)),
                        factor(grp_vec, levels = units))

  boot_mat <- matrix(NA_real_, nrow = B, ncol = nrow(att_gt))
  for (b in seq_len(B)) {
    set.seed(args$seed + b, kind = "Mersenne-Twister")
    picks <- sample(units, length(units), replace = TRUE)
    OFFSET <- max(as.numeric(units), na.rm = TRUE) + 1L
    # The drawn units' rows, in the order drawn; the k-th draw of a unit gets
    # its id shifted by (k - 1) * OFFSET. Built in one gather: one subset per
    # drawn unit took 2 minutes a replicate on 64,000 units.
    idx <- rows_by_unit[match(picks, units)]
    occ <- stats::ave(seq_along(picks), match(picks, units), FUN = seq_along)
    df_b <- panel[unlist(idx, use.names = FALSE), , drop = FALSE]
    shift <- rep((occ - 1L) * OFFSET, lengths(idx))
    if (any(shift > 0)) df_b[[args$group]] <- as.numeric(df_b[[args$group]]) + shift
    rownames(df_b) <- NULL
    att_b <- tryCatch(
      .cs_compute_att_gt(as.data.frame(df_b), c(args, in_bootstrap = TRUE),
                         verbose = FALSE),
      error = function(e) NULL)
    if (is.null(att_b)) next
    key_b <- paste(att_b$g, att_b$t, sep = "_")
    key_p <- paste(att_gt$g, att_gt$t, sep = "_")
    boot_mat[b, ] <- att_b$att[match(key_p, key_b)]
  }
  ses <- apply(boot_mat, 2L, function(col) {
    ok <- !is.na(col)
    if (sum(ok) >= 2L) stats::sd(col[ok]) else NA_real_
  })
  att_gt$se <- as.numeric(ses)
  z <- stats::qnorm(0.5 + (args$ci_level %||% 95) / 200)
  att_gt$ci_low  <- att_gt$att - z * att_gt$se
  att_gt$ci_high <- att_gt$att + z * att_gt$se
  att_gt
}


# Multiplier bootstrap SE (Mammen wild bootstrap on influence functions).
# Much faster than the cluster bootstrap because we only need the IF
# once; each replicate is a single re-weighted sum.
#' @keywords internal
#' @noRd
# GPU cluster-bootstrap fast path for the CS estimator. Returns
# `att_gt` with `se` / `ci_low` / `ci_high` populated, OR NULL on any
# failure (caller falls back to .cs_bootstrap_se).
#
# Uses the IF-shortcut: builds an (n_units, n_cells) influence matrix
# from attr(att_gt, "IF_per_cell"), then calls the CUDA kernel to
# compute B replicates of weight @ IF where weight[b, u] is the count
# of times unit u was picked in replicate b's cluster draw.
#
# This is asymptotically equivalent to the per-rep refit cluster
# bootstrap (.cs_bootstrap_se) by the standard delta-method argument
# (Hansen 2022, Ch.10). Finite-sample SEs differ by O(1/sqrt(B)).
#' @keywords internal
#' @noRd
.cs_cluster_bootstrap_cuda <- function(att_gt, args) {
  B <- args$bootstrap_reps
  if (B <= 0L) return(att_gt)
  if (!isTRUE(tryCatch(didgpu_has_cuda_support(),
                       error = function(e) FALSE))) return(NULL)
  IF_list <- attr(att_gt, "IF_per_cell")
  units   <- attr(att_gt, "units")
  if (is.null(IF_list) || is.null(units)) return(NULL)
  n_unit  <- length(units)
  n_cells <- nrow(att_gt)
  if (length(IF_list) != n_cells) return(NULL)

  # Build (n_units, n_cells) IF matrix: row u is "unit u's per-cell
  # influence", with 0 for cells where unit u doesn't appear.
  IF_mat <- matrix(0.0, nrow = n_unit, ncol = n_cells)
  unit_to_row <- stats::setNames(seq_along(units), as.character(units))
  for (c_idx in seq_along(IF_list)) {
    cell <- IF_list[[c_idx]]
    if (is.null(cell$IF) || length(cell$IF) == 0L) next
    rows <- unit_to_row[as.character(cell$units)]
    # The per-cell IF stored by .cs_inner_dispatch is divided by cell
    # size for the multiplier bootstrap form; cluster bootstrap also
    # needs that same scaling so the unit-weighted sum equals the cell
    # ATT contribution.
    IF_mat[rows, c_idx] <- cell$IF / length(cell$IF)
  }

  # For CS the "cluster" is the unit itself.
  cluster_id <- as.integer(seq_along(units) - 1L)
  result <- tryCatch(
    didgpu_cuda_cluster_bootstrap_r(
      IF         = IF_mat,
      cluster_id = cluster_id,
      n_clusters = n_unit,
      B          = as.integer(B),
      seed       = as.integer(args$seed %||% 1L)),
    error = function(e) NULL)
  if (is.null(result)) return(NULL)

  # boot_mat[b, c] is the b-th replicate's bootstrap deviation for
  # cell c (the IF-weighted sum, centered around the original att). SE
  # is the cross-replicate SD per column.
  ses <- apply(result, 2L, function(col) stats::sd(col, na.rm = TRUE))
  att_gt$se <- as.numeric(ses)
  z <- stats::qnorm(0.5 + (args$ci_level %||% 95) / 200)
  att_gt$ci_low  <- att_gt$att - z * att_gt$se
  att_gt$ci_high <- att_gt$att + z * att_gt$se
  att_gt
}


.cs_multiplier_bootstrap_se <- function(att_gt, args, verbose = TRUE) {
  B <- args$bootstrap_reps
  if (B <= 0L) return(att_gt)
  IF_list <- attr(att_gt, "IF_per_cell")
  units   <- attr(att_gt, "units")
  if (is.null(IF_list) || is.null(units)) {
    warning("Multiplier bootstrap requires IF attributes; ",
            "falling back to cluster bootstrap.")
    return(att_gt)
  }
  n_unit <- length(units)

  # GPU fast path: when backend == "cuda", try the multiplier-bootstrap
  # kernel. It computes the (B, n_cells) bootstrap-deviation matrix in
  # one launch (a (B x n_units) @ (n_units x n_cells) Rademacher-weighted
  # product). Falls back to the R loop on any failure.
  if (identical(args$backend, "cuda")) {
    cuda_se <- .cs_multiplier_bootstrap_cuda(att_gt, args)
    if (!is.null(cuda_se)) return(cuda_se)
  }

  # Rademacher weights: +1 / -1 with equal probability. Mammen weights
  # (golden-ratio-based) are an alternative; both are second-order accurate.
  boot_mat <- matrix(NA_real_, nrow = B, ncol = nrow(att_gt))
  set.seed(args$seed, kind = "Mersenne-Twister")
  for (b in seq_len(B)) {
    xi <- sample(c(-1, 1), n_unit, replace = TRUE)
    names(xi) <- as.character(units)
    for (cell_i in seq_along(IF_list)) {
      cell <- IF_list[[cell_i]]
      w <- xi[as.character(cell$units)]
      # Bootstrap stat = att + mean(xi_i * IF_i)
      boot_mat[b, cell_i] <- att_gt$att[cell_i] +
                              sum(w * cell$IF) / length(cell$IF)
    }
  }
  ses <- apply(boot_mat, 2L, function(col) stats::sd(col, na.rm = TRUE))
  att_gt$se <- as.numeric(ses)
  z <- stats::qnorm(0.5 + (args$ci_level %||% 95) / 200)
  att_gt$ci_low  <- att_gt$att - z * att_gt$se
  att_gt$ci_high <- att_gt$att + z * att_gt$se
  att_gt
}


# GPU multiplier (wild) bootstrap. Builds the (n_units, n_cells) IF
# matrix from attr(att_gt, "IF_per_cell"), calls the CUDA kernel with
# Rademacher weights, and reads back columnwise SDs.
#
# Mathematically identical to .cs_multiplier_bootstrap_se's R loop
# (modulo RNG differences) when the per-cell IF stored by
# .cs_inner_dispatch is already divided by the per-cell sample size
# (.cs_inner_or et al. do this divide before storing). Per-replicate
# deviations differ because cuRAND != MT19937; population SDs match
# to within Monte-Carlo error.
#
# Returns NULL on any failure for caller fallback.
#' @keywords internal
#' @noRd
.cs_multiplier_bootstrap_cuda <- function(att_gt, args) {
  B <- args$bootstrap_reps
  if (B <= 0L) return(NULL)
  if (!isTRUE(tryCatch(didgpu_has_cuda_support(),
                       error = function(e) FALSE))) return(NULL)
  IF_list <- attr(att_gt, "IF_per_cell")
  units   <- attr(att_gt, "units")
  if (is.null(IF_list) || is.null(units)) return(NULL)
  n_unit  <- length(units)
  n_cells <- nrow(att_gt)
  if (length(IF_list) != n_cells) return(NULL)

  IF_mat <- matrix(0.0, nrow = n_unit, ncol = n_cells)
  unit_to_row <- stats::setNames(seq_along(units), as.character(units))
  for (c_idx in seq_along(IF_list)) {
    cell <- IF_list[[c_idx]]
    if (is.null(cell$IF) || length(cell$IF) == 0L) next
    rows <- unit_to_row[as.character(cell$units)]
    IF_mat[rows, c_idx] <- cell$IF / length(cell$IF)
  }

  result <- tryCatch(
    didgpu_cuda_multiplier_bootstrap_r(
      IF        = IF_mat,
      B         = as.integer(B),
      mult_kind = 0L,            # Rademacher
      seed      = as.integer(args$seed %||% 1L)),
    error = function(e) NULL)
  if (is.null(result)) return(NULL)

  ses <- apply(result, 2L, function(col) stats::sd(col, na.rm = TRUE))
  att_gt$se <- as.numeric(ses)
  z <- stats::qnorm(0.5 + (args$ci_level %||% 95) / 200)
  att_gt$ci_low  <- att_gt$att - z * att_gt$se
  att_gt$ci_high <- att_gt$att + z * att_gt$se
  att_gt
}
# ---------------------------------------------------------------------------
# Aggregation of ATT(g, t) into event-time / group / calendar / overall
# summaries, WITH standard errors derived from the influence functions.
#
# This mirrors did::aggte(). The aggregate's influence function is the same
# weighted combination of the cells' influence functions, PLUS a correction
# for the fact that the aggregation weights are themselves estimated
# (did:::wif). Omitting that correction understates the SE badly at long
# event times, where few cohorts contribute: measured against
# did::aggte(type = "dynamic"), fixed-weight SEs ran from 0.98x of the
# correct value at event 0 down to 0.33x at event 9.
#
# Scaling convention, taken from did:::compute.att_gt, which rescales each
# cell's influence onto the FULL sample before aggregating:
#     psi_full(i, c) = (n / n_c) * psi_c(i)   for i in cell c, else 0
# and did:::getSE, which reports se = sqrt(mean(psi^2) / n). For a single
# cell this collapses to sqrt(sum(psi_c^2)) / n_c, exactly the per-cell SE
# that DRDID reports -- so cell and aggregate SEs sit on one footing.
#' @keywords internal
#' @noRd
.cs_agg_se <- function(...) {
  psi <- .cs_agg_if(...)
  if (is.null(psi)) NA_real_ else sqrt(mean(psi^2) / length(psi))
}

# A standard error of zero, or one that is not finite, is reported as NA,
# as did's GitHub version (2.5.1.906) does for cells and aggregates alike;
# did 2.5.1 also blanked every SE below sqrt(eps) * 10.
#' @keywords internal
#' @noRd
.cs_se_or_na <- function(se) {
  se[!is.finite(se) | se <= 0] <- NA_real_
  se
}

# The aggregate's influence function, one value per unit; NULL if there is none.
#' @keywords internal
#' @noRd
.cs_agg_if <- function(cell_idx, att_cells, pg_cells, g_cells,
                       IF_list, units, F_g_per_unit, w_unit = NULL) {
  K <- length(cell_idx)
  if (K == 0L) return(NULL)
  if (is.null(IF_list) || is.null(units)) return(NULL)
  n <- length(units)
  if (n == 0L) return(NULL)
  key <- as.character(units)
  pos <- stats::setNames(seq_len(n), key)

  # Cell influence functions, rescaled onto the full sample.
  infl <- matrix(0, nrow = n, ncol = K)
  for (k in seq_len(K)) {
    cl <- IF_list[[cell_idx[k]]]
    if (is.null(cl) || is.null(cl$IF) || !length(cl$IF)) return(NULL)
    idx <- pos[as.character(cl$units)]
    if (anyNA(idx)) return(NULL)
    nc <- length(cl$IF)
    infl[idx, k] <- (n / nc) * cl$IF
  }

  pg <- as.numeric(pg_cells)
  spg <- sum(pg)
  if (!is.finite(spg) || spg <= 0) return(NULL)
  a <- pg / spg

  psi <- as.numeric(infl %*% a)

  # Weight-estimation correction (did:::wif). Vanishes when every cell in
  # the level shares one cohort (group aggregation), because then the
  # numerator and denominator effects cancel exactly.
  if (!is.null(F_g_per_unit) && !anyNA(g_cells)) {
    Gu <- F_g_per_unit[key]
    Gind <- matrix(0, nrow = n, ncol = K)
    for (k in seq_len(K)) {
      Gind[, k] <- as.numeric(!is.na(Gu) & Gu == g_cells[k])
    }
    # did's wif: weights.ind * 1{G = g} - pg.
    if (!is.null(w_unit) && length(w_unit) == n) Gind <- Gind * w_unit
    dev <- sweep(Gind, 2L, pg, "-")
    if1 <- dev / spg
    if2 <- rowSums(dev) %*% t(pg / (spg^2))
    wif <- if1 - if2
    psi <- psi + as.numeric(wif %*% as.matrix(att_cells))
  }

  psi
}


# SE for one aggregation level, given the cells it covers.
#' @keywords internal
#' @noRd
.cs_level_se <- function(cells, att_gt, IF_list, units, F_g_per_unit, n_units,
                         fun = .cs_agg_se) {
  idx <- which(cells)
  if (!length(idx)) return(NA_real_)
  fun(cell_idx = idx,
      att_cells = att_gt$att[idx],
      pg_cells  = .cs_cohort_w(att_gt)[idx] / n_units,
      g_cells   = att_gt$g[idx],
      IF_list   = IF_list, units = units,
      F_g_per_unit = F_g_per_unit, w_unit = attr(att_gt, "w_unit"))
}

# A cell's cohort weight in the aggregation: its weighted size (did's pg
# times n), its unit count without weights.
#' @keywords internal
#' @noRd
.cs_cohort_w <- function(att_gt) {
  if ("w_cohort" %in% names(att_gt)) att_gt$w_cohort
  else if ("n_cohort" %in% names(att_gt)) att_gt$n_cohort else att_gt$n_treated
}


.cs_aggregate <- function(att_gt, aggregation, args) {
  if (nrow(att_gt) == 0L) {
    return(data.frame(scheme = aggregation, level = character(0),
                      estimate = numeric(0), se = numeric(0),
                      n_cells = integer(0)))
  }
  # did weights each cell by its cohort's share of units (pg). On a
  # balanced panel that equals the cell's treated count; under the
  # repeated-cross-section path the cell count is in ROWS, so the cohort
  # size is used explicitly.
  w <- .cs_cohort_w(att_gt)
  # Cells that could not be estimated -- typically a cohort with no
  # treated unit left in period t on an unbalanced panel -- carry
  # att = NA with weight n_treated = 0. In R, NA * 0 is still NA, so a
  # single such cell turned every aggregate containing it into NA: on the
  # trade subsamples of a real application the overall ATT was NA on all
  # twelve. did::aggte either stops on NA cells or, with na.rm = TRUE,
  # removes them before weighting (compute.aggte, lines 52-76); this is
  # the latter. `ok` masks every aggregation below, event times and
  # calendar periods left with no cell are dropped, and a cohort with no
  # estimable post-treatment cell is dropped from the group aggregation,
  # all as did does.
  ok <- !is.na(att_gt$att)
  n_na <- sum(!ok)
  if (n_na > 0L && !isFALSE(args$verbose)) {
    message(sprintf("[didgpu] %d of %d ATT(g,t) cells could not be estimated ",
                    n_na, nrow(att_gt)),
            "(no treated or no control units observed); they are dropped ",
            "from the aggregation, as did::aggte(na.rm = TRUE) does.")
  }
  IF_list <- attr(att_gt, "IF_per_cell")
  units   <- attr(att_gt, "units")
  F_g_per_unit <- attr(att_gt, "F_g_per_unit")
  n_units <- if (is.null(units)) NA_integer_ else length(units)
  z <- stats::qnorm(0.5 + (args$ci_level %||% 95) / 200)
  se_of <- function(cells) {
    if (is.null(IF_list) || is.null(units)) return(NA_real_)
    .cs_level_se(cells, att_gt, IF_list, units, F_g_per_unit, n_units)
  }
  # did::aggte reports an aggregated SE of zero as NA -- e.g. the
  # universal base period's own event time, whose influence function is
  # identically 0. did 2.5.1 also blanked SEs below sqrt(eps) * 10, which
  # changed inference with the outcome's units; did's GitHub version
  # (2.5.1.906) keeps every positive finite SE, and so does didgpu.
  na_tiny <- function(se) .cs_se_or_na(se)
  finish <- function(out) {
    out$se <- na_tiny(out$se)
    out$ci_low  <- out$estimate - z * out$se
    out$ci_high <- out$estimate + z * out$se
    out
  }

  # The window options of did::aggte (compute.aggte), as did's GitHub
  # version (2.5.1.906) applies them: min_e and max_e bound the event
  # times e = t - g, in the panel's own time units, of every aggregation
  # but "calendar"; balance_e keeps, for "event", only the cohorts with an
  # estimate at every event time from 0 to balance_e. did ignores all
  # three, with a warning, for "calendar", and balance_e for "group" and
  # "overall". (did 2.5.1 ignored min_e for "group" and "overall" and
  # counted max_e there in periods rather than time units.)
  min_e <- args$min_e %||% -Inf
  max_e <- args$max_e %||% Inf
  balance_e <- args$balance_e
  windowed <- is.finite(max_e) || is.finite(min_e)
  if (aggregation == "calendar" && (windowed || !is.null(balance_e))) {
    warning("`min_e`, `max_e`, and `balance_e` are ignored for aggregation = ",
            "\"calendar\"; returning the unrestricted calendar-time effects.",
            call. = FALSE)
  }
  if (aggregation %in% c("group", "overall") && !is.null(balance_e)) {
    warning("`balance_e` is ignored for aggregation = \"", aggregation,
            "\"; it only applies to aggregation = \"event\".", call. = FALSE)
  }
  e_gt <- att_gt$t - att_gt$g
  in_window <- e_gt >= min_e & e_gt <= max_e

  # One row per level: its cells' weighted average, and the influence
  # function of that average (NULL when the cell IFs are not available).
  if_of <- function(cells) {
    if (is.null(IF_list) || is.null(units) || !any(cells)) return(NULL)
    .cs_level_se(cells, att_gt, IF_list, units, F_g_per_unit, n_units,
                 fun = .cs_agg_if)
  }
  se_from_if <- function(psi) {
    if (is.null(psi)) NA_real_ else sqrt(mean(psi^2) / length(psi))
  }
  levels_table <- function(keys, key_name, cells_of) {
    est <- vapply(keys, function(k) {
      cells <- cells_of(k)
      if (!any(cells)) return(NA_real_)
      sum(att_gt$att[cells] * w[cells]) / sum(w[cells])
    }, numeric(1))
    psi <- lapply(keys, function(k) if_of(cells_of(k)))
    out <- data.frame(key = keys, estimate = est,
                      se = vapply(psi, se_from_if, numeric(1)),
                      n_cells = vapply(keys, function(k) sum(cells_of(k)),
                                       integer(1)),
                      stringsAsFactors = FALSE)
    names(out)[1L] <- key_name
    out <- finish(out)
    keep <- if (nrow(out) > 1L) out$n_cells > 0L else rep(TRUE, nrow(out))
    list(table = out[keep, , drop = FALSE], psi = psi[keep])
  }
  # did's overall summary of a level table: the average of the levels with
  # weights `a` (summing to 1), its influence function the same average of
  # the levels' plus, for the group summary, the weight-estimation term.
  overall_of <- function(est, psi, a, wif = NULL) {
    if (!length(est)) {
      e <- NA_real_; se <- NA_real_
    } else {
      e <- sum(a * est)
      se <- if (any(vapply(psi, is.null, logical(1)))) NA_real_ else {
        p <- as.numeric(do.call(cbind, psi) %*% a)
        if (!is.null(wif)) p <- p + as.numeric(wif %*% est)
        na_tiny(se_from_if(p))
      }
    }
    data.frame(estimate = e, se = se, ci_low = e - z * se,
               ci_high = e + z * se)
  }
  # did's get_agg_inf_func() on an empty selection: no post-treatment cell to
  # average ("event", "overall").
  no_valid <- function() {
    stop("No valid att_gt() estimates found for this aggregation. ",
         "This may happen if all estimates for a particular group or time ",
         "period are NA.", call. = FALSE)
  }
  no_events <- function() {
    stop("No event times fall within the requested window. Adjust ",
         "'min_e'/'max_e' (and 'balance_e') so at least one event time is ",
         "included.", call. = FALSE)
  }

  if (aggregation == "event") {
    incl <- rep(TRUE, nrow(att_gt))
    events <- sort(unique(att_gt$event_time[ok]))
    if (!is.null(balance_e)) {
      # did 2.5.1.906: a cohort is kept only if it has an estimate at every
      # event time from 0 to balance_e that the eligible cohorts' cell grid
      # holds (irregular calendars leave holes; NA cells are missing), and
      # its reach is measured from the last period of the whole grid.
      t_max <- max(att_gt$t)
      t_first <- min(attr(att_gt, "periods") %||% (att_gt$t - 1L))
      eligible <- (t_max - att_gt$g) >= balance_e
      required <- unique(e_gt[eligible & e_gt >= 0 & e_gt <= balance_e])
      complete_g <- unique(att_gt$g[eligible])
      complete_g <- complete_g[vapply(complete_g, function(g)
        all(required %in% e_gt[ok & att_gt$g == g]), logical(1))]
      if (!length(required) || !length(complete_g)) {
        stop("No groups have non-missing ATT(g,t) estimates at every observed ",
             "post-treatment event time through 'balance_e'. Reduce 'balance_e' ",
             "or inspect the missing group-time estimates.", call. = FALSE)
      }
      incl <- att_gt$g %in% complete_g
      events <- sort(unique(att_gt$event_time[ok & incl]))
      events <- events[events <= balance_e &
                         events >= balance_e - t_max + t_first]
    }
    events <- events[events >= min_e & events <= max_e]
    if (!length(events)) no_events()
    if (!any(events >= 0)) no_valid()
    lt <- levels_table(events, "event_time",
                       function(e) att_gt$event_time == e & ok & incl)
    post <- lt$table$event_time >= 0
    out <- lt$table
    rownames(out) <- NULL
    attr(out, "overall") <- overall_of(lt$table$estimate[post], lt$psi[post],
                                       rep(1 / sum(post), sum(post)))
    return(out)
  }
  if (aggregation == "group") {
    if (!any(att_gt$t >= att_gt$g & in_window & ok)) {
      stop("No groups have non-missing post-treatment att_gt() estimates. ",
           "Cannot compute group aggregation. Check your att_gt() results.",
           if (windowed)
             " Note that the requested 'min_e'/'max_e' window may itself exclude every post-treatment cell."
           else "", call. = FALSE)
    }
    lt <- levels_table(sort(unique(att_gt$g)), "g", function(g)
      att_gt$g == g & att_gt$t >= g & in_window & ok)
    out <- lt$table
    rownames(out) <- NULL
    # Cohort shares, and did's wif() over the cohorts.
    pgg <- vapply(out$g, function(g) w[att_gt$g == g][1L], numeric(1)) /
      n_units
    wif <- NULL
    if (!is.null(F_g_per_unit) && !is.null(units) && length(pgg)) {
      Gu <- F_g_per_unit[as.character(units)]
      wu <- attr(att_gt, "w_unit"); if (is.null(wu) || length(wu) != length(units)) wu <- 1
      dev <- vapply(seq_along(out$g), function(k)
        wu * as.numeric(!is.na(Gu) & Gu == out$g[k]) - pgg[k],
        numeric(length(units)))
      dev <- matrix(dev, nrow = length(units))
      spg <- sum(pgg)
      wif <- dev / spg - rowSums(dev) %*% t(pgg / spg^2)
    }
    attr(out, "overall") <- overall_of(out$estimate, lt$psi, pgg / sum(pgg),
                                       wif)
    return(out)
  }
  if (aggregation == "calendar") {
    if (!any(att_gt$g <= att_gt$t & ok)) {
      stop("No calendar periods have non-missing post-treatment att_gt() ",
           "estimates. Cannot compute calendar aggregation. Check your ",
           "att_gt() results.", call. = FALSE)
    }
    lt <- levels_table(sort(unique(att_gt$t)), "t", function(t)
      att_gt$t == t & att_gt$g <= t & ok)
    out <- lt$table
    rownames(out) <- NULL
    k <- nrow(out)
    attr(out, "overall") <- overall_of(out$estimate, lt$psi, rep(1 / k, k))
    return(out)
  }
  # "overall": did's "simple" aggregation.
  post <- att_gt$t >= att_gt$g & in_window & ok
  if (!any(post) && windowed) {
    stop("No group-time average treatment effects fall within the requested window. ",
         "Adjust 'min_e'/'max_e' so at least one post-treatment cell is included.",
         call. = FALSE)
  }
  if (!any(post)) no_valid()
  est <- if (any(post)) sum(att_gt$att[post] * w[post]) / sum(w[post])
         else NA_real_
  se  <- na_tiny(se_of(post))
  data.frame(scheme = "overall", estimate = est, se = se,
             ci_low = est - z * se, ci_high = est + z * se,
             n_cells = sum(post), stringsAsFactors = FALSE)
}



# Pre-treatment test. `per_event`: the cells before treatment aggregated by
# event time as did::aggte(type = "dynamic") does, with their analytic SEs.
# `joint_pval`: did::att_gt's Wald pre-test (its W and Wpval), from the
# analytic covariance of the pre-treatment cells whose SE is not NA.
#' @keywords internal
#' @noRd
.cs_placebo_test <- function(att_gt, args) {
  # Anticipation periods are not pre-treatment (did: group - anticipation > t).
  ant <- args$anticipation %||% 0
  # did's pre-test counts the pre-treatment cells but the universal base
  # period's own cell (normalized to 0), to tell "none exist" from "all were
  # dropped" in its warning.
  per <- attr(att_gt, "periods")
  is_base <- if (identical(args$base_period, "universal") && length(per))
    att_gt$t == vapply(att_gt$g, function(g) max(c(-Inf, per[per + ant < g])), numeric(1))
    else rep(FALSE, nrow(att_gt))
  n_pre_cells <- sum(att_gt$event_time < -ant & !is_base)
  # Unestimable (NA) cells are excluded here too, as in .cs_aggregate.
  pre <- att_gt$event_time < -ant & !is.na(att_gt$att)
  if (!any(pre)) {
    .cs_wald_warn(if (n_pre_cells > 0) "dropped" else "none")
    return(list(per_event = data.frame(), joint_pval = NA_real_,
                 message = "no pre-treatment cells available"))
  }
  w <- .cs_cohort_w(att_gt)
  IF <- attr(att_gt, "IF_per_cell"); units <- attr(att_gt, "units")
  Fg <- attr(att_gt, "F_g_per_unit")
  events <- sort(unique(att_gt$event_time[pre]))
  per_event <- data.frame(
    event_time = events,
    estimate = vapply(events, function(e) {
      k <- pre & att_gt$event_time == e
      sum(att_gt$att[k] * w[k]) / sum(w[k])
    }, numeric(1)),
    n_cells = vapply(events, function(e) sum(pre & att_gt$event_time == e),
                     integer(1)),
    se = vapply(events, function(e) {
      if (is.null(units)) return(NA_real_)
      se <- .cs_level_se(pre & att_gt$event_time == e, att_gt, IF, units, Fg,
                         length(units))
      .cs_se_or_na(se)
    }, numeric(1)),
    stringsAsFactors = FALSE
  )
  per_event$pval <- 2 * stats::pnorm(-abs(per_event$estimate / per_event$se))
  idx <- which(pre & !is.na(att_gt$se))
  if (!length(idx)) .cs_wald_warn(if (n_pre_cells > 0) "dropped" else "none")
  W <- .cs_wald_pretest(att_gt, idx)
  list(per_event = per_event, joint_pval = W[["pval"]], wald_stat = W[["stat"]])
}

# did::att_gt's warnings when it cannot return the pre-test.
#' @keywords internal
#' @noRd
.cs_wald_warn <- function(why) {
  warning(switch(why,
    dropped = paste0(
      "No pre-treatment periods available for the Wald pre-test of parallel trends: ",
      "pre-treatment ATT(g,t) estimates exist, but all of them have missing or zero ",
      "variance (e.g., because the underlying 2x2 estimation failed for those cells), ",
      "so they were dropped from the pre-test."),
    none = paste0(
      "No pre-treatment periods available for the Wald pre-test of parallel trends. ",
      "This can happen when all groups are first treated early in the panel ",
      "(e.g., in the second time period) so that no pre-treatment ATT(g,t) estimates exist."),
    na = "Not returning pre-test Wald statistic due to NA pre-treatment values",
    singular = "Not returning pre-test Wald statistic due to singular covariance matrix"),
    call. = FALSE)
}

# did::att_gt's Wald pre-test on the cells `idx`: n * a' V^-1 a with V the
# covariance of the cells' influence functions on the units.
#' @keywords internal
#' @noRd
.cs_wald_pretest <- function(att_gt, idx) {
  none <- c(stat = NA_real_, pval = NA_real_)
  IF <- attr(att_gt, "IF_per_cell"); units <- attr(att_gt, "units")
  if (!length(idx) || is.null(IF) || is.null(units)) return(none)
  n <- length(units)
  pos <- stats::setNames(seq_len(n), as.character(units))
  infl <- matrix(0, nrow = n, ncol = length(idx))
  for (k in seq_along(idx)) {
    cl <- IF[[idx[k]]]
    if (is.null(cl) || !length(cl$IF)) return(none)
    u <- pos[as.character(cl$units)]
    if (anyNA(u)) return(none)
    infl[u, k] <- (n / length(cl$IF)) * cl$IF
  }
  V <- crossprod(infl) / n
  a <- att_gt$att[idx]
  # As did::att_gt: no statistic with NA values or a singular covariance
  # (rcond <= eps), and the p-value rounded to 5 decimals.
  if (anyNA(V) || anyNA(a)) { .cs_wald_warn("na"); return(none) }
  if (rcond(V) <= .Machine$double.eps) { .cs_wald_warn("singular"); return(none) }
  stat <- tryCatch(as.numeric(n * t(a) %*% solve(V) %*% a),
                   error = function(e) NA_real_)
  c(stat = stat,
    pval = if (is.finite(stat)) round(1 - stats::pchisq(stat, length(idx)), 5)
           else NA_real_)
}
