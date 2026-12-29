# ============================================================================
# Pure-R reimplementation of the binary non-absorbing core (Phase 1 / "r" backend).
#
# STATUS: partial. As of this commit:
#   [x] Panel preparation: balancing, F_g, S_g, L_g, never-switcher tagging
#   [x] Single-direction switchers ("in" only)
#   [x] effects = 1, placebo = 0, no controls
#   [-] effects > 1: stub (TODO)
#   [-] placebos: stub (TODO)
#   [-] switcher-out direction: stub (TODO)
#   [-] controls / continuous / normalized / trends_lin: NOT planned for "r" backend.
#       Use backend = "reference" if you need those.
#
# Algorithm reference: vignettes/reference_internals.md sections 2-3.
# The agent-derived spec there is the source of truth; this file is the
# implementation. Any divergence from the reference output for the
# supported subset is a bug in this file.
# ============================================================================


#' Prepare a raw panel for the core estimator
#'
#' Reproduces the binary, non-absorbing-relevant subset of the
#' preparation done by `did_multiplegt_main` (sections 2 of
#' reference_internals.md). Output columns mirror the reference's
#' `_XX` suffix convention so the algorithmic code below can be
#' compared to the reference line-by-line.
#'
#' @param df A panel data.frame.
#' @param outcome,group,time,treatment Column names.
#'
#' @return A data.table with the prep columns (`group_XX`, `time_XX`,
#'   `outcome_XX`, `treatment_XX`, `d_sq_XX`, `F_g_XX`, `S_g_XX`,
#'   `T_g_XX`, `L_g_XX`, `never_change_d_XX`, `N_gt_XX`, `diff_y_XX`).
#'   The panel is balanced (one row per (group, time) over the full
#'   time range); originally missing cells are present with NA
#'   `outcome_XX`/`treatment_XX` and `N_gt_XX = 0`.
#'
#' @keywords internal
#' @noRd
.prep_panel <- function(df, outcome, group, time, treatment,
                         controls = NULL, weight = NULL,
                         trends_nonparam = NULL,
                         dont_drop_larger_lower = FALSE,
                         continuous = NULL,
                         trends_lin = FALSE,
                         drop_if_d_miss_before_first_switch = FALSE) {
  d <- data.table::as.data.table(df)
  if (!is.null(controls)) {
    missing_ctrl <- setdiff(controls, names(d))
    if (length(missing_ctrl)) {
      stop("controls not found in df: ", paste(missing_ctrl, collapse = ", "))
    }
  }
  if (!is.null(weight) && !weight %in% names(d)) {
    stop("weight column not found in df: ", weight)
  }
  if (!is.null(trends_nonparam) && !trends_nonparam %in% names(d)) {
    stop("trends_nonparam column not found in df: ", trends_nonparam)
  }
  # The reference keeps only rows with a group, a time and every control
  # (did_multiplegt_main.R:90-95). A row missing a control is dropped
  # outright -- the balancing below brings it back as an empty cell --
  # rather than entering the estimate with its outcome but no control.
  keep <- !is.na(d[[group]]) & !is.na(d[[time]])
  for (cn in controls) keep <- keep & !is.na(d[[cn]])
  if (!all(keep)) d <- d[keep]
  # Stash the weight column under a stable name so the rest of prep can
  # find it after we rename outcome/group/time/treatment.
  if (!is.null(weight)) {
    # Same hazard in `j`: a column named `weight` would shadow the
    # argument naming the weight column. Resolve it outside.
    .didgpu_w <- as.numeric(d[[weight]])
    d[, "weight_XX_input" := .didgpu_w]
  } else {
    d[, "weight_XX_input" := 1.0]
  }
  # Stash trends_nonparam under a stable name (keeps original too).
  if (!is.null(trends_nonparam)) {
    # Exact numbers (.exact_id): some SE paths key it with paste().
    d[, "trends_np_XX" := .exact_id(get(trends_nonparam))]
  }
  data.table::setnames(d, c(outcome, group, time, treatment),
                       c("outcome_XX", "group_XX", "time_XX", "treatment_XX"),
                       skip_absent = FALSE)
  # A group without a single outcome, or without a single treatment, leaves
  # before anything is counted (did_multiplegt_main.R:94-96).
  d[, seen_XX := any(!is.na(outcome_XX)) && any(!is.na(treatment_XX)),
    by = group_XX]
  if (!all(d$seen_XX)) d <- d[seen_XX == TRUE]
  d[, seen_XX := NULL]
  # The user's own labels, for save_sample.
  d[, `:=`(grp_orig_XX = group_XX, time_orig_XX = time_XX)]
  # Recode group and time to consecutive integers so the U-statistic
  # arithmetic doesn't depend on raw labels.
  d[, group_XX := .dyn_rank(group_XX)]
  d[, time_XX  := .dyn_rank(time_XX)]
  data.table::setkeyv(d, c("group_XX", "time_XX"))

  # Un-aggregated data: collapse to one row per (group, time) cell.
  # dCDH estimators work on group-by-period cells, and DIDmultiplegtDYN
  # collapses any panel with a repeated (group, time) before doing
  # anything else (did_multiplegt_main.R:119-137): every analysis variable
  # becomes its weighted mean within the cell, and the cell's weight --
  # its N_gt -- becomes the SUM of the weights, so a duplicated firm-year
  # counts twice as one cell rather than as two rows. Rows with missing
  # treatment carry no weight there.
  #
  # didgpu kept the duplicates as separate rows. That double-counted
  # them and, because every lag below is taken by row, misaligned the
  # long differences of each affected group. On the tax panels (9
  # duplicated firm-years in ntr_tax) it moved estimates by up to 2e-4.
  d[is.na(weight_XX_input), weight_XX_input := 0]
  if (anyDuplicated(d, by = c("group_XX", "time_XX")) > 0L) {
    d[is.na(treatment_XX), weight_XX_input := 0]
    other <- setdiff(names(d), c("group_XX", "time_XX", "weight_XX_input"))
    num <- other[vapply(d[, other, with = FALSE], is.numeric, logical(1))]
    chr <- setdiff(other, num)
    .wmean <- function(x, w) {
      ok <- !is.na(x)
      if (!any(ok)) return(NA_real_)
      stats::weighted.mean(x[ok], w[ok])
    }
    agg_num <- d[, lapply(.SD, .wmean, w = weight_XX_input),
                 by = c("group_XX", "time_XX"), .SDcols = num]
    agg_w <- d[, list(weight_XX_input = sum(weight_XX_input, na.rm = TRUE)),
               by = c("group_XX", "time_XX")]
    d_new <- merge(agg_num, agg_w, by = c("group_XX", "time_XX"))
    if (length(chr)) {
      agg_chr <- d[, lapply(.SD, function(x) x[1L]),
                   by = c("group_XX", "time_XX"), .SDcols = chr]
      d_new <- merge(d_new, agg_chr, by = c("group_XX", "time_XX"))
    }
    d <- d_new
    data.table::setkeyv(d, c("group_XX", "time_XX"))
  }

  # Balance the panel: one row per (group, time) over the full
  # observed (group x time) grid.
  full_grid <- data.table::CJ(group_XX = sort(unique(d$group_XX)),
                              time_XX  = sort(unique(d$time_XX)))
  # The reference applies its sample restrictions and missing-treatment
  # rules BEFORE it balances the panel, so they only ever see rows the
  # user supplied. Mark those; the balancing fill-in rows are not "rows"
  # for any of the rules below.
  d[, present_XX := TRUE]
  d <- merge(full_grid, d, by = c("group_XX", "time_XX"), all.x = TRUE)
  d[is.na(present_XX), present_XX := FALSE]
  data.table::setkeyv(d, c("group_XX", "time_XX"))

  # Effective weight: 0 if outcome or treatment missing (excluded from
  # sums); otherwise the user's weight column (default 1).
  d[, N_gt_XX := ifelse(!is.na(outcome_XX) & !is.na(treatment_XX),
                         weight_XX_input, 0)]
  d[is.na(N_gt_XX), N_gt_XX := 0]
  # weight_XX_input is kept until the sample restrictions below have run;
  # they blank rows, so N_gt is recomputed after them.

  # When each group's treatment is first and last known, and when it first goes
  # missing after the first outcome. The reference notes these before it drops
  # anything (main.R:151-160), so a treatment seen only in a period that is
  # dropped below still counts as known.
  first_last <- function(x, f) if (length(x)) f(x) else NA_integer_
  d[, `:=`(min_t_dnm_XX = first_last(time_XX[!is.na(treatment_XX)], min),
           max_t_dnm_XX = first_last(time_XX[!is.na(treatment_XX)], max),
           mty_XX = first_last(time_XX[present_XX & !is.na(outcome_XX)], min)),
    by = group_XX]
  d[, mtdm_XX := first_last(
        time_XX[present_XX & is.na(treatment_XX) & !is.na(mty_XX) &
                  time_XX >= mty_XX], min),
    by = group_XX]

  # dont_drop_larger_lower: by default, drop rows from groups that have
  # had BOTH a strict increase AND a strict decrease in treatment
  # (non-monotone path). Reference: main.R:185-191. The drop is partial
  # — only the rows AFTER the second-direction switch are removed, not
  # the entire group. Skip this whole block when dont_drop_larger_lower
  # is TRUE.
  if (!isTRUE(dont_drop_larger_lower)) {
    # Per-group baseline treatment, broadcast in place. Keyed off the
    # group's OWN first period with non-missing treatment, not the global
    # first period -- see the d_sq_XX note below.
    d[, d_sq_tmp := {
        ok <- !is.na(treatment_XX)
        if (any(ok)) {
          mean(treatment_XX[ok][time_XX[ok] == min(time_XX[ok])])
        } else NA_real_
      },
      by = group_XX]
    d[, diff_from_sq_tmp := treatment_XX - d_sq_tmp]
    data.table::setorder(d, group_XX, time_XX)
    d[, ever_strict_increase_tmp := as.integer(pmin(1L,
        cumsum(diff_from_sq_tmp > 0 & !is.na(treatment_XX)))),
      by = group_XX]
    d[, ever_strict_decrease_tmp := as.integer(pmin(1L,
        cumsum(diff_from_sq_tmp < 0 & !is.na(treatment_XX)))),
      by = group_XX]
    d <- d[!(ever_strict_increase_tmp == 1L & ever_strict_decrease_tmp == 1L)]
    d[, c("d_sq_tmp", "diff_from_sq_tmp",
          "ever_strict_increase_tmp", "ever_strict_decrease_tmp") := NULL]
  }

  # Baseline treatment per group: treatment at the group's OWN first
  # period with non-missing treatment. This mirrors the reference exactly
  # (main.R:148-180, where min_time_d_nonmiss_XX is computed
  # `by = group_XX` and d_sq_XX is the mean of treatment at that period).
  #
  # It must NOT key off the global min(time_XX). On an unbalanced panel a
  # late-entering group has treatment_XX = NA at the global first period
  # -- the CJ balancing merge above creates the row but leaves it missing
  # -- so a global lookup returned NA for that group's d_sq_XX. Two things
  # then went wrong:
  #   1. F_g_XX below requires !is.na(d_sq_XX), so it fell through to
  #      T_max + 1 and the group was reclassified as a never-switcher.
  #   2. The NA propagated into the (time, d_sq) cohort-key encoding used
  #      by the fast backends (backend.R), forcing its string-factor
  #      fallback branch and producing different cohort groupings than
  #      the reference.
  # Net effect: backends "r" / "cpu" / CUDA disagreed with DIDmultiplegtDYN
  # on any unbalanced panel (max |diff| ~1.8e-01 on the reported reprex),
  # while backend "reference" happened to agree anyway -- so a parity test
  # pinned to "reference" could not see it either. On a BALANCED panel the
  # group's own first period IS the global first period, so every backend
  # agreed exactly; that is why the randomized differential suite, whose
  # simulator emitted only balanced panels, ran clean throughout.
  # Regression test: tests/testthat/test-unbalanced-parity.R.
  d[, d_sq_XX := {
      ok <- !is.na(treatment_XX)
      if (any(ok)) {
        mean(treatment_XX[ok][time_XX[ok] == min(time_XX[ok])])
      } else NA_real_
    },
    by = group_XX]

  # ---- From F_g to S_g, in DIDmultiplegtDYN's order -------------------
  # Reference: did_multiplegt_main.R:193-300. The ORDER is load-bearing:
  # each restriction below changes what the next one sees, and G -- the
  # group count every U-statistic is scaled by -- is fixed part-way
  # through, so groups removed before that point do not count and groups
  # removed after it still do.
  #
  # didgpu used to skip almost all of this: it had no flat-cohort drop,
  # no no-control-cell drop, none of the missing-treatment rules, and a
  # per-group rather than per-cohort T_g. None of that matters on a
  # balanced panel with never-switchers in every cohort, which is why
  # every parity test passed; on panels with gaps it moved estimates by
  # up to 0.0011 (tric_tax) against DIDmultiplegtDYN, most visibly under
  # only_never_switchers = TRUE, since rule (5) below turns ambiguous
  # switchers into never-switchers.
  #
  # "Rows" below means rows the user supplied (present_XX). A row the
  # reference DROPS is blanked here instead -- present_XX FALSE, outcome
  # and treatment NA -- because the reference's balancing step then
  # re-creates it as an empty row anyway.
  cohort_c <- c(if (is.null(continuous)) "d_sq_XX",
                if ("trends_np_XX" %in% names(d)) "trends_np_XX")

  # (1) F_g: first period whose observed treatment differs from the
  #     baseline (main.R:193-201). 0 for never-switchers until T_max is
  #     known.
  d[, F_g_XX := {
      ok <- present_XX & !is.na(treatment_XX) & !is.na(d_sq_XX) &
            treatment_XX != d_sq_XX
      if (any(ok)) as.integer(min(time_XX[ok])) else 0L
    },
    by = group_XX]

  # (2) Drop every baseline cohort whose groups all share one switch date
  #     -- there is no comparison to make within it (main.R:211-213). Rows
  #     are removed outright: this happens BEFORE G is fixed.
  keep_g <- d[present_XX == TRUE,
              list(v = stats::sd(F_g_XX)),
              by = cohort_c]
  if (length(cohort_c)) {
    keep_g <- keep_g[is.finite(v) & v > 0, cohort_c, with = FALSE]
    keep_g[, in_cohort_XX := TRUE]
    d[, in_cohort_XX := keep_g[d, on = cohort_c, x.in_cohort_XX]]
    # Only rows the user supplied have a cohort when trends_nonparam is part of
    # it. The balancing fill-ins have none, and must stay for as long as their
    # group does: without them a lag would reach across the gap.
    d[present_XX == TRUE & is.na(in_cohort_XX),
      `:=`(present_XX = FALSE, outcome_XX = NA_real_, treatment_XX = NA_real_)]
    d[, in_cohort_XX := any(present_XX), by = group_XX]
    d <- d[in_cohort_XX == TRUE]
    d[, in_cohort_XX := NULL]
  } else if (!(is.finite(keep_g$v[1]) && keep_g$v[1] > 0)) {
    d <- d[0L]
  }
  # Nothing left: the reference stops here, with the same words it uses
  # when no switcher direction is estimable (main.R:225). The condition
  # is classed so a bootstrap resample can be dropped instead.
  if (nrow(d) == 0L) {
    stop(structure(class = c("didgpu_no_effect", "error", "condition"),
                   list(message = .dcdh_no_effect_msg, call = NULL)))
  }
  # Removing whole groups leaves holes in group_XX. Everything downstream
  # assumes groups are numbered 1..G with no holes -- the C++ and CUDA
  # layouts size their per-group arrays and row offsets from that -- so
  # renumber. Before this drop existed, prep never removed a group, so the
  # ids were always consecutive and nothing had to.
  d[, group_XX := as.integer(factor(group_XX))]
  data.table::setkeyv(d, c("group_XX", "time_XX"))

  # (3) Drop (period, cohort) cells in which every group has already
  #     changed treatment: nothing there can serve as a control
  #     (main.R:218-220). This happens AFTER G is fixed (main.R:215), so
  #     the rows are blanked, not removed, and their groups still count.
  d[, chg_XX := as.integer(present_XX & !is.na(treatment_XX) &
                             !is.na(d_sq_XX) & treatment_XX != d_sq_XX)]
  d[, never_chg_XX := 1L - cummax(chg_XX), by = group_XX]
  d[present_XX == TRUE,
    ctl_cell_XX := max(never_chg_XX),
    by = c("time_XX", cohort_c)]
  d[present_XX == TRUE & ctl_cell_XX == 0L,
    `:=`(present_XX = FALSE, outcome_XX = NA_real_, treatment_XX = NA_real_)]
  d[, c("chg_XX", "never_chg_XX", "ctl_cell_XX") := NULL]

  # T_max and t_min over the rows that survive (main.R:221-222); the
  # reference's balanced panel then spans only those periods.
  T_max <- max(d$time_XX[d$present_XX])
  t_min <- min(d$time_XX[d$present_XX])
  d <- d[time_XX >= t_min & time_XX <= T_max]
  T_max1 <- as.integer(T_max + 1L)
  d[F_g_XX == 0L, F_g_XX := T_max1]
  # drop_if_d_miss_before_first_switch (main.R:170-176, 240-244): once a
  # group's treatment goes missing -- after its outcome is first seen --
  # before its first switch, its outcomes from then on are dropped.
  if (isTRUE(drop_if_d_miss_before_first_switch)) {
    d[!is.na(mtdm_XX) & mtdm_XX < F_g_XX & time_XX >= mtdm_XX,
      outcome_XX := NA_real_]
  }
  d[, c("mty_XX", "mtdm_XX") := NULL]
  # A group with no surviving row does not reach the reference's balanced
  # panel at all, though it still counts in G.
  d[, ghost_XX := !any(present_XX), by = group_XX]

  # (4) Outcomes before a group's first observed treatment are dropped
  #     (main.R:231).
  d[!is.na(min_t_dnm_XX) & time_XX < min_t_dnm_XX, outcome_XX := NA_real_]

  # (5) Gappy switch dates (main.R:229-245). If the last period observed
  #     before a switch is not the period right before it, the switch
  #     happened somewhere inside a gap and its date is unknown: the group
  #     is demoted to a control, truncated after its last clean period.
  #     Missing treatment inside a known span is imputed -- the status quo
  #     before a switch, the switched-to dose after a cleanly-dated one.
  d[, last_obs_XX := {
        x <- time_XX[!is.na(treatment_XX) & time_XX < F_g_XX]
        if (length(x)) max(x) else -Inf },
    by = group_XX]
  d[, trunc_control_XX := NA_real_]
  d[present_XX & F_g_XX < T_max1 & is.na(treatment_XX) &
      time_XX < last_obs_XX & time_XX > min_t_dnm_XX,
    treatment_XX := d_sq_XX]
  d[F_g_XX < T_max1 & time_XX > last_obs_XX & last_obs_XX < F_g_XX - 1L,
    outcome_XX := NA_real_]
  d[present_XX & F_g_XX < T_max1 & last_obs_XX < F_g_XX - 1L,
    trunc_control_XX := last_obs_XX + 1]
  d[F_g_XX < T_max1 & last_obs_XX < F_g_XX - 1L, F_g_XX := T_max1]
  d[, d_F_g_XX := {
        x <- treatment_XX[time_XX == F_g_XX]
        if (length(x) && any(!is.na(x))) mean(x, na.rm = TRUE) else NA_real_ },
    by = group_XX]
  d[present_XX & F_g_XX < T_max1 & is.na(treatment_XX) &
      time_XX > F_g_XX & last_obs_XX == F_g_XX - 1L,
    treatment_XX := d_F_g_XX]
  # (6) Never-switchers -- demoted ones included -- are controls only up
  #     to their last observed treatment (main.R:243-245).
  d[present_XX & F_g_XX == T_max1 & is.na(treatment_XX) &
      time_XX > min_t_dnm_XX & time_XX < max_t_dnm_XX,
    treatment_XX := d_sq_XX]
  d[F_g_XX == T_max1 & !is.na(max_t_dnm_XX) & time_XX > max_t_dnm_XX,
    outcome_XX := NA_real_]
  d[present_XX & F_g_XX == T_max1, trunc_control_XX := max_t_dnm_XX + 1]

  # trends_lin: first-difference the outcome and the controls, and drop the
  # first period and the groups that switch in the second, which have no
  # earlier difference. The reference does this BEFORE it balances the panel,
  # so a difference is between consecutive rows it still has, whatever the
  # periods in between. Its G was fixed before the drop, and the controls'
  # correction to the standard errors depends on it (.controls_se_prep).
  G_ref <- length(unique(d$group_XX))
  if (isTRUE(trends_lin)) {
    d <- d[F_g_XX != 2L]
    data.table::setorder(d, group_XX, time_XX)
    d[, outcome_nd_XX := outcome_XX]   # undifferenced, for predict_het
    for (v in intersect(unique(c("outcome_XX", controls)), names(d))) {
      x <- as.numeric(d[[v]])
      rows <- which(d$present_XX)
      g_r <- d$group_XX[rows]
      prev <- c(NA, rows[-length(rows)])
      same <- c(FALSE, g_r[-1L] == g_r[-length(g_r)])
      dx <- rep(NA_real_, length(x))
      dx[rows] <- ifelse(same, x[rows] - x[prev], NA_real_)
      data.table::set(d, j = v, value = dx)
    }
    d <- d[time_XX != 1L]
    d[, ghost_XX := !any(present_XX), by = group_XX]
  }
  # A row the reference dropped comes back from its balancing with no
  # trends_nonparam value.
  if ("trends_np_XX" %in% names(d)) d[present_XX == FALSE, trends_np_XX := NA]

  # The rules above blank outcomes and fill treatments, so N_gt is
  # recomputed from them (main.R:271).
  d[, N_gt_XX := ifelse(!is.na(outcome_XX) & !is.na(treatment_XX),
                         weight_XX_input, 0)]
  d[is.na(N_gt_XX), N_gt_XX := 0]

  # (7) T_g: the last period in which the group's cohort still has a
  #     usable control, one less than the cohort's latest truncated switch
  #     date (main.R:272-275). Computed AFTER balancing in the reference,
  #     and its balancing fill-in rows carry F_g but no trunc_control, so
  #     for them F_g_trunc is just F_g -- a never-switcher with any gap
  #     therefore pushes its cohort's T_g to T_max. Ghost groups are not
  #     in that panel and do not count.
  d[, F_g_trunc_XX := ifelse(ghost_XX, NA_real_,
                        ifelse(is.na(trunc_control_XX), F_g_XX,
                               pmin(F_g_XX, trunc_control_XX)))]
  tg_by <- c("d_sq_XX", if ("trends_np_XX" %in% names(d)) "trends_np_XX")
  if (!is.null(continuous)) tg_by <- setdiff(tg_by, "d_sq_XX")
  if (length(tg_by)) {
    d[, T_g_XX := suppressWarnings(as.integer(
          max(F_g_trunc_XX, na.rm = TRUE) - 1L)), by = tg_by]
  } else {
    d[, T_g_XX := suppressWarnings(as.integer(
          max(F_g_trunc_XX, na.rm = TRUE) - 1L))]
  }

  # (8) Switcher direction from the average observed treatment over the
  #     post-switch window [F_g, T_g] (main.R:276-300).
  #     1 = switcher-in, 0 = switcher-out, NA = never-switcher.
  d[, avg_post := {
      ok <- time_XX >= F_g_XX & time_XX <= T_g_XX & !is.na(treatment_XX)
      if (any(ok)) mean(treatment_XX[ok]) else NA_real_
    },
    by = group_XX]
  # With `continuous` the reference compares that average with a copy of the
  # baseline that its balancing fill-in rows do not have, and its filter drops
  # the rows where the comparison is missing. So the fill-ins of every switcher
  # go (an average over no periods is NaN there, which is not missing), and a
  # lag reaches back to the last row the group does have, across the gap.
  # Surely not intended, but it is what DIDmultiplegtDYN (2.4.0) computes.
  if (!is.null(continuous)) {
    d <- d[!(present_XX == FALSE & ghost_XX == FALSE &
               !is.na(F_g_XX) & !is.na(T_g_XX) & F_g_XX != T_g_XX + 1L)]
    data.table::setkeyv(d, c("group_XX", "time_XX"))
  }
  # A switcher whose post-switch treatment averages back to its baseline
  # never switched on net and is dropped entirely -- as a control too
  # (main.R:290-291). That is after G is fixed, so it is blanked, not
  # removed.
  # Rows in the reference's panel from here on: those of groups that have any
  # row, its balancing fill-ins included, less the rows this filter drops. A
  # fill-in can outlive the filter (its trends_nonparam is missing, so its T_g
  # is another cohort's), and then the group still counts in the reference.
  d[, ref_row_XX := !ghost_XX]
  d[, ref_real_XX := present_XX]   # a row of the group's own, not a fill-in
  d[!is.na(avg_post) & avg_post == d_sq_XX & F_g_XX != T_g_XX + 1L &
      !is.na(F_g_XX) & !is.na(T_g_XX),
    `:=`(outcome_XX = NA_real_, N_gt_XX = 0, avg_post = NA_real_,
         F_g_XX = T_max1, present_XX = FALSE, ref_row_XX = FALSE)]
  # A switcher with no observed treatment from its switch on -- its cohort has
  # no control left there, so those rows are gone -- averages over nothing. The
  # reference calls it a switcher-in (NaN is the largest number in polars). It
  # has no effect to estimate, but predict_het uses its placebos.
  d[is.na(avg_post) & F_g_XX < T_max1 & !is.na(d_sq_XX), avg_post := Inf]
  d[, S_g_XX := ifelse(is.na(avg_post) | F_g_XX >= T_max1, NA_integer_,
                ifelse(avg_post > d_sq_XX, 1L,
                ifelse(avg_post < d_sq_XX, 0L, NA_integer_)))]
  # Rows the reference has no weight for: its balancing fill-ins and
  # the rows it drops (blanked here). Only fixest's note reads this.
  d[, no_wt_XX := !present_XX]
  # The user's weight on the rows the reference keeps (design tables).
  d[, wt_in_XX := ifelse(present_XX, weight_XX_input, NA_real_)]
  d[, c("weight_XX_input", "present_XX", "ghost_XX", "min_t_dnm_XX",
        "max_t_dnm_XX", "last_obs_XX", "d_F_g_XX", "trunc_control_XX",
        "F_g_trunc_XX") := NULL]

  # Continuous treatment. Reference: main.R:202-208 + 306-318. Three
  # things happen when `continuous` is set:
  #
  #  (1) Save originals, collapse d_sq cohorts (d_sq_XX = 0 for all).
  #      F_g, S_g, L_g were already computed on the ORIGINAL d_sq, which
  #      is correct (they mean "first period D differed from baseline").
  #
  #  (2) BINARIZE treatment_XX to a +1/-1 signed indicator:
  #      treatment_XX := (F_g <= time) * S_g_het, where S_g_het = +1 for
  #      in-switchers and -1 for out-switchers. This is what flows into
  #      the kernel's diff_y / dist calculations. The original treatment
  #      values are kept as treatment_XX_orig.
  #
  #  (3) Add (time-onset >= j) * baseline^k interaction controls for
  #      j in 2..T_max and k in 1..degree_pol. These absorb time-varying
  #      effects of the continuous baseline.
  if (!is.null(continuous)) {
    degree_pol <- as.integer(continuous)
    stopifnot(degree_pol >= 1L)
    d[, d_sq_XX_orig := d_sq_XX]
    for (pol in seq_len(degree_pol)) {
      d[, paste0("d_sq_", pol, "_XX") := d_sq_XX_orig^pol]
    }
    d[, d_sq_XX := 0]
    # Binarize treatment to a +1/-1 indicator (S_g_het = +1 in, -1 out).
    d[, S_g_het_XX := ifelse(is.na(S_g_XX), NA_integer_,
                              ifelse(S_g_XX == 0L, -1L, S_g_XX))]
    d[, treatment_XX_orig := treatment_XX]
    # A row that is not in the data has no treatment here either; a switcher
    # without one at its switch date is a cell of its own in the variance.
    d[, treatment_XX := ifelse(is.na(S_g_het_XX) | no_wt_XX, NA_real_,
                                as.numeric((F_g_XX <= time_XX) * S_g_het_XX))]
    # Add time x baseline^k interaction controls.
    # Up to the NUMBER of periods, as in the reference: under trends_lin the
    # first period is gone, so that is one less than the last period's label.
    T_max_full <- length(unique(d$time_XX))
    auto_ctrl_names <- character(0)
    for (j in 2L:T_max_full) {
      for (k in seq_len(degree_pol)) {
        col <- sprintf("time_fe_XX_%d_bt%d_XX", j, k)
        d[, (col) := as.numeric(time_XX >= j) *
            get(paste0("d_sq_", k, "_XX"))]
        auto_ctrl_names <- c(auto_ctrl_names, col)
      }
    }
    data.table::setattr(d, "didgpu_auto_controls", auto_ctrl_names)
  }

  # L_g_XX = horizon of post-switch periods available for this group.
  d[, L_g_XX := pmax(0L, as.integer(T_g_XX - F_g_XX + 1L))]
  d[is.na(L_g_XX), L_g_XX := 0L]

  # d_fg_XX = treatment at F_g, i.e. the dose the group switches INTO.
  # Only the analytic SEs use it: switcher cells there are pooled by
  # treatment PATH (baseline dose AND the dose switched into), not by
  # period. Reference: did_multiplegt_main.R:319-321.
  d[, d_fg_XX := ifelse(time_XX == F_g_XX, treatment_XX, NA_real_)]
  d[, d_fg_XX := mean(d_fg_XX, na.rm = TRUE), by = group_XX]
  d[is.na(d_fg_XX) & F_g_XX == (T_max + 1L), d_fg_XX := d_sq_XX]

  # L_g_placebo_XX = max placebo horizon supported for this group.
  # Reference did_multiplegt_main.R:324: min(L_g, F_g - 2) when F_g >= 3.
  # This is the largest k such that BOTH t = F_g + k - 1 fits in the
  # observed window AND t - 2k = F_g - k - 1 >= 1 (placebo diff exists).
  d[, L_g_placebo_XX := ifelse(F_g_XX >= 3L,
                                pmin(L_g_XX, as.integer(F_g_XX - 2L)),
                                NA_integer_)]

  # never_change_d_XX: at this (g, t), the group has not yet switched
  # (i.e., is still a valid control for any switcher reaching event-time
  # k such that t < F_g_other for that other group).
  d[, never_change_d_XX := as.integer(time_XX < F_g_XX & N_gt_XX > 0)]

  # Tag the panel so .compute_effects knows to use the trends_lin logic.
  if (isTRUE(trends_lin)) data.table::setattr(d, "didgpu_trends_lin", TRUE)
  data.table::setattr(d, "didgpu_G_ref", G_ref)

  # First difference of outcome (used for k=1; longer differences built
  # per-event-time inside the core).
  d[, diff_y_XX := outcome_XX - data.table::shift(outcome_XX, 1L,
                                                   type = "lag"),
    by = group_XX]

  # Every backend adds scratch columns to this table by reference; make
  # sure there are free column slots for them however wide the user's
  # data is (see the note in .backend_r_impl).
  data.table::setalloccol(d, 1024L)
  d
}


# Switchers whose own cell has weight 0, or a missing weight: the reference
# leaves them out of every sum but counts them in its Switchers column.
#' @keywords internal
#' @noRd
.zero_weight_switchers <- function(d, k, direction, diff_y, n_control,
                                   placebo = FALSE) {
  i <- which(d$N_gt_XX == 0 & d$time_XX == d$F_g_XX + k - 1L & k <= d$L_g_XX &
               d$S_g_XX == direction & !is.na(d$outcome_XX) &
               !is.na(diff_y) & n_control > 0)
  if (length(i) && "still_switcher_XX" %in% names(d)) {
    i <- i[d$still_switcher_XX[i] %in% 1L]
  }
  if (placebo && length(i) && "still_switcher_pl_XX" %in% names(d)) {
    i <- i[d$still_switcher_pl_XX[i] %in% 1L]
  }
  length(i)
}


#' Compute the per-event-time U-statistic for a single switcher direction
#'
#' Implements the core formula in section 3 of reference_internals.md
#' for event-time `k` only, single direction, no controls, no placebos.
#' This is the kernel that would later be moved to C++ (cpu backend)
#' and CUDA (cuda backend).
#'
#' @param d The prepared panel (output of .prep_panel).
#' @param k Integer event-time (1, 2, ...).
#' @param direction 1 for switcher-in, 0 for switcher-out.
#' @return A list with `att` (the event-time-k ATT estimate),
#'   `N_inc` (number of contributing switcher cells), and
#'   `U_g` (per-group contribution to the numerator).
#'
#' @keywords internal
#' @noRd
.core_one_event_time <- function(d_in, k, direction = 1L, prefit = NULL,
                                  only_never_switchers = FALSE,
                                  normalized = FALSE,
                                  want_delta = FALSE,
                                  want_se = FALSE,
                                  cluster_col = NULL,
                                  skip_prep = FALSE,
                                  less_conservative = FALSE) {
  k <- as.integer(k)
  stopifnot(k >= 1L)
  # We operate directly on `d_in` (data.table by reference). Per-call
  # scratch columns (diff_y_k_XX, dist_k_XX, never_change_k_XX,
  # N_t_control, N_t_switch, ratio_XX, kernel_XX, contrib_mask_XX) are
  # overwritten on every call with the SAME column names, so successive
  # calls (different k or direction) don't see each other's residue.
  # Copying defensively was costing ~12% of total time at scale.
  #
  # The chunk above the `if (skip_prep)` gate is direction-independent —
  # only diff_y_k_XX, controls adjustment, never_change_k_XX, and
  # N_t_control. .compute_effects sets `skip_prep = TRUE` on the second
  # of the in/out direction calls at the same `k` to avoid redoing
  # this work, which saves ~20% wall time at large panels.
  d <- d_in
  G <- length(unique(d$group_XX))
  T_max_XX <- max(d$time_XX)

  # Cohort grouping columns: (time, d_sq) plus trends_nonparam if present.
  cohort_cols <- c("time_XX", "d_sq_XX")
  if ("trends_np_XX" %in% names(d)) cohort_cols <- c(cohort_cols, "trends_np_XX")

  if (!isTRUE(skip_prep)) {
    # Long difference at horizon k.
    if (k == 1L) {
      d[, diff_y_k_XX := diff_y_XX]
    } else {
      d[, diff_y_k_XX := outcome_XX -
          data.table::shift(outcome_XX, k, type = "lag"),
        by = group_XX]
    }

    # Apply controls adjustment: for each baseline level l, subtract
    # sum_c theta_d[l, c] * (X_c_t - lag(X_c_t, k)) from diff_y_k for
    # rows with d_sq == l. Reference: did_multiplegt_dyn_core.R:267-269.
    if (!is.null(prefit) && length(prefit$controls) > 0L) {
      for (l in prefit$dsq_levels) {
        key <- as.character(l)
        theta_l <- prefit$theta[[key]]
        if (is.null(theta_l) || all(theta_l == 0)) next
        mask <- d$d_sq_XX == l
        adj <- rep(0, nrow(d))
        for (c in seq_along(prefit$controls)) {
          cname <- prefit$controls[c]
          # Long-difference the c-th control at horizon k.
          d[, ".__diff_X_k_XX" := get(cname) -
              data.table::shift(get(cname), k, type = "lag"),
            by = group_XX]
          dx <- d$.__diff_X_k_XX
          adj <- adj + theta_l[c] * ifelse(is.na(dx), 0, dx)
        }
        d[mask, diff_y_k_XX := diff_y_k_XX - adj[mask]]
        d[, ".__diff_X_k_XX" := NULL]
      }
    }

    # Controls first (needed to gate the switcher mask).
    d[, never_change_k_XX := as.integer(time_XX < F_g_XX &
                                         N_gt_XX > 0 &
                                         !is.na(diff_y_k_XX))]
    d[is.na(never_change_k_XX), never_change_k_XX := 0L]

    # only_never_switchers: restrict controls to TRUE never-switchers
    # (drop pre-switch rows of units that eventually switch). Reference:
    # did_multiplegt_dyn_core.R:132-134.
    if (isTRUE(only_never_switchers)) {
      d[F_g_XX < T_max_XX + 1L, never_change_k_XX := 0L]
    }

    # Per-(time, baseline-cohort) control mass. Reference:
    # did_multiplegt_dyn_core.R:137. Grouped by (time, d_sq, trends_nonparam).
    # Using in-place grouped assignment instead of merge — same result, ~5x
    # faster (no second data.table allocation + bmerge).
    d[, N_t_control := sum(N_gt_XX * never_change_k_XX),
      by = cohort_cols]
  }

  # Switcher-cell indicator: at time t == F_g + k - 1, group is a
  # switcher in this direction, the horizon is reachable, a valid
  # diff_y exists at this row, AND there are controls in the same
  # (time, d_sq) cohort. The N_t_control > 0 condition mirrors the
  # reference at did_multiplegt_dyn_core.R:197 and is essential when
  # a switcher's cohort has no concurrent controls.
  d[, dist_k_XX := as.integer(
        time_XX == (F_g_XX + k - 1L) &
        k <= L_g_XX &
        !is.na(S_g_XX) & S_g_XX == direction &
        !is.na(diff_y_k_XX) &
        N_gt_XX > 0 &
        !is.na(N_t_control) & N_t_control > 0
      )]
  d[is.na(dist_k_XX), dist_k_XX := 0L]
  # If same_switchers is in force, also gate on still_switcher_XX == 1
  # (the unit must qualify at EVERY event-time q in 1..effects).
  if ("still_switcher_XX" %in% names(d)) {
    d[still_switcher_XX != 1L, dist_k_XX := 0L]
  }

  # Per-(time, cohort) switcher mass (used in the ratio N_t_g / N_t_control).
  d[, N_t_switch := sum(N_gt_XX * dist_k_XX),
    by = cohort_cols]

  # Total incidence: total switcher contribution across all valid times.
  # NB: N_inc stays the WEIGHTED switcher mass and continues to drive the
  # Neyman direction-pooling and ATE weights (estimate path -- do not change).
  N_inc <- sum(d$N_gt_XX * d$dist_k_XX, na.rm = TRUE)
  # Output-only reported switcher counts (separate from the estimate). The
  # reference reports an unweighted Switchers column AND a weighted
  # Switchers.w column; with no weights N_gt is 0/1 so they coincide.
  N_sw_unw <- sum(d$dist_k_XX, na.rm = TRUE) +            # -> Switchers
    .zero_weight_switchers(d, k, direction, d$diff_y_k_XX, d$N_t_control)
  N_sw_w   <- sum(d$N_gt_XX * d$dist_k_XX, na.rm = TRUE)  # -> Switchers.w

  if (N_inc == 0) {
    # No switchers reach event-time k; ATT is undefined.
    return(list(att = NA_real_, N_inc = 0L,
                N_sw_unw = 0L, N_sw_w = 0, N_eff = 0L, N_eff_w = 0,
                U_g = numeric(G), u_var = numeric(G)))
  }

  # The U-statistic kernel. From section 3 of reference_internals.md:
  #   U_gt_temp = dummy * (G/N_inc) * 1[t in (k+1)..T_g] * N_gt
  #               * (dist - (N_t_switch / N_t_control) * never_change_k)
  #               * diff_y_k
  # For our simplified case (no `same_switchers` filter, no controls),
  # `dummy` is just `S_g_XX == direction` (i.e., the group is a
  # switcher in this direction at all). For controls and switchers
  # alike the indicator is on; the per-row contribution is non-zero
  # only when at least one of `dist_k_XX` or `never_change_k_XX` is 1.
  d[, ratio_XX := ifelse(N_t_control > 0,
                          N_t_switch / N_t_control, 0)]
  d[, kernel_XX := (G / N_inc) *
                   as.integer(time_XX >= (k + 1L) & time_XX <= T_g_XX) *
                   N_gt_XX *
                   (dist_k_XX - ratio_XX * never_change_k_XX) *
                   diff_y_k_XX]
  d[is.na(kernel_XX), kernel_XX := 0]

  U_g <- d[, list(U_g = sum(kernel_XX)), by = group_XX]

  # Per the reference (did_multiplegt_main.R:892-893):
  #   DID_i = sum_g U_Gg_i / G
  # i.e., average per-group U-statistic across ALL groups (including
  # controls and never-switchers; their U_g entries are 0).
  att <- sum(U_g$U_g) / G

  # N_eff = count of contributing observations (rows). Mirrors the
  # reference's count_i_core_XX summation. A row contributes if it
  # is a switcher cell OR an active control cell (never_change in a
  # cohort that has at least one switcher at this time and within the
  # post-window). For binary panels with no weights, N_gt is always
  # 0 or 1.
  # Contribution mask: switcher cell OR active control cell, within the
  # post-window. Kept as a 0/1 mask so we can report BOTH the unweighted
  # count and the weighted sum without per-cell rounding (the old code did
  # sum(as.integer(N_gt * mask)), which floored each cell's weight before
  # summing -> undercounted N.w on weighted panels).
  d[, contrib_mask_XX := as.integer(time_XX >= (k + 1L) & time_XX <= T_g_XX) *
        as.integer((dist_k_XX == 1L) |
         (never_change_k_XX == 1L & !is.na(N_t_switch) & N_t_switch > 0))]
  d[is.na(contrib_mask_XX), contrib_mask_XX := 0L]
  N_eff   <- sum(d$contrib_mask_XX, na.rm = TRUE)              # -> N (unweighted obs)
  N_eff_w <- sum(d$N_gt_XX * d$contrib_mask_XX, na.rm = TRUE)  # -> N.w (weighted obs)

  # delta_norm: average cumulative treatment-change magnitude for switchers
  # at event-time k in this direction. Reference: did_multiplegt_dyn_core.R
  # lines 772-796. Used by main.R:1086-1090 to build delta_D_i_global, which
  # divides DID_i_XX (line 1124-1126) when normalized=TRUE.
  #
  # Per-row contribution: at switcher cells (dist == 1):
  #   (N_gt / N_inc) * sign * sum_treat_until_k_g
  # where sign = +1 for in (S_g=1), -1 for out (S_g=0) — i.e. sign = 2*S_g-1.
  # sum_treat_until_k_g = sum over t in [F_g, F_g+k-1] of (D_t - D_baseline).
  # For continuous treatment, use ORIGINAL D values (treatment_XX has been
  # binarized in prep) — reference at lines 773-784.
  delta_norm <- if (isTRUE(normalized)) {
    has_orig <- all(c("treatment_XX_orig", "d_sq_XX_orig") %in% names(d))
    t_col <- if (has_orig) "treatment_XX_orig" else "treatment_XX"
    b_col <- if (has_orig) "d_sq_XX_orig"      else "d_sq_XX"
    d[, sum_temp_XX := ifelse(
          time_XX >= F_g_XX &
          time_XX <= (F_g_XX - 1L + k) &
          !is.na(S_g_XX) & S_g_XX == direction,
          get(t_col) - get(b_col), NA_real_)]
    d[, sum_treat_until_XX := sum(sum_temp_XX, na.rm = TRUE),
      by = group_XX]
    sign_dir <- if (direction == 1L) 1 else -1
    d[, delta_cum_XX := ifelse(
          dist_k_XX == 1L,
          (N_gt_XX / N_inc) * sign_dir * sum_treat_until_XX,
          NA_real_)]
    val <- sum(d$delta_cum_XX, na.rm = TRUE)
    d[, c("sum_temp_XX", "sum_treat_until_XX", "delta_cum_XX") := NULL]
    val
  } else NA_real_

  # delta_ate: the AVERAGE CURRENT-PERIOD treatment change among
  # event-time-k switchers in this direction,
  #     sum over dist_k == 1 of (N_gt / N_inc) * |D_gt - d_sq|,
  # written with S_g so it mirrors the reference expression exactly.
  #
  # This is a DIFFERENT object from delta_norm above. The reference keeps
  # both and uses them for different things:
  #   delta_norm_i_XX (core:536-551) is CUMULATIVE -- it sums D_t - d_sq
  #     over t in [F_g, F_g + k - 1] -- and divides the per-event-time
  #     effect when normalized = TRUE. It is built only under `normalized`.
  #   delta_D_i_XX (core:912-923) is the CURRENT period's change only, is
  #     built unconditionally, and is the denominator U_Gg_den_XX behind
  #     Av_tot_eff (main:930-933).
  # Conflating the two makes the ATE wrong by a factor of the exposure
  # length, so they stay separate here.
  delta_ate <- if (isTRUE(want_delta)) .delta_ate_from_mask(d, N_inc)
               else NA_real_

  # Analytic-SE influence contribution, one value per group. Same kernel
  # as the estimate with diff_y replaced by its within-cell residual --
  # see R/analytic_se.R.
  u_var <- if (isTRUE(want_se)) {
    .se_u_g_var(d, k, G, N_inc, cohort_cols, cluster_col,
                less_conservative = less_conservative)
  } else NULL
  # With controls, less the estimation error of their coefficients.
  if (!is.null(u_var) && length(prefit$se)) {
    u_var <- u_var - .controls_part2(d, prefit$se, prefit$controls, k, G,
                                     N_inc, "dist_k_XX", "ratio_XX",
                                     "never_change_k_XX")
  }

  list(att = att,
       N_inc = N_inc,              # EXACT weighted switcher mass (Neyman pooling + ATE weight); never truncate
       N_sw_unw = N_sw_unw,        # unweighted switchers -> Switchers col
       N_sw_w   = N_sw_w,          # weighted   switchers -> Switchers.w col
       N_eff    = N_eff,           # unweighted obs       -> N col
       N_eff_w  = N_eff_w,         # weighted   obs       -> N.w col
       U_g = U_g$U_g,
       u_var = u_var,
       delta_norm = delta_norm,
       delta_ate = delta_ate)
}


# Average current-period treatment change among the switchers selected by
# `dist_k_XX`, i.e. the reference's delta_D_i_XX. `d` must already carry
# the (k, direction) switcher mask; every backend builds that mask on its
# way to N_inc, so this is only the final reduction.
# Reference: did_multiplegt_dyn_core.R:912-923.
#' @keywords internal
#' @noRd
.delta_ate_from_mask <- function(d, N_inc) {
  if (!is.finite(N_inc) || N_inc == 0) return(NA_real_)
  has_orig <- all(c("treatment_XX_orig", "d_sq_XX_orig") %in% names(d))
  t_col <- if (has_orig) "treatment_XX_orig" else "treatment_XX"
  b_col <- if (has_orig) "d_sq_XX_orig"      else "d_sq_XX"
  d[, delta_ate_XX := ifelse(
        dist_k_XX == 1L,
        (N_gt_XX / N_inc) *
          ((get(t_col) - get(b_col)) * S_g_XX +
           (1 - S_g_XX) * (get(b_col) - get(t_col))),
        NA_real_)]
  v <- sum(d$delta_ate_XX, na.rm = TRUE)
  d[, "delta_ate_XX" := NULL]
  v
}


# Same quantity for the C++ / CUDA kernel paths, which return only att and
# N_inc and so have no mask left over to reduce. Rebuilds the (k, direction)
# switcher mask on `prepped` by reference -- exactly the recipe those
# backends use for N_inc -- and drops the scratch columns again.
#
# The simple form is exact here: both kernel backends reject every option
# that would change the mask (controls, weights, same_switchers,
# only_never_switchers, normalized, trends_*) and fall back to the R
# backend for those -- see .backend_cpu / .backend_cuda.
#' @keywords internal
#' @noRd
.delta_ate_kernel_path <- function(prepped, k, direction,
                                    want_se = FALSE, G = NULL,
                                    cluster_col = NULL) {
  d <- prepped
  k <- as.integer(k)
  if (is.null(G)) G <- length(unique(d$group_XX))
  cohort_cols <- c("time_XX", "d_sq_XX")
  if ("trends_np_XX" %in% names(d)) cohort_cols <- c(cohort_cols, "trends_np_XX")
  if (k == 1L) {
    d[, diff_y_k_XX := diff_y_XX]
  } else {
    d[, diff_y_k_XX := outcome_XX -
        data.table::shift(outcome_XX, k, type = "lag"),
      by = group_XX]
  }
  d[, never_change_k_XX := as.integer(time_XX < F_g_XX &
                                        N_gt_XX > 0 &
                                        !is.na(diff_y_k_XX))]
  d[is.na(never_change_k_XX), never_change_k_XX := 0L]
  d[, N_t_control := sum(N_gt_XX * never_change_k_XX), by = cohort_cols]
  d[, dist_k_XX := as.integer(
       time_XX == (F_g_XX + k - 1L) &
       k <= L_g_XX &
       !is.na(S_g_XX) & S_g_XX == direction &
       !is.na(diff_y_k_XX) &
       N_gt_XX > 0 &
       !is.na(N_t_control) & N_t_control > 0
     )]
  d[is.na(dist_k_XX), dist_k_XX := 0L]
  N_inc <- sum(d$N_gt_XX * d$dist_k_XX, na.rm = TRUE)
  delta <- .delta_ate_from_mask(d, N_inc)
  u_var <- NULL
  if (isTRUE(want_se)) {
    # .se_u_g_var needs the switcher/control ratio the C++ and CUDA
    # kernels compute internally and never hand back.
    d[, N_t_switch := sum(N_gt_XX * dist_k_XX), by = cohort_cols]
    d[, ratio_XX := ifelse(N_t_control > 0, N_t_switch / N_t_control, 0)]
    u_var <- .se_u_g_var(d, k, G, N_inc, cohort_cols, cluster_col)
    d[, c("N_t_switch", "ratio_XX") := NULL]
  }
  d[, c("diff_y_k_XX", "never_change_k_XX", "N_t_control",
        "dist_k_XX") := NULL]
  list(delta_ate = delta, u_var = u_var)
}


# -------- Av_tot_eff: the average total effect per unit of treatment --------
#
# The reference does NOT form its ATE as an N-weighted average of the
# per-event-time DIDs. It builds, separately for each switching direction
# s (in / out), a group-level ratio
#
#   U_Gg^s_g = ( sum_k w^s_k * U_Gg^s_{k,g} ) / ( sum_k w^s_k * Delta^s_k )
#
# with w^s_k = N^s_k / sum_j N^s_j, and Delta^s_k the average CURRENT-PERIOD
# treatment change among event-time-k switchers in direction s
# (did_multiplegt_dyn_core.R:899-934 -- note this is delta_D_i_XX, not the
# cumulative delta_norm_i_XX that `normalized` uses). The two are pooled
# with w_plus = den^+ * sum_N1 / (den^+ * sum_N1 + den^- * sum_N0) and
# summed over groups (did_multiplegt_main.R:907-923).
#
# Substituting w^s_k and w_plus, the arm-level constants cancel and the
# whole thing collapses to a single ratio over event-times:
#
#   ATE = sum_k ( N^+_k E^+_k + N^-_k E^-_k ) / sum_k ( N^+_k D^+_k + N^-_k D^-_k )
#
# Both sums are already available per event-time in pooled form, because
#   N_k * DID_k_raw   = N^+_k E^+_k + N^-_k E^-_k   (Neyman pooling)
#   N_k * delta_D_k   = N^+_k D^+_k + N^-_k D^-_k   (same weights)
# so
#   ATE = sum_k N_k * DID_k_raw / sum_k N_k * delta_D_k.
#
# The numerator is always the UNNORMALIZED DID: `normalized` divides the
# reported per-event-time effects by delta_D_k, but Av_tot_eff carries its
# own denominator and is unaffected by that argument.
#
# When treatment is binary and absorbing, every switcher is at dose 1 and
# baseline 0 in its event-time-k cell, so Delta_k == 1 and this reduces to
# the plain N-weighted average that didgpu used to report unconditionally.
# That is why the two agreed exactly on absorbing binary designs and
# diverged by the average dose on every other design.
#
# The collapse needs each arm's own denominator, sum_k N^s_k Delta^s_k, to
# be non-zero. Where it is 0 (with a treatment that goes up and down, the
# dose changes of an arm's event-times can cancel), the reference's U_Gg^s
# is 0/0 and its weight w_plus puts nothing on that arm (w_plus = 0 for the
# arm in, 1 for the arm out); the ATE is the other arm's. Its arithmetic,
# 0 * NaN, then turns the whole sum into NaN, which it reports as 0 with a
# standard error of 0. didgpu reports the other arm's ATE. So the sums are
# kept per arm: .ate_acc() starts them, .ate_acc_add() adds an event-time
# (only one whose pooled effect and dose change exist), and .ate_from_acc()
# gives the estimate and its analytic SE.
#' @keywords internal
#' @noRd
.ate_acc <- function(G = 0L, want_se = FALSE) {
  list(num = c(0, 0), den = c(0, 0), mag = c(0, 0), n = c(0, 0),
       u = if (isTRUE(want_se)) list(numeric(G), numeric(G)) else NULL)
}

# att_out is the out-arm effect with the pooling sign (-att), and uv_out
# its influence vector as the kernels return it (it enters negated).
#' @keywords internal
#' @noRd
.ate_acc_add <- function(acc, n_in, att_in, da_in, uv_in,
                         n_out, att_out, da_out, uv_out) {
  if (n_in > 0) {
    acc$num[1L] <- acc$num[1L] + n_in * att_in
    acc$den[1L] <- acc$den[1L] + n_in * da_in
    acc$mag[1L] <- acc$mag[1L] + abs(n_in * da_in)
    acc$n[1L]   <- acc$n[1L] + n_in
    if (!is.null(acc$u) && !is.null(uv_in)) acc$u[[1L]] <- acc$u[[1L]] + n_in * uv_in
  }
  if (n_out > 0) {
    acc$num[2L] <- acc$num[2L] + n_out * att_out
    acc$den[2L] <- acc$den[2L] + n_out * da_out
    acc$mag[2L] <- acc$mag[2L] + abs(n_out * da_out)
    acc$n[2L]   <- acc$n[2L] + n_out
    if (!is.null(acc$u) && !is.null(uv_out)) acc$u[[2L]] <- acc$u[[2L]] - n_out * uv_out
  }
  acc
}

#' @keywords internal
#' @noRd
.ate_from_acc <- function(acc, G, cluster_of_group = NULL) {
  none <- list(ate = NA_real_, se = NA_real_)
  if (is.null(acc)) return(none)
  keep <- acc$n > 0 & is.finite(acc$den) & abs(acc$den) > 1e-12 * acc$mag
  if (!any(keep)) return(none)
  den <- sum(acc$den[keep])
  if (!is.finite(den) || den == 0) return(none)
  se <- if (is.null(acc$u)) NA_real_ else
    .se_from_u(Reduce(`+`, acc$u[keep]) / den, G, cluster_of_group)
  list(ate = sum(acc$num[keep]) / den, se = se)
}


# -------- same_switchers pre-pass --------

#' Compute the per-group still_switcher_XX indicator
#'
#' Mirrors did_multiplegt_dyn_core.R:139-199 (the same_switchers branch).
#' For each event-time q in 1..effects, checks that the switcher at row
#' (t = F_g + q - 1) has positive control mass in its (time, d_sq)
#' cohort AND a valid long-difference diff_y_q. A unit qualifies as a
#' still_switcher iff:
#'   (a) F_g + effects - 1 <= T_g (enough post-treatment data), AND
#'   (b) ALL `effects` event-time checks pass.
#'
#' Writes `still_switcher_XX` (integer 0/1) onto `prepped` in place.
#'
#' Compute the per-group still_switcher_pl_XX indicator (placebo-side)
#'
#' Mirrors did_multiplegt_dyn_core.R:177-215 (the same_switchers_pl
#' branch). For each placebo horizon q in 1..placebo, checks that the
#' switcher at row (t = F_g - 1 - q) has positive control mass in its
#' (time, d_sq) cohort AND a valid pre-period diff_y (computed as
#' outcome - lead(outcome, q), which equals Y_{t} - Y_{t+q}, so at
#' t = F_g - 1 - q this is Y_{F_g - 1 - q} - Y_{F_g - 1}, the negative
#' of the standard placebo diff).
#'
#' Writes `still_switcher_pl_XX` (integer 0/1) onto `prepped` in place.
#'
#' @keywords internal
#' @noRd
.compute_still_switcher_pl <- function(prepped, placebo,
                                         only_never_switchers = FALSE) {
  d <- prepped
  T_max_XX <- max(d$time_XX)
  cohort_cols <- c("time_XX", "d_sq_XX")
  if ("trends_np_XX" %in% names(d)) cohort_cols <- c(cohort_cols, "trends_np_XX")

  d[, N_g_control_check_pl_XX := 0L]
  for (q in seq_len(placebo)) {
    d[, diff_y_last_pl_XX := outcome_XX -
        data.table::shift(outcome_XX, n = q, type = "lead"),
      by = group_XX]
    d[, never_change_d_last_pl_XX := as.integer(
          !is.na(diff_y_last_pl_XX) & F_g_XX > time_XX)]
    if (isTRUE(only_never_switchers)) {
      d[F_g_XX > time_XX & F_g_XX < (T_max_XX + 1L) & !is.na(diff_y_last_pl_XX),
        never_change_d_last_pl_XX := 0L]
    }
    d[is.na(never_change_d_last_pl_XX), never_change_d_last_pl_XX := 0L]
    d[, N_gt_control_last_pl_XX := sum(never_change_d_last_pl_XX * N_gt_XX,
                                         na.rm = TRUE),
      by = cohort_cols]
    # Per-group: the value at the row where t == F_g - 1 - q (NA elsewhere).
    d[, N_g_control_last_m_pl_XX := mean(
          ifelse(time_XX == (F_g_XX - 1L - q),
                  N_gt_control_last_pl_XX, NA_real_),
          na.rm = TRUE),
      by = group_XX]
    d[, diff_y_relev_pl_XX := mean(
          ifelse(time_XX == (F_g_XX - 1L - q),
                  diff_y_last_pl_XX, NA_real_),
          na.rm = TRUE),
      by = group_XX]
    d[, N_g_control_check_pl_XX := N_g_control_check_pl_XX + as.integer(
          !is.na(N_g_control_last_m_pl_XX) & N_g_control_last_m_pl_XX > 0 &
          !is.na(diff_y_relev_pl_XX))]
  }
  d[, still_switcher_pl_XX := as.integer(
        N_g_control_check_pl_XX == placebo)]
  d[, c("N_g_control_check_pl_XX", "diff_y_last_pl_XX",
        "never_change_d_last_pl_XX", "N_gt_control_last_pl_XX",
        "N_g_control_last_m_pl_XX", "diff_y_relev_pl_XX") := NULL]
  invisible(d)
}


#' @keywords internal
#' @noRd
.compute_still_switcher <- function(prepped, effects, only_never_switchers = FALSE) {
  d <- prepped
  T_max_XX <- max(d$time_XX)
  cohort_cols <- c("time_XX", "d_sq_XX")
  if ("trends_np_XX" %in% names(d)) cohort_cols <- c(cohort_cols, "trends_np_XX")

  d[, N_g_control_check_XX := 0L]
  for (q in seq_len(effects)) {
    d[, diff_y_last_XX := outcome_XX -
        data.table::shift(outcome_XX, n = q, type = "lag"),
      by = group_XX]
    d[, never_change_d_last_XX := as.integer(
          !is.na(diff_y_last_XX) & F_g_XX > time_XX)]
    if (isTRUE(only_never_switchers)) {
      d[F_g_XX > time_XX & F_g_XX < (T_max_XX + 1L) & !is.na(diff_y_last_XX),
        never_change_d_last_XX := 0L]
    }
    d[is.na(never_change_d_last_XX), never_change_d_last_XX := 0L]
    d[, N_gt_control_last_XX := sum(never_change_d_last_XX * N_gt_XX,
                                     na.rm = TRUE),
      by = cohort_cols]
    # Per-group: the value at the row where t == F_g + q - 1 (NA elsewhere).
    d[, N_g_control_last_m_XX := mean(
          ifelse(time_XX == (F_g_XX + q - 1L), N_gt_control_last_XX, NA_real_),
          na.rm = TRUE),
      by = group_XX]
    d[, diff_y_relev_XX := mean(
          ifelse(time_XX == (F_g_XX + q - 1L), diff_y_last_XX, NA_real_),
          na.rm = TRUE),
      by = group_XX]
    # Increment the per-group check counter.
    d[, N_g_control_check_XX := N_g_control_check_XX + as.integer(
          !is.na(N_g_control_last_m_XX) & N_g_control_last_m_XX > 0 &
          !is.na(diff_y_relev_XX))]
  }
  d[, still_switcher_XX := as.integer(
        (F_g_XX + effects - 1L) <= T_g_XX &
        N_g_control_check_XX == effects)]
  # Clean up scratch.
  d[, c("N_g_control_check_XX", "diff_y_last_XX",
        "never_change_d_last_XX", "N_gt_control_last_XX",
        "N_g_control_last_m_XX", "diff_y_relev_XX") := NULL]
  invisible(d)
}


# -------- placebos (mirrors effects with diff_y_pl_k = Y_{t-2k} - Y_{t-k}) --------

#' Compute the per-event-time placebo for one switcher direction
#'
#' Placebo horizon `k` uses the same switcher mask as effect horizon
#' `k` (units at `t = F_g + k - 1`) but replaces `diff_y_k` with the
#' "pre-treatment mirror" `diff_y_pl_k = Y_{t-2k} - Y_{t-k}`. For a
#' switcher this is `Y_{F_g - k - 1} - Y_{F_g - 1}`: the difference
#' between two pre-treatment outcomes spanning the same `k`-period
#' gap that the effect difference spans on the post-treatment side.
#'
#' Reference: did_multiplegt_dyn_core.R:576-891.
#'
#' @keywords internal
#' @noRd
.core_one_placebo <- function(d_in, k, direction = 1L, prefit = NULL,
                               only_never_switchers = FALSE,
                               normalized = FALSE,
                               want_se = FALSE,
                               cluster_col = NULL,
                               skip_prep = FALSE) {
  k <- as.integer(k)
  stopifnot(k >= 1L)
  # Same in-place mutation pattern as .core_one_event_time — see notes there.
  d <- d_in
  G <- length(unique(d$group_XX))
  T_max_XX <- max(d$time_XX)

  cohort_cols <- c("time_XX", "d_sq_XX")
  if ("trends_np_XX" %in% names(d)) cohort_cols <- c(cohort_cols, "trends_np_XX")

  if (!isTRUE(skip_prep)) {
    # Placebo difference: Y_{t-2k} - Y_{t-k}. Reference line 624.
    d[, diff_y_pl_k_XX := data.table::shift(outcome_XX, 2L * k, type = "lag") -
                          data.table::shift(outcome_XX, k, type = "lag"),
      by = group_XX]

    # Apply controls adjustment to the placebo difference, analogous to
    # the effects path. Reference: did_multiplegt_dyn_core.R:681-683.
    if (!is.null(prefit) && length(prefit$controls) > 0L) {
      for (l in prefit$dsq_levels) {
        key <- as.character(l)
        theta_l <- prefit$theta[[key]]
        if (is.null(theta_l) || all(theta_l == 0)) next
        mask <- d$d_sq_XX == l
        adj <- rep(0, nrow(d))
        for (c in seq_along(prefit$controls)) {
          cname <- prefit$controls[c]
          d[, ".__diff_X_pl_k_XX" :=
              data.table::shift(get(cname), 2L * k, type = "lag") -
              data.table::shift(get(cname), k, type = "lag"),
            by = group_XX]
          dx <- d$.__diff_X_pl_k_XX
          adj <- adj + theta_l[c] * ifelse(is.na(dx), 0, dx)
        }
        d[mask, diff_y_pl_k_XX := diff_y_pl_k_XX - adj[mask]]
        d[, ".__diff_X_pl_k_XX" := NULL]
      }
    }

    # Controls first (needed to gate the switcher mask).
    d[, never_change_k_pl_XX := as.integer(time_XX < F_g_XX &
                                            N_gt_XX > 0 &
                                            !is.na(diff_y_pl_k_XX))]
    d[is.na(never_change_k_pl_XX), never_change_k_pl_XX := 0L]
    if (isTRUE(only_never_switchers)) {
      d[F_g_XX < T_max_XX + 1L, never_change_k_pl_XX := 0L]
    }

    # Per-cohort control mass (in-place; see core_one_event_time).
    d[, N_t_control_pl := sum(N_gt_XX * never_change_k_pl_XX),
      by = cohort_cols]
  }

  # Switcher-cell indicator: same time/direction/horizon mask as the
  # effect at k, plus a valid placebo diff and concurrent controls in
  # the same (time, d_sq) cohort.
  d[, dist_k_pl_XX := as.integer(
        time_XX == (F_g_XX + k - 1L) &
        k <= L_g_XX &
        !is.na(S_g_XX) & S_g_XX == direction &
        !is.na(diff_y_pl_k_XX) &
        N_gt_XX > 0 &
        !is.na(N_t_control_pl) & N_t_control_pl > 0
      )]
  d[is.na(dist_k_pl_XX), dist_k_pl_XX := 0L]
  # same_switchers gate: the reference builds the placebo distribution FROM the
  # same_switchers-restricted EFFECT distance -- did_multiplegt_dyn_core.R
  # L399-435 define dist_to_switch_pl from distance_to_switch_i, which is gated
  # by still_switcher_i = (F_g-1+effects <= T_g) & qualifies-at-all-effect-
  # horizons. So under same_switchers the placebo must use ONLY switchers that
  # qualify at every EFFECT horizon, exactly like the effects. still_switcher_XX
  # is present on `prepped` iff same_switchers is on (set by .compute_effects,
  # removed otherwise), so this gate is a no-op when same_switchers is off.
  # (Previously the placebo ignored this, using more switchers than the
  # reference -> larger placebo N and a biased placebo estimate.)
  if ("still_switcher_XX" %in% names(d)) {
    d[still_switcher_XX != 1L, dist_k_pl_XX := 0L]
  }
  # same_switchers_pl gate: additionally restrict to switchers that qualify at
  # EVERY placebo horizon q in 1..placebo. Reference: core.R:333-390.
  if ("still_switcher_pl_XX" %in% names(d)) {
    d[still_switcher_pl_XX != 1L, dist_k_pl_XX := 0L]
  }

  d[, N_t_switch_pl := sum(N_gt_XX * dist_k_pl_XX),
    by = cohort_cols]

  N_inc <- sum(d$N_gt_XX * d$dist_k_pl_XX, na.rm = TRUE)
  # Output-only reported switcher counts (see .core_one_event_time).
  N_sw_unw <- sum(d$dist_k_pl_XX, na.rm = TRUE) +            # -> Switchers
    .zero_weight_switchers(d, k, direction, d$diff_y_pl_k_XX, d$N_t_control_pl,
                           placebo = TRUE)
  N_sw_w   <- sum(d$N_gt_XX * d$dist_k_pl_XX, na.rm = TRUE)  # -> Switchers.w
  if (N_inc == 0) {
    return(list(att = NA_real_, N_inc = 0L,
                N_sw_unw = 0L, N_sw_w = 0, N_eff = 0L, N_eff_w = 0,
                U_g = numeric(G), u_var = numeric(G)))
  }

  d[, ratio_pl_XX := ifelse(N_t_control_pl > 0,
                             N_t_switch_pl / N_t_control_pl, 0)]
  d[, kernel_pl_XX := (G / N_inc) *
                      as.integer(time_XX >= (k + 1L) & time_XX <= T_g_XX) *
                      N_gt_XX *
                      (dist_k_pl_XX - ratio_pl_XX * never_change_k_pl_XX) *
                      diff_y_pl_k_XX]
  d[is.na(kernel_pl_XX), kernel_pl_XX := 0]

  U_g <- d[, list(U_g = sum(kernel_pl_XX)), by = group_XX]
  att <- sum(U_g$U_g) / G

  # Contribution mask (0/1) -> report unweighted count and weighted sum
  # without per-cell rounding (see .core_one_event_time).
  d[, contrib_pl_mask_XX := as.integer(time_XX >= (k + 1L) & time_XX <= T_g_XX) *
        as.integer((dist_k_pl_XX == 1L) |
         (never_change_k_pl_XX == 1L & !is.na(N_t_switch_pl) & N_t_switch_pl > 0))]
  d[is.na(contrib_pl_mask_XX), contrib_pl_mask_XX := 0L]
  N_eff   <- sum(d$contrib_pl_mask_XX, na.rm = TRUE)              # -> N (unweighted obs)
  N_eff_w <- sum(d$N_gt_XX * d$contrib_pl_mask_XX, na.rm = TRUE)  # -> N.w (weighted obs)
  # The cells that count, so the two directions can be combined cell by cell.
  pl_cells <- d[contrib_pl_mask_XX == 1L, list(group_XX, time_XX, N_gt_XX)]

  # delta_norm for placebos. Same formula as effects (reference: did_multiplegt_dyn_core.R
  # lines 1234-1260; main.R:1238-1242 does the corresponding division).
  delta_norm <- if (isTRUE(normalized)) {
    has_orig <- all(c("treatment_XX_orig", "d_sq_XX_orig") %in% names(d))
    t_col <- if (has_orig) "treatment_XX_orig" else "treatment_XX"
    b_col <- if (has_orig) "d_sq_XX_orig"      else "d_sq_XX"
    d[, sum_temp_pl_XX := ifelse(
          time_XX >= F_g_XX &
          time_XX <= (F_g_XX - 1L + k) &
          !is.na(S_g_XX) & S_g_XX == direction,
          get(t_col) - get(b_col), NA_real_)]
    d[, sum_treat_until_pl_XX := sum(sum_temp_pl_XX, na.rm = TRUE),
      by = group_XX]
    sign_dir <- if (direction == 1L) 1 else -1
    d[, delta_cum_pl_XX := ifelse(
          dist_k_pl_XX == 1L,
          (N_gt_XX / N_inc) * sign_dir * sum_treat_until_pl_XX,
          NA_real_)]
    val <- sum(d$delta_cum_pl_XX, na.rm = TRUE)
    d[, c("sum_temp_pl_XX", "sum_treat_until_pl_XX", "delta_cum_pl_XX") := NULL]
    val
  } else NA_real_

  # Analytic-SE influence contribution for this placebo horizon. Same
  # kernel as the placebo estimate with diff_y replaced by its
  # within-cell residual (R/analytic_se.R).
  u_var <- if (isTRUE(want_se)) {
    .se_u_g_var(d, k, G, N_inc, cohort_cols, cluster_col,
                 cols = .se_cols("placebo"))
  } else NULL
  if (!is.null(u_var) && length(prefit$se)) {
    u_var <- u_var - .controls_part2(d, prefit$se, prefit$controls, k, G,
                                     N_inc, "dist_k_pl_XX", "ratio_pl_XX",
                                     "never_change_k_pl_XX", placebo = TRUE)
  }

  list(att = att,
       N_inc = N_inc,              # EXACT weighted switcher mass (Neyman pooling + ATE weight); never truncate
       N_sw_unw = N_sw_unw,        # unweighted switchers -> Switchers col
       N_sw_w   = N_sw_w,          # weighted   switchers -> Switchers.w col
       N_eff    = N_eff,           # unweighted obs       -> N col
       N_eff_w  = N_eff_w,         # weighted   obs       -> N.w col
       U_g = U_g$U_g,
       u_var = u_var,
       delta_norm = delta_norm,
       cells = pl_cells)
}


# Cells counted for a placebo: those that contribute in either direction.
# Returns c(unweighted count, weighted count).
#' @keywords internal
#' @noRd
.placebo_cell_count <- function(a, b) {
  x <- data.table::rbindlist(list(a, b))
  if (!nrow(x)) return(c(0, 0))
  x <- unique(x, by = c("group_XX", "time_XX"))
  c(nrow(x), sum(x$N_gt_XX, na.rm = TRUE))
}


#' Compute per-event-time placebos for k = 1..placebo, both directions
#' @keywords internal
#' @noRd
.compute_placebos <- function(prepped, placebo, switchers = "", prefit = NULL,
                               only_never_switchers = FALSE,
                               normalized = FALSE,
                               same_switchers_pl = FALSE,
                               want_se = FALSE,
                               cluster_col = NULL) {
  if (placebo == 0L) return(list(placebos = numeric(0), n_inc = integer(0),
                                  n_eff = integer(0),
                                  n_eff_w = numeric(0), n_sw_unw = integer(0),
                                  n_sw_w = numeric(0),
                                  delta_D = numeric(0),
                                  se = numeric(0), u_mat = NULL))
  G_all <- length(unique(prepped$group_XX))
  cog <- if (!is.null(cluster_col) && nzchar(cluster_col) &&
               cluster_col %in% names(prepped)) {
    .group_clusters(prepped, cluster_col)
  } else NULL
  u_mat <- if (isTRUE(want_se)) matrix(0, nrow = G_all, ncol = placebo) else NULL
  se_vec <- rep(NA_real_, placebo)
  # same_switchers_pl: only switchers who have valid pre-period diff_y at
  # every placebo horizon q in 1..placebo contribute. Reference:
  # did_multiplegt_dyn_core.R:177-215.
  if (isTRUE(same_switchers_pl)) {
    .compute_still_switcher_pl(prepped, placebo, only_never_switchers)
  } else if ("still_switcher_pl_XX" %in% names(prepped)) {
    prepped[, still_switcher_pl_XX := NULL]
  }
  out <- numeric(placebo)
  n_inc <- numeric(placebo)        # EXACT weighted mass (pooling/ATE); fractional when weighted
  n_eff <- integer(placebo)        # unweighted obs -> N
  n_eff_w  <- numeric(placebo)     # weighted obs -> N.w
  n_sw_unw <- integer(placebo)     # unweighted switchers -> Switchers
  n_sw_w   <- numeric(placebo)     # weighted switchers -> Switchers.w
  delta_D <- numeric(placebo)
  both_dirs <- (switchers == "")
  for (k in seq_len(placebo)) {
    res_in  <- if (switchers != "out") .core_one_placebo(prepped, k = k, direction = 1L, prefit = prefit, only_never_switchers = only_never_switchers, normalized = normalized, want_se = want_se, cluster_col = cluster_col)
               else list(att = NA_real_, N_inc = 0L, N_eff = 0L, delta_norm = NA_real_)
    res_out <- if (switchers != "in")  .core_one_placebo(prepped, k = k, direction = 0L, prefit = prefit, only_never_switchers = only_never_switchers, normalized = normalized, want_se = want_se, cluster_col = cluster_col, skip_prep = both_dirs)
               else list(att = NA_real_, N_inc = 0L, N_eff = 0L, delta_norm = NA_real_)
    n_in  <- res_in$N_inc
    n_out <- res_out$N_inc
    if (n_in + n_out == 0L) {
      out[k]   <- NA_real_
      n_inc[k] <- 0L
      n_eff[k] <- 0L
      n_eff_w[k]  <- 0
      n_sw_unw[k] <- 0L
      n_sw_w[k]   <- 0
      delta_D[k] <- NA_real_
      next
    }
    # Sign-flip convention for the out direction (see .compute_effects).
    att_in       <- if (n_in  > 0L)  res_in$att  else 0
    att_out_pool <- if (n_out > 0L) -res_out$att else 0
    w_in <- n_in / (n_in + n_out)
    out[k]   <- w_in * att_in + (1 - w_in) * att_out_pool
    n_inc[k] <- n_in + n_out
    # Reported placebo N: a cell counts if it contributes in either
    # direction, as in DIDmultiplegtDYN since its fix of 18 Dec 2026 (2.4.2)
    # (max_horizontal of the two directions' counts, which is what Stata
    # reports). 2.4.1 on CRAN takes the in-direction count only (coalesce).
    # Switchers / Switchers.w sum BOTH directions.
    pl_n <- .placebo_cell_count(res_in$cells, res_out$cells)
    n_eff[k]    <- pl_n[[1L]]
    n_eff_w[k]  <- pl_n[[2L]]
    n_sw_unw[k] <- (res_in$N_sw_unw %||% 0L) + (res_out$N_sw_unw %||% 0L)
    n_sw_w[k]   <- (res_in$N_sw_w   %||% 0)  + (res_out$N_sw_w   %||% 0)
    if (isTRUE(normalized)) {
      dn_in  <- if (n_in  > 0L) res_in$delta_norm  else NA_real_
      dn_out <- if (n_out > 0L) res_out$delta_norm else NA_real_
      delta_k <- if (n_in == 0L) dn_out
                 else if (n_out == 0L) dn_in
                 else w_in * dn_in + (1 - w_in) * dn_out
      delta_D[k] <- delta_k
      if (!is.na(delta_k) && delta_k != 0) {
        out[k] <- out[k] / delta_k
      } else {
        out[k] <- NA_real_
      }
    }
    # Analytic SE, pooled exactly as the effects are, with the
    # out-direction negated (did_multiplegt_main.R:837, :1071-1075).
    if (isTRUE(want_se)) {
      uv_in  <- if (n_in  > 0L) res_in$u_var  else NULL
      uv_out <- if (n_out > 0L) res_out$u_var else NULL
      ucol <- numeric(G_all)
      if (!is.null(uv_in))  ucol <- ucol + w_in * uv_in
      if (!is.null(uv_out)) ucol <- ucol - (1 - w_in) * uv_out
      u_mat[, k] <- ucol
      se_k <- .se_from_u(ucol, G_all, cog)
      if (isTRUE(normalized)) {
        dk <- delta_D[k]
        se_k <- if (!is.na(dk) && dk != 0) se_k / dk else NA_real_
      }
      se_vec[k] <- se_k
    }
  }
  list(placebos = out, se = se_vec, u_mat = u_mat,
       u_scale = if (isTRUE(normalized)) delta_D else rep(1, placebo),
       n_inc = n_inc, n_eff = n_eff,
       n_eff_w = n_eff_w, n_sw_unw = n_sw_unw, n_sw_w = n_sw_w,
       delta_D = delta_D)
}


# -------- multi-event-time orchestration --------

#' Compute per-event-time effects for k = 1..effects, both directions
#'
#' Returns a numeric vector of length `effects` where element i is the
#' per-event-time DID_i = sum_g U_Gg_i_global / G,
#' with U_Gg_i_global = w_in * U_Gg_i_in + (1 - w_in) * U_Gg_i_out
#' and w_in the Neyman weight (relative incidence count for direction "in").
#'
#' @keywords internal
#' @noRd
.compute_effects <- function(prepped, effects, switchers = "", prefit = NULL,
                              only_never_switchers = FALSE,
                              same_switchers = FALSE,
                              normalized = FALSE,
                              want_se = FALSE,
                              cluster_col = NULL,
                              less_conservative = FALSE) {
  out <- numeric(effects)
  G_all <- length(unique(prepped$group_XX))
  # One cluster id per group, in the order a by = group_XX reduction
  # returns groups (the panel is sorted by group, so: sorted group order).
  cog <- if (!is.null(cluster_col) && nzchar(cluster_col) &&
               cluster_col %in% names(prepped)) {
    .group_clusters(prepped, cluster_col)
  } else NULL
  # Per-group influence contributions, one column per event-time. Kept
  # (not just reduced to an SE) because the joint nullity test needs the
  # full covariance, which comes from these by polarisation.
  u_mat <- if (isTRUE(want_se)) matrix(0, nrow = G_all, ncol = effects) else NULL
  ate_acc <- .ate_acc(G_all, want_se)
  se_vec <- rep(NA_real_, effects)
  n_inc <- numeric(effects)        # EXACT weighted mass (pooling/ATE); fractional when weighted
  n_eff <- integer(effects)        # unweighted obs -> N
  n_eff_w  <- numeric(effects)     # weighted obs -> N.w
  n_sw_unw <- integer(effects)     # unweighted switchers -> Switchers
  n_sw_w   <- numeric(effects)     # weighted switchers -> Switchers.w
  delta_ate <- numeric(effects)
  delta_D <- numeric(effects)
  # same_switchers gates dist on a per-group "still_switcher" indicator
  # that requires the switcher to qualify at EVERY event-time q in
  # 1..effects (reference: did_multiplegt_dyn_core.R:139-199).
  # Compute it once before the per-k loop and pass via prepped column.
  if (isTRUE(same_switchers)) {
    .compute_still_switcher(prepped, effects, only_never_switchers)
  } else if ("still_switcher_XX" %in% names(prepped)) {
    prepped[, still_switcher_XX := NULL]
  }
  out_raw <- numeric(effects)
  # When both directions are requested at the same k, the prep work
  # (diff_y_k, never_change_k, N_t_control) is direction-independent.
  # We compute it during the first call and pass skip_prep=TRUE on the
  # second to avoid duplicating it. Saves ~15-20% wall time on
  # both-directions runs.
  both_dirs <- (switchers == "")
  for (k in seq_len(effects)) {
    res_in  <- if (switchers != "out") .core_one_event_time(prepped, k = k, direction = 1L, prefit = prefit, only_never_switchers = only_never_switchers, normalized = normalized, want_delta = TRUE, want_se = want_se, cluster_col = cluster_col, less_conservative = less_conservative)
               else list(att = NA_real_, N_inc = 0L, N_eff = 0L, delta_norm = NA_real_)
    res_out <- if (switchers != "in")  .core_one_event_time(prepped, k = k, direction = 0L, prefit = prefit, only_never_switchers = only_never_switchers, normalized = normalized, want_delta = TRUE, want_se = want_se, cluster_col = cluster_col, less_conservative = less_conservative, skip_prep = both_dirs)
               else list(att = NA_real_, N_inc = 0L, N_eff = 0L, delta_norm = NA_real_)
    # Neyman pooling across directions, exactly as the reference does at
    # did_multiplegt_main.R:859-861. SIGN CONVENTION: at line 804 of
    # main, the reference negates the out-direction U_Gg
    # (`U_Gg_i_minus_XX = -U_Gg_i_XX`) so that a "treatment removal"
    # whose Y drops by 0.5 is reported as a +0.5 treatment effect.
    # Hence att_out_for_pooling = -att_out.
    n_in  <- res_in$N_inc
    n_out <- res_out$N_inc
    if (n_in + n_out == 0L) {
      out[k]      <- NA_real_
      out_raw[k]  <- NA_real_
      n_inc[k]    <- 0L
      n_eff[k]    <- 0L
      n_eff_w[k]  <- 0
      n_sw_unw[k] <- 0L
      n_sw_w[k]   <- 0
      delta_D[k]  <- NA_real_
      next
    }
    att_in       <- if (n_in  > 0L)  res_in$att      else 0
    att_out_pool <- if (n_out > 0L) -res_out$att     else 0
    w_in <- n_in / (n_in + n_out)
    out[k]      <- w_in * att_in + (1 - w_in) * att_out_pool
    out_raw[k]  <- out[k]
    n_inc[k]    <- n_in + n_out
    # Reported counts: Effects sum BOTH directions for all 4 columns.
    n_eff[k]    <- (res_in$N_eff    %||% 0L) + (res_out$N_eff    %||% 0L)
    n_eff_w[k]  <- (res_in$N_eff_w  %||% 0)  + (res_out$N_eff_w  %||% 0)
    n_sw_unw[k] <- (res_in$N_sw_unw %||% 0L) + (res_out$N_sw_unw %||% 0L)
    n_sw_w[k]   <- (res_in$N_sw_w   %||% 0)  + (res_out$N_sw_w   %||% 0)
    # Pool delta_norm across directions using the same Neyman weights, then
    # divide DID_k by it (reference: did_multiplegt_main.R:1086-1090 +
    # 1124-1126). Per-direction delta_norm is already a positive magnitude
    # of treatment change (the sign flip is baked into .core_one_event_time
    # via sign_dir), so we pool directly without flipping.
    if (isTRUE(normalized)) {
      dn_in  <- if (n_in  > 0L) res_in$delta_norm  else NA_real_
      dn_out <- if (n_out > 0L) res_out$delta_norm else NA_real_
      delta_k <- if (n_in == 0L) dn_out
                 else if (n_out == 0L) dn_in
                 else w_in * dn_in + (1 - w_in) * dn_out
      delta_D[k] <- delta_k
      if (!is.na(delta_k) && delta_k != 0) {
        out[k] <- out[k] / delta_k
      } else {
        out[k] <- NA_real_
      }
    }
    # Pool the ATE's own denominator (the current-period dose change) with
    # the SAME Neyman weights, so that
    #   n_inc[k] * delta_ate[k] = N_in_k * Delta_in_k + N_out_k * Delta_out_k,
    # which is what Av_tot_eff's denominator sums over k. Built whether or
    # not `normalized` is set -- see .ate_acc.
    da_in  <- if (n_in  > 0L) res_in$delta_ate  else NA_real_
    da_out <- if (n_out > 0L) res_out$delta_ate else NA_real_
    delta_ate[k] <- if (n_in == 0L) da_out
                    else if (n_out == 0L) da_in
                    else w_in * da_in + (1 - w_in) * da_out

    # Analytic SE. The influence vectors pool across directions with the
    # SAME Neyman weights as the estimate, and the out-direction enters
    # negated, exactly as the reference stores it
    # (did_multiplegt_main.R:806, :1011-1014).
    uv_in  <- if (n_in  > 0L) res_in$u_var  else NULL
    uv_out <- if (n_out > 0L) res_out$u_var else NULL
    if (!is.na(out_raw[k]) && !is.na(delta_ate[k])) {
      ate_acc <- .ate_acc_add(ate_acc, n_in, att_in, da_in, uv_in,
                              n_out, att_out_pool, da_out, uv_out)
    }
    if (isTRUE(want_se)) {
      ucol <- numeric(G_all)
      if (!is.null(uv_in))  ucol <- ucol + w_in * uv_in
      if (!is.null(uv_out)) ucol <- ucol - (1 - w_in) * uv_out
      u_mat[, k] <- ucol
      se_k <- .se_from_u(ucol, G_all, cog)
      # `normalized` rescales the estimate, so it rescales its SE too
      # (did_multiplegt_main.R:1054-1056).
      if (isTRUE(normalized)) {
        se_k <- if (!is.na(delta_k) && delta_k != 0) se_k / delta_k else NA_real_
      }
      se_vec[k] <- se_k
    }
  }
  list(effects = out, effects_raw = out_raw,
       n_inc = n_inc, n_eff = n_eff,
       n_eff_w = n_eff_w, n_sw_unw = n_sw_unw, n_sw_w = n_sw_w,
       delta_D = delta_D, delta_ate = delta_ate,
       se = se_vec, u_mat = u_mat, G = G_all, cluster_of_group = cog,
       u_scale = if (isTRUE(normalized)) delta_D else rep(1, effects),
       ate_acc = ate_acc)
}


# -------- trends_lin variant: cumulative FD effects --------

#' Compute trends_lin (linear cohort trends) effects
#'
#' When `trends_lin = TRUE`, the panel has already been first-differenced
#' in `.prep_panel`. The published Effect_k is the CUMULATIVE SUM of
#' per-event-time DIDs from j = 1 to k, computed with `same_switchers = TRUE`
#' (gated on whether the switcher qualifies at every j in 1..k).
#'
#' Reference: did_multiplegt_main.R:831-857 calls
#' `did_multiplegt_dyn_core(..., effects = i, same_switchers = TRUE)`
#' separately for each i in 1..effects. We mirror that by recomputing
#' still_switcher_XX per outer-k and summing U_g across the inner j.
#'
#' @keywords internal
#' @noRd
.compute_effects_trends_lin <- function(prepped, effects, switchers = "",
                                          prefit = NULL,
                                          only_never_switchers = FALSE,
                                          normalized = FALSE,
                                          want_se = FALSE, cluster_col = NULL,
                                          less_conservative = FALSE) {
  out     <- numeric(effects)
  out_raw <- numeric(effects)
  n_inc   <- numeric(effects)      # EXACT weighted mass (pooling/ATE); fractional when weighted
  n_eff   <- integer(effects)        # unweighted obs -> N
  n_eff_w  <- numeric(effects)       # weighted obs -> N.w
  n_sw_unw <- integer(effects)       # unweighted switchers -> Switchers
  n_sw_w   <- numeric(effects)       # weighted switchers -> Switchers.w
  delta_D <- numeric(effects)
  G <- length(unique(prepped$group_XX))
  cog <- if (!is.null(cluster_col) && nzchar(cluster_col) &&
               cluster_col %in% names(prepped)) {
    .group_clusters(prepped, cluster_col)
  } else NULL
  u_mat <- if (isTRUE(want_se)) matrix(0, nrow = G, ncol = effects) else NULL
  se_vec <- rep(NA_real_, effects)

  for (k in seq_len(effects)) {
    # Recompute still_switcher_XX for this outer-k (effects = k).
    if ("still_switcher_XX" %in% names(prepped)) {
      prepped[, still_switcher_XX := NULL]
    }
    .compute_still_switcher(prepped, effects = k,
                             only_never_switchers = only_never_switchers)

    # Per-direction cumulative U_g across j = 1..k.
    res_in  <- if (switchers != "out") .accumulate_u_g(prepped, k_max = k, direction = 1L, prefit = prefit, only_never_switchers = only_never_switchers, normalized = normalized, want_se = want_se, cluster_col = cluster_col, less_conservative = less_conservative)
               else list(att = NA_real_, N_inc = 0L, N_eff = 0L, delta_norm = NA_real_)
    res_out <- if (switchers != "in")  .accumulate_u_g(prepped, k_max = k, direction = 0L, prefit = prefit, only_never_switchers = only_never_switchers, normalized = normalized, want_se = want_se, cluster_col = cluster_col, less_conservative = less_conservative)
               else list(att = NA_real_, N_inc = 0L, N_eff = 0L, delta_norm = NA_real_)

    n_in  <- res_in$N_inc
    n_out <- res_out$N_inc
    if (n_in + n_out == 0L) {
      out[k] <- NA_real_; out_raw[k] <- NA_real_
      n_inc[k] <- 0L; n_eff[k] <- 0L
      n_eff_w[k] <- 0; n_sw_unw[k] <- 0L; n_sw_w[k] <- 0
      delta_D[k] <- NA_real_
      next
    }
    att_in       <- if (n_in  > 0L)  res_in$att      else 0
    att_out_pool <- if (n_out > 0L) -res_out$att     else 0
    w_in <- n_in / (n_in + n_out)
    out[k]      <- w_in * att_in + (1 - w_in) * att_out_pool
    out_raw[k]  <- out[k]
    n_inc[k]    <- n_in + n_out
    # Reported counts: Effects sum BOTH directions for all 4 columns.
    n_eff[k]    <- (res_in$N_eff    %||% 0L) + (res_out$N_eff    %||% 0L)
    n_eff_w[k]  <- (res_in$N_eff_w  %||% 0)  + (res_out$N_eff_w  %||% 0)
    n_sw_unw[k] <- (res_in$N_sw_unw %||% 0L) + (res_out$N_sw_unw %||% 0L)
    n_sw_w[k]   <- (res_in$N_sw_w   %||% 0)  + (res_out$N_sw_w   %||% 0)
    if (isTRUE(normalized)) {
      dn_in  <- if (n_in  > 0L) res_in$delta_norm  else NA_real_
      dn_out <- if (n_out > 0L) res_out$delta_norm else NA_real_
      delta_k <- if (n_in == 0L) dn_out
                 else if (n_out == 0L) dn_in
                 else w_in * dn_in + (1 - w_in) * dn_out
      delta_D[k] <- delta_k
      if (!is.na(delta_k) && delta_k != 0) {
        out[k] <- out[k] / delta_k
      } else {
        out[k] <- NA_real_
      }
    }
    # Analytic SE: the accumulated variance terms pool across directions
    # like the estimate, the out-direction negated.
    if (isTRUE(want_se)) {
      ucol <- numeric(G)
      if (n_in  > 0L && !is.null(res_in$u_var))  ucol <- ucol + w_in * res_in$u_var
      if (n_out > 0L && !is.null(res_out$u_var)) ucol <- ucol - (1 - w_in) * res_out$u_var
      u_mat[, k] <- ucol
      se_k <- .se_from_u(ucol, G, cog)
      if (isTRUE(normalized)) {
        dk <- delta_D[k]
        se_k <- if (!is.na(dk) && dk != 0) se_k / dk else NA_real_
      }
      se_vec[k] <- se_k
    }
  }
  list(effects = out, effects_raw = out_raw,
       n_inc = n_inc, n_eff = n_eff,
       n_eff_w = n_eff_w, n_sw_unw = n_sw_unw, n_sw_w = n_sw_w,
       delta_D = delta_D,
       se = se_vec, u_mat = u_mat, G = G, cluster_of_group = cog,
       u_scale = if (isTRUE(normalized)) delta_D else rep(1, effects))
}


# Placebo equivalent of .compute_effects_trends_lin. Reference:
# did_multiplegt_main.R:882-906 calls
# did_multiplegt_dyn_core(..., effects = i, placebo = i,
#                          same_switchers = TRUE, same_switchers_pl = TRUE)
# separately for each i in 1..placebo. We mirror by recomputing
# still_switcher_XX per outer-k and summing U_g across the inner j.
#' @keywords internal
#' @noRd
.compute_placebos_trends_lin <- function(prepped, placebo, switchers = "",
                                           prefit = NULL,
                                           only_never_switchers = FALSE,
                                           normalized = FALSE,
                                           want_se = FALSE, cluster_col = NULL) {
  if (placebo == 0L) return(list(placebos = numeric(0), n_inc = integer(0),
                                  n_eff = integer(0),
                                  n_eff_w = numeric(0), n_sw_unw = integer(0),
                                  n_sw_w = numeric(0),
                                  delta_D = numeric(0)))
  out     <- numeric(placebo)
  n_inc   <- numeric(placebo)      # EXACT weighted mass (pooling/ATE); fractional when weighted
  n_eff   <- integer(placebo)        # unweighted obs -> N
  n_eff_w  <- numeric(placebo)       # weighted obs -> N.w
  n_sw_unw <- integer(placebo)       # unweighted switchers -> Switchers
  n_sw_w   <- numeric(placebo)       # weighted switchers -> Switchers.w
  delta_D <- numeric(placebo)
  G <- length(unique(prepped$group_XX))
  cog <- if (!is.null(cluster_col) && nzchar(cluster_col) &&
               cluster_col %in% names(prepped)) {
    .group_clusters(prepped, cluster_col)
  } else NULL
  u_mat <- if (isTRUE(want_se)) matrix(0, nrow = G, ncol = placebo) else NULL
  se_vec <- rep(NA_real_, placebo)

  # The last placebo of each direction: one less than without trends_lin, for
  # the direction as a whole. The reference skips a direction beyond its own.
  last <- vapply(c("1" = 1L, "0" = 0L), function(s) {
    v <- prepped$L_g_placebo_XX[prepped$S_g_XX %in% s]
    if (any(!is.na(v))) max(v, na.rm = TRUE) - 1 else 0
  }, numeric(1))

  for (k in seq_len(placebo)) {
    # The reference runs each trends_lin placebo k as its own core call
    # with effects = placebo = k and both same_switchers and
    # same_switchers_pl forced on (did_multiplegt_main.R:889-900), so
    # the placebo switchers must qualify at effect horizons 1..k AND at
    # placebo horizons 1..k.
    if ("still_switcher_XX" %in% names(prepped)) {
      prepped[, still_switcher_XX := NULL]
    }
    .compute_still_switcher(prepped, effects = k,
                             only_never_switchers = only_never_switchers)
    if ("still_switcher_pl_XX" %in% names(prepped)) {
      prepped[, still_switcher_pl_XX := NULL]
    }
    .compute_still_switcher_pl(prepped, placebo = k,
                                only_never_switchers = only_never_switchers)

    res_in  <- if (switchers != "out" && k <= last[["1"]]) .accumulate_u_g_placebo(prepped, k_max = k, direction = 1L, prefit = prefit, only_never_switchers = only_never_switchers, normalized = normalized, want_se = want_se, cluster_col = cluster_col)
               else list(att = NA_real_, N_inc = 0L, N_eff = 0L, delta_norm = NA_real_)
    res_out <- if (switchers != "in" && k <= last[["0"]])  .accumulate_u_g_placebo(prepped, k_max = k, direction = 0L, prefit = prefit, only_never_switchers = only_never_switchers, normalized = normalized, want_se = want_se, cluster_col = cluster_col)
               else list(att = NA_real_, N_inc = 0L, N_eff = 0L, delta_norm = NA_real_)

    n_in  <- res_in$N_inc
    n_out <- res_out$N_inc
    if (n_in + n_out == 0L) {
      out[k] <- NA_real_; n_inc[k] <- 0L; n_eff[k] <- 0L
      n_eff_w[k] <- 0; n_sw_unw[k] <- 0L; n_sw_w[k] <- 0
      delta_D[k] <- NA_real_
      next
    }
    att_in       <- if (n_in  > 0L)  res_in$att      else 0
    att_out_pool <- if (n_out > 0L) -res_out$att     else 0
    w_in <- n_in / (n_in + n_out)
    out[k]   <- w_in * att_in + (1 - w_in) * att_out_pool
    n_inc[k] <- n_in + n_out
    # Reported placebo N: a cell counts if it contributes in either
    # direction, as in DIDmultiplegtDYN since its fix of 18 Dec 2026 (2.4.2)
    # (max_horizontal of the two directions' counts, which is what Stata
    # reports). 2.4.1 on CRAN takes the in-direction count only (coalesce).
    # Switchers / Switchers.w sum BOTH directions.
    pl_n <- .placebo_cell_count(res_in$cells, res_out$cells)
    n_eff[k]    <- pl_n[[1L]]
    n_eff_w[k]  <- pl_n[[2L]]
    n_sw_unw[k] <- (res_in$N_sw_unw %||% 0L) + (res_out$N_sw_unw %||% 0L)
    n_sw_w[k]   <- (res_in$N_sw_w   %||% 0)  + (res_out$N_sw_w   %||% 0)
    if (isTRUE(normalized)) {
      dn_in  <- if (n_in  > 0L) res_in$delta_norm  else NA_real_
      dn_out <- if (n_out > 0L) res_out$delta_norm else NA_real_
      delta_k <- if (n_in == 0L) dn_out
                 else if (n_out == 0L) dn_in
                 else w_in * dn_in + (1 - w_in) * dn_out
      delta_D[k] <- delta_k
      if (!is.na(delta_k) && delta_k != 0) {
        out[k] <- out[k] / delta_k
      } else {
        out[k] <- NA_real_
      }
    }
    # Analytic SE: the accumulated variance terms pool across directions
    # like the estimate, the out-direction negated.
    if (isTRUE(want_se)) {
      ucol <- numeric(G)
      if (n_in  > 0L && !is.null(res_in$u_var))  ucol <- ucol + w_in * res_in$u_var
      if (n_out > 0L && !is.null(res_out$u_var)) ucol <- ucol - (1 - w_in) * res_out$u_var
      u_mat[, k] <- ucol
      se_k <- .se_from_u(ucol, G, cog)
      if (isTRUE(normalized)) {
        dk <- delta_D[k]
        se_k <- if (!is.na(dk) && dk != 0) se_k / dk else NA_real_
      }
      se_vec[k] <- se_k
    }
  }
  list(placebos = out, n_inc = n_inc, n_eff = n_eff,
       n_eff_w = n_eff_w, n_sw_unw = n_sw_unw, n_sw_w = n_sw_w,
       delta_D = delta_D,
       se = se_vec, u_mat = u_mat, G = G, cluster_of_group = cog,
       u_scale = if (isTRUE(normalized)) delta_D else rep(1, placebo))
}


# Compute sum_{j=1..k_max} U_g[j] (placebo variant) for one direction.
#' @keywords internal
#' @noRd
.accumulate_u_g_placebo <- function(prepped, k_max, direction = 1L,
                                      prefit = NULL,
                                      only_never_switchers = FALSE,
                                      normalized = FALSE,
                                      want_se = FALSE, cluster_col = NULL) {
  G <- length(unique(prepped$group_XX))
  cum_U <- numeric(G)
  # Under trends_lin the reference sums the event-time variance terms
  # over j = 1..k exactly as it sums U_g (did_multiplegt_dyn_core.R:
  # 626-641 for effects, 664-693 for placebos).
  cum_var <- numeric(G)
  any_valid <- FALSE
  last_N_inc <- 0L
  last_N_eff <- 0L
  last_N_eff_w  <- 0
  last_N_sw_unw <- 0L
  last_N_sw_w   <- 0
  last_cells    <- NULL
  last_delta_norm <- NA_real_
  for (j in seq_len(k_max)) {
    r <- .core_one_placebo(prepped, k = j, direction = direction,
                             prefit = prefit,
                             only_never_switchers = only_never_switchers,
                             normalized = normalized,
                                want_se = want_se, cluster_col = cluster_col)
    if (r$N_inc > 0L) {
      any_valid <- TRUE
      cum_U <- cum_U + r$U_g
      if (!is.null(r$u_var)) cum_var <- cum_var + r$u_var
    }
    if (j == k_max) {
      last_N_inc <- r$N_inc %||% 0L
      last_N_eff <- r$N_eff %||% 0L
      last_N_eff_w  <- r$N_eff_w  %||% 0
      last_N_sw_unw <- r$N_sw_unw %||% 0L
      last_N_sw_w   <- r$N_sw_w   %||% 0
      last_cells    <- r$cells
      if (isTRUE(normalized)) last_delta_norm <- r$delta_norm
    }
  }
  if (!any_valid) {
    return(list(att = NA_real_, N_inc = 0L, N_eff = 0L,
                 N_eff_w = 0, N_sw_unw = 0L, N_sw_w = 0,
                 delta_norm = NA_real_))
  }
  list(att = sum(cum_U) / G,
       N_inc = last_N_inc,                 # EXACT weighted mass (Neyman pooling); never truncate
       N_eff = as.integer(last_N_eff),
       cells = last_cells,
       N_eff_w  = last_N_eff_w,
       N_sw_unw = last_N_sw_unw,
       N_sw_w   = last_N_sw_w,
       delta_norm = last_delta_norm,
       u_var = if (isTRUE(want_se)) cum_var else NULL)
}


# Compute sum_{j=1..k_max} U_g[j] for one direction, then att = sum(U_g) / G.
# Reused .core_one_event_time for the per-j scoring (it already returns U_g).
#' @keywords internal
#' @noRd
.accumulate_u_g <- function(prepped, k_max, direction = 1L, prefit = NULL,
                              only_never_switchers = FALSE,
                              normalized = FALSE,
                              want_se = FALSE, cluster_col = NULL,
                              less_conservative = FALSE) {
  G <- length(unique(prepped$group_XX))
  cum_U <- numeric(G)
  # Under trends_lin the reference sums the event-time variance terms
  # over j = 1..k exactly as it sums U_g (did_multiplegt_dyn_core.R:
  # 626-641 for effects, 664-693 for placebos).
  cum_var <- numeric(G)
  any_valid <- FALSE
  # Reported counts: the reference publishes N_k = count of switcher
  # cells at event-time k (with same_switchers gated on effects=k), so
  # we use the LAST j's count rather than the sum across j. Same logic
  # for delta_norm under normalized=TRUE (reference: main.R:870-874
  # uses delta_norm_i_XX = delta_norm at j=i, not the sum across j).
  last_N_inc <- 0L
  last_N_eff <- 0L
  last_N_eff_w  <- 0
  last_N_sw_unw <- 0L
  last_N_sw_w   <- 0
  last_delta_norm <- NA_real_
  for (j in seq_len(k_max)) {
    r <- .core_one_event_time(prepped, k = j, direction = direction,
                                prefit = prefit,
                                only_never_switchers = only_never_switchers,
                                normalized = normalized,
                                want_se = want_se, cluster_col = cluster_col,
                                less_conservative = less_conservative)
    if (r$N_inc > 0L) {
      any_valid <- TRUE
      cum_U <- cum_U + r$U_g
      if (!is.null(r$u_var)) cum_var <- cum_var + r$u_var
    }
    if (j == k_max) {
      last_N_inc <- r$N_inc %||% 0L
      last_N_eff <- r$N_eff %||% 0L
      last_N_eff_w  <- r$N_eff_w  %||% 0
      last_N_sw_unw <- r$N_sw_unw %||% 0L
      last_N_sw_w   <- r$N_sw_w   %||% 0
      if (isTRUE(normalized)) last_delta_norm <- r$delta_norm
    }
  }
  if (!any_valid) {
    return(list(att = NA_real_, N_inc = 0L, N_eff = 0L,
                 N_eff_w = 0, N_sw_unw = 0L, N_sw_w = 0,
                 delta_norm = NA_real_))
  }
  list(att = sum(cum_U) / G,
       N_inc = last_N_inc,                 # EXACT weighted mass (Neyman pooling); never truncate
       N_eff = as.integer(last_N_eff),
       N_eff_w  = last_N_eff_w,
       N_sw_unw = last_N_sw_unw,
       N_sw_w   = last_N_sw_w,
       delta_norm = last_delta_norm,
       u_var = if (isTRUE(want_se)) cum_var else NULL)
}


# -------- backend hook: wire the r-port into the backend dispatcher --------

#' Compute the clamped horizons the reference would use
#'
#' Matches did_multiplegt_main.R:526-557 (switchers == "" branch with
#' no trends_lin). Returns the actually-feasible (`l_eff`, `l_pl`)
#' subject to:
#'   l_eff <= effects
#'   l_pl  <= placebo
#'   l_pl  <= effects        (definitional: placebos at k > effects are not
#'                            comparable to any computed effect)
#'   l_eff <= max(L_u, L_a)  (data-availability for the dist mask)
#'   l_pl  <= max(L_placebo_u, L_placebo_a)
#'
#' @keywords internal
#' @noRd
.clamp_horizons <- function(prepped, effects, placebo, switchers = "",
                            trends_lin = FALSE, exclude_groups = NULL) {
  # One row per group for the group-level quantities. `exclude_groups`:
  # groups the reference has taken out of its panel by this point (see
  # .controls_dropped_groups).
  g <- unique(prepped[, list(group_XX, S_g_XX, F_g_XX, L_g_XX, L_g_placebo_XX)])
  if (length(exclude_groups)) g <- g[!g$group_XX %in% exclude_groups]
  is_in  <- !is.na(g$S_g_XX) & g$S_g_XX == 1L
  is_out <- !is.na(g$S_g_XX) & g$S_g_XX == 0L
  .mx <- function(v) {
    v <- v[!is.na(v)]
    if (length(v)) max(v) else NA_real_
  }

  # did_multiplegt_main.R:565-610. A direction with no switchers has
  # L = 0, and its placebo horizon stays NA.
  L_u <- L_a <- Lp_u <- Lp_a <- NA_real_
  if (switchers %in% c("", "in")) {
    L_u <- if (any(is_in)) .mx(g$L_g_XX[is_in]) else 0
    if (is.na(L_u) || is.infinite(L_u)) L_u <- 0
    if (placebo != 0L && any(is_in)) {
      Lp_u <- .mx(g$L_g_placebo_XX[is_in])
      Lp_u <- if (is.na(Lp_u) || Lp_u < 0) 0 else Lp_u
      if (isTRUE(trends_lin)) Lp_u <- Lp_u - 1
    }
  }
  if (switchers %in% c("", "out")) {
    L_a <- if (any(is_out)) .mx(g$L_g_XX[is_out]) else 0
    if (is.na(L_a) || is.infinite(L_a)) L_a <- 0
    if (placebo != 0L && any(is_out)) {
      Lp_a <- .mx(g$L_g_placebo_XX[is_out])
      Lp_a <- if (is.na(Lp_a) || Lp_a < 0) 0 else Lp_a
      if (isTRUE(trends_lin)) Lp_a <- Lp_a - 1
    }
  }
  none <- switch(switchers,
                 "in"  = is.na(L_u) || L_u == 0,
                 "out" = is.na(L_a) || L_a == 0,
                 (is.na(L_u) || L_u == 0) && (is.na(L_a) || L_a == 0))

  # did_multiplegt_main.R:617-648: the reported horizons.
  .mn <- function(...) suppressWarnings(min(..., na.rm = TRUE))
  .mxr <- function(...) suppressWarnings(max(..., na.rm = TRUE))
  l_eff <- 0; l_pl <- 0
  if (!none) {
    if (switchers == "") {
      l_eff <- min(.mxr(L_a, L_u), effects)
      if (placebo != 0L) l_pl <- min(.mn(.mxr(Lp_a, Lp_u), placebo), effects)
    } else if (switchers == "in") {
      l_eff <- .mn(effects, L_u)
      if (placebo != 0L) l_pl <- min(.mn(placebo, Lp_u), effects)
    } else {
      l_eff <- .mn(effects, L_a)
      if (placebo != 0L) l_pl <- min(.mn(placebo, Lp_a), effects)
    }
  }
  if (!is.finite(l_pl) || l_pl < 0) l_pl <- 0

  # What DIDmultiplegtDYN says about the horizons it settles on
  # (did_multiplegt_main.R:651-664), in its own words.
  notes <- character(0)
  if (!none) {
    if (l_eff < effects) {
      notes <- c(notes, sprintf(paste0(
        "The number of effects requested is too large. The number of ",
        "effects which can be estimated is at most %.0f. The command will ",
        "therefore try to estimante %.0f effect(s)"), l_eff, l_eff))
    }
    if (placebo != 0L) {
      if (l_pl < placebo && effects >= placebo) {
        notes <- c(notes, sprintf(paste0(
          "The number of placebos which can be estimated is at most %.0f.",
          "The command will therefore try to estimate %.0f placebo(s)."),
          l_pl, l_pl))
      }
      if (effects < placebo) {
        notes <- c(notes, sprintf(paste0(
          "The number of placebo requested cannot be larger than the number ",
          "of effects requested. The command cannot compute more than %.0f ",
          "placebo(s)."), l_pl))
      }
    }
  }

  # max_pl / max_pl_gap (did_multiplegt_main.R:666-690): the longest
  # pre-period any switcher has, with and without the effect window.
  .dir_max <- function(sel) {
    if (!any(sel)) return(c(0, 0))
    a <- .mx(g$F_g_XX[sel] - 2)
    b <- .mx(g$F_g_XX[sel] - 2 - g$L_g_XX[sel])
    c(if (is.na(a)) 0 else a, if (is.na(b)) 0 else b)
  }
  mu <- if (switchers %in% c("", "in"))  .dir_max(is_in)  else c(0, 0)
  ma <- if (switchers %in% c("", "out")) .dir_max(is_out) else c(0, 0)

  list(l_eff = as.integer(l_eff), l_pl = as.integer(l_pl),
       none_estimable = none, notes = notes,
       max_pl = max(mu[1], ma[1]), max_pl_gap = max(mu[2], ma[2]))
}


# normalized_weights (did_multiplegt_dyn_normweights.R): the weight that
# normalized effect l puts on the effect of the k-th treatment lag, for
# k = 0..l-1, with a Total row. Numeric here; formatted in .aggregate.
.dcdh_norm_weights <- function(prepped, l_eff, delta_D, sw_w,
                               same_switchers = FALSE,
                               only_never_switchers = FALSE) {
  if (l_eff < 1L) return(NULL)
  d <- prepped
  cohort_cols <- c("time_XX", "d_sq_XX")
  if ("trends_np_XX" %in% names(d)) cohort_cols <- c(cohort_cols, "trends_np_XX")
  has_orig <- all(c("treatment_XX_orig", "d_sq_XX_orig") %in% names(d))
  dose <- abs(if (has_orig) d$treatment_XX_orig - d$d_sq_XX_orig
              else d$treatment_XX - d$d_sq_XX)
  T_max <- max(d$time_XX)
  W <- matrix(NA_real_, l_eff, l_eff)
  for (i in seq_len(l_eff)) {
    dy_ok <- !is.na(d$outcome_XX - data.table::shift(d$outcome_XX, i, type = "lag")) &
             d$group_XX == data.table::shift(d$group_XX, i, type = "lag")
    dy_ok[is.na(dy_ok)] <- FALSE
    never <- d$time_XX < d$F_g_XX & d$N_gt_XX > 0 & dy_ok
    if (isTRUE(only_never_switchers)) never[d$F_g_XX < T_max + 1L] <- FALSE
    nctl <- stats::ave(d$N_gt_XX * never, interaction(d[, cohort_cols, with = FALSE], drop = TRUE), FUN = sum)
    at_i <- d$time_XX == d$F_g_XX - 1L + i & i <= d$L_g_XX & nctl > 0 & dy_ok
    ngt_i <- stats::ave(ifelse(at_i, d$N_gt_XX, NA_real_), d$group_XX,
                        FUN = function(x) mean(x, na.rm = TRUE))
    for (k in 0:(i - 1L)) {
      dk <- ifelse(d$time_XX == d$F_g_XX - 1L + i - k & d$F_g_XX - 1L + i <= d$T_g_XX,
                   dose, NA_real_)
      if (isTRUE(same_switchers)) dk <- ifelse(d$F_g_XX - 1L + l_eff > d$T_g_XX, 0, dk)
      W[k + 1L, i] <- (sum(dk * ngt_i, na.rm = TRUE) / delta_D[i]) / sw_w[i]
    }
  }
  W
}


# save_sample (did_save_sample.R): per (group, time) of the estimation
# panel, whether the group is a control, a switcher-in or a switcher-out,
# and the event-study horizon a switcher's cell is used for.
.dcdh_sample_tags <- function(prepped, tag) {
  if (is.null(tag)) return(NULL)
  keep <- !is.na(prepped$grp_orig_XX) & !is.na(prepped$time_orig_XX)
  if ("no_wt_XX" %in% names(prepped)) keep <- keep & !prepped$no_wt_XX
  s <- prepped$S_g_XX[keep]
  s <- ifelse(is.na(s), 0, ifelse(s == 0, -1, s))
  data.frame(g = prepped$grp_orig_XX[keep], t = prepped$time_orig_XX[keep],
             did_sample = factor(s, levels = c(0, 1, -1),
                                 labels = c("Control", "Switcher-in", "Switcher-out")),
             did_effect = as.numeric(tag[keep]),
             stringsAsFactors = FALSE)
}


# The design / date_first_switch tables, when asked for (R/design.R).
.dcdh_desc_tables <- function(prepped, args, l_eff) {
  if (is.null(args$design) && is.null(args$date_first_switch)) return(NULL)
  pan <- .dcdh_desc_panel(prepped)
  list(design = if (!is.null(args$design))
                  .dcdh_design(pan, args$design, args$weight, l_eff),
       dfs = if (!is.null(args$date_first_switch))
               .dcdh_dfs(pan, args$date_first_switch, max(prepped$time_XX)))
}


# DIDmultiplegtDYN's error when Design Restriction 1 fails for every
# requested switcher direction (did_multiplegt_main.R:225 and :614).
.dcdh_no_effect_msg <- paste0(
  "No treatment effect can be estimated.\n",
  "  This is because Design Restriction 1 in de Chaisemartin & ",
  "D'Haultfoeuille (2024) is not satisfied in the data, given the options ",
  "requested.\n",
  "  This may be due to the fact that groups' period-one treatment is ",
  "continuous, or takes a large number of values, and you have not ",
  "specified the continuous option.\n",
  "  If so, you can try to specify this option.\n",
  "  If the issue persists even with this option, this means that all ",
  "groups experience their first treatment change at the same date.\n",
  "  In this situation, estimators of de Chaisemartin & D'Haultfoeuille ",
  "(2024) cannot be used.")

# Stop exactly as the reference does when nothing is estimable. Only the
# point estimate stops: a bootstrap resample with no switchers is dropped
# by the aggregator instead.
.dcdh_stop_if_none <- function(h, iter_seed) {
  if (isTRUE(h$none_estimable) && iter_seed == 0L) {
    stop(.dcdh_no_effect_msg, call. = FALSE)
  }
  invisible(NULL)
}


# Counts the per-event-time pass does not produce, computed once on the
# point estimate:
#   - each event-time's N and N.w, counting a row once even when it
#     serves both switching directions;
#   - the ATE row's N and N.w: the observations that enter ANY
#     event-time's estimate (the reference's count_global_XX,
#     did_multiplegt_main.R:1505-1512);
#   - delta_D_avg_total: the average number of periods over which a
#     dose is accumulated (did_multiplegt_main.R:1688-1709).
# The masks are the ones .core_one_event_time builds, so these counts
# agree with the per-event-time N columns by construction.
.dcdh_ate_extras <- function(prepped, l_eff, switchers = "",
                             only_never_switchers = FALSE, trends_lin = FALSE) {
  out <- list(ate_N = NA_real_, ate_N_w = NA_real_,
              delta_D_avg_total = NA_real_,
              n_eff = integer(0), n_eff_w = numeric(0))
  if (l_eff < 1L) return(out)
  d <- prepped[, intersect(c("group_XX", "time_XX", "outcome_XX", "F_g_XX",
                             "T_g_XX", "L_g_XX", "S_g_XX", "N_gt_XX",
                             "d_sq_XX", "treatment_XX", "trends_np_XX",
                             "treatment_XX_orig", "d_sq_XX_orig",
                             "still_switcher_XX"), names(prepped)),
               with = FALSE]
  cohort_cols <- c("time_XX", "d_sq_XX")
  if ("trends_np_XX" %in% names(d)) cohort_cols <- c(cohort_cols, "trends_np_XX")
  has_orig <- all(c("treatment_XX_orig", "d_sq_XX_orig") %in% names(d))
  dose <- if (has_orig) d$treatment_XX_orig - d$d_sq_XX_orig
          else d$treatment_XX - d$d_sq_XX
  T_max <- max(d$time_XX)
  dirs <- switch(switchers, "in" = 1L, "out" = 0L, c(1L, 0L))
  used <- logical(nrow(d))
  tag  <- rep(NA_integer_, nrow(d))
  n_eff <- integer(l_eff); n_eff_w <- numeric(l_eff)
  for (k in seq_len(l_eff)) {
    used_k <- logical(nrow(d))
    if (trends_lin) {   # each event time has its own same_switchers sample
      if ("still_switcher_XX" %in% names(d)) d[, still_switcher_XX := NULL]
      .compute_still_switcher(d, effects = k,
                              only_never_switchers = only_never_switchers)
    }
    dy_ok <- !is.na(d$outcome_XX - data.table::shift(d$outcome_XX, k,
                                                     type = "lag")) &
             d$group_XX == data.table::shift(d$group_XX, k, type = "lag")
    dy_ok[is.na(dy_ok)] <- FALSE
    never <- d$time_XX < d$F_g_XX & d$N_gt_XX > 0 & dy_ok
    if (isTRUE(only_never_switchers)) never[d$F_g_XX < T_max + 1L] <- FALSE
    d[, nev_XX := as.integer(never)]
    d[, N_ctl_XX := sum(N_gt_XX * nev_XX), by = cohort_cols]
    win <- d$time_XX >= (k + 1L) & d$time_XX <= d$T_g_XX
    for (dir in dirs) {
      dist <- d$time_XX == (d$F_g_XX + k - 1L) & k <= d$L_g_XX &
              !is.na(d$S_g_XX) & d$S_g_XX == dir & dy_ok &
              d$N_gt_XX > 0 & d$N_ctl_XX > 0
      if ("still_switcher_XX" %in% names(d)) {
        dist <- dist & d$still_switcher_XX == 1L
      }
      dist[is.na(dist)] <- FALSE
      if (!any(dist)) next
      d[, dist_XX := as.integer(dist)]
      d[, N_sw_XX := sum(N_gt_XX * dist_XX), by = cohort_cols]
      contrib <- win & (dist | (never & d$N_sw_XX > 0))
      contrib[is.na(contrib)] <- FALSE
      used_k <- used_k | contrib
      tag[dist] <- k
    }
    # A control row can serve the in- and the out-switchers of the same
    # (time, baseline) cell; the reference counts it once
    # (count_global_XX is the larger of the two, main.R:1225-1227).
    pos_k <- used_k & d$N_gt_XX > 0
    n_eff[k]   <- sum(pos_k)
    n_eff_w[k] <- sum(d$N_gt_XX[pos_k])
    used <- used | used_k
  }
  out$n_eff <- n_eff
  out$n_eff_w <- n_eff_w
  out$tag <- tag
  d[, c("nev_XX", "N_ctl_XX", intersect(c("dist_XX", "N_sw_XX"), names(d))) := NULL]
  pos <- used & d$N_gt_XX > 0
  out$ate_N   <- sum(pos)
  out$ate_N_w <- sum(d$N_gt_XX[pos])
  # A dose of zero is NA in the reference (main.R:1700), so it drops out
  # of both sums; S_g turns a switch-out's dose positive.
  sw <- !is.na(tag)
  mag <- ifelse(d$S_g_XX[sw] == 1L, dose[sw], -dose[sw])
  mag[mag == 0] <- NA_real_
  M_g <- pmin(l_eff, d$T_g_XX[sw] - d$F_g_XX[sw] + 1)
  num <- sum(mag * (M_g - (tag[sw] - 1L)), na.rm = TRUE)
  den <- sum(mag, na.rm = TRUE)
  out$delta_D_avg_total <- num / den
  out
}


.backend_r_impl <- function() {
  function(df, args, iter_seed) {
    df_use <- if (iter_seed == 0L) df else .cluster_resample(df, args, iter_seed)

    t0 <- Sys.time()
    tl <- isTRUE(args$trends_lin)
    prepped <- .prep_panel(df_use, args$outcome, args$group, args$time, args$treatment,
                           controls = args$controls, weight = args$weight,
                           trends_nonparam = args$trends_nonparam,
                           dont_drop_larger_lower = isTRUE(args$dont_drop_larger_lower),
                           continuous = args$continuous,
                           trends_lin = tl,
                           drop_if_d_miss_before_first_switch =
                             isTRUE(args$drop_if_d_miss_before_first_switch))
    # Auto-include polynomial features (from continuous=) in the FWL
    # control set. Reference: main.R:202-208 + the controls-residualization
    # block — the polynomial baseline becomes additional regressors.
    auto_ctrl <- attr(prepped, "didgpu_auto_controls")
    eff_controls <- unique(c(args$controls, auto_ctrl))
    # Everything below adds columns to `prepped` by reference: the control
    # step about four per control, each event time its scratch columns.
    # Once data.table runs out of pre-allocated column slots, `:=` inside
    # a function adds the column to a copy the caller never sees, and the
    # next step fails with "object 'diff_y_k_XX' not found". `continuous`
    # on a long panel gets there: one period-by-baseline control per
    # period (331 on a 332-week panel). Reserve the room first.
    data.table::setalloccol(prepped, 4L * length(eff_controls) + 1024L)
    prefit <- if (length(eff_controls) > 0L) {
      .prefit_controls(prepped, eff_controls)
    } else NULL
    data.table::setalloccol(prepped, 1024L)
    if (!is.null(prefit) && iter_seed == 0L) {
      prefit$se <- .controls_se_prep(prepped, prefit)
    }
    pre <- if (!is.null(prefit) && iter_seed == 0L) {
      .controls_na_notes(prepped, eff_controls)
    } else list(notes = character(0), error = NULL)
    # The reference stops on a degenerate control regression, after the
    # notes it has already printed.
    if (!is.null(pre$error)) {
      for (n in pre$notes) message(n)
      stop(pre$error, call. = FALSE)
    }
    pre_notes <- pre$notes
    # Auto-clamp to the feasible horizons, matching the reference.
    sw   <- args$switchers %||% ""
    ons  <- isTRUE(args$only_never_switchers)
    # trends_lin forces same_switchers = TRUE (reference: main.R:842).
    ss   <- isTRUE(args$same_switchers) || tl
    sspl <- isTRUE(args$same_switchers_pl)
    nrm  <- isTRUE(args$normalized)
    h <- .clamp_horizons(prepped, args$effects, args$placebo, switchers = sw,
                         trends_lin = tl,
                         exclude_groups = if (!is.null(prefit))
                           .controls_dropped_groups(prepped, eff_controls))
    .dcdh_stop_if_none(h, iter_seed)
    # Analytic SEs on the point estimate. With `controls` (and with
    # `continuous`, which adds polynomial controls of its own) the
    # influence function carries the reference's correction for the
    # estimated control coefficients (.controls_part2).
    want_se <- iter_seed == 0L
    # more_granular_demeaning switches less_conservative_se on, as in the
    # reference (did_multiplegt_dyn.R, before estimation).
    lcse <- isTRUE(args$less_conservative_se) || isTRUE(args$more_granular_demeaning)
    if (tl) {
      ce <- .compute_effects_trends_lin(prepped, h$l_eff, switchers = sw,
                                          prefit = prefit,
                                          only_never_switchers = ons,
                                          normalized = nrm,
                                          want_se = want_se,
                                          cluster_col = args$cluster,
                                          less_conservative = lcse)
      # Placebos under trends_lin: same accumulator pattern as effects,
      # summing per-event-time placebo U_g across j = 1..k. Reference:
      # main.R:882-906.
      cp <- .compute_placebos_trends_lin(prepped, h$l_pl, switchers = sw,
                                          prefit = prefit,
                                          only_never_switchers = ons,
                                          normalized = nrm,
                                          want_se = want_se,
                                          cluster_col = args$cluster)
    } else {
      ce <- .compute_effects(prepped, h$l_eff, switchers = sw, prefit = prefit,
                              only_never_switchers = ons,
                              same_switchers = ss,
                              normalized = nrm,
                              want_se = want_se,
                              cluster_col = args$cluster,
                              less_conservative = lcse)
      cp <- .compute_placebos(prepped, h$l_pl, switchers = sw, prefit = prefit,
                               only_never_switchers = ons,
                               normalized = nrm,
                               want_se = want_se,
                               cluster_col = args$cluster,
                               same_switchers_pl = sspl)
    }
    wall <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

    # ATE (= the reference's Av_tot_eff): the average total effect PER UNIT
    # OF TREATMENT, and its analytic SE; see .ate_acc for the derivation
    # and for why the denominator is sum_k N_k * delta_D_k rather than
    # sum_k N_k. The reference suppresses it under trends_lin (the
    # linear-trends identification doesn't pin down a single cumulative
    # average).
    ate_res <- if (tl) .ate_from_acc(NULL) else
      .ate_from_acc(ce$ate_acc, ce$G, ce$cluster_of_group)
    ate <- ate_res$ate
    se_ate <- if (is.null(ce$u_mat)) NA_real_ else ate_res$se

    # predict_het: post-fit heterogeneity regression. Only run on the
    # point-estimate iter (iter_seed == 0); bootstrap iters skip it to
    # save time (we don't bootstrap the het coefficients separately
    # because the reference's reported SEs are analytical HC1 anyway).
    het_block <- if (!is.null(args$predict_het) && iter_seed == 0L) {
      het_vars    <- unlist(args$predict_het[[1L]])
      het_effects <- as.integer(unlist(args$predict_het[[2L]]))
      # Errors stop the fit, as they do in the reference.
      .compute_predict_het(prepped, het_vars, het_effects,
                            l_eff = h$l_eff, l_pl = h$l_pl,
                            trends_nonparam_col = args$trends_nonparam,
                            ci_level = args$ci_level %||% 95,
                            hc2bm = isTRUE(args$predict_het_hc2bm),
                            cluster_col = args$cluster)
    } else NULL

    norm_w <- if (iter_seed == 0L && nrm && isTRUE(args$normalized_weights) && !tl) {
      .dcdh_norm_weights(prepped, h$l_eff, ce$delta_D, ce$n_sw_w,
                         same_switchers = ss, only_never_switchers = ons)
    } else NULL

    # The reference leaves the whole ATE row empty under trends_lin.
    extras <- if (iter_seed == 0L) {
      .dcdh_ate_extras(prepped, h$l_eff, switchers = sw,
                       only_never_switchers = ons, trends_lin = tl)
    } else NULL
    if (tl && !is.null(extras)) {
      extras[c("ate_N", "ate_N_w", "delta_D_avg_total")] <- list(NULL)
    }

    list(
      effects        = ce$effects,
      ate            = ate,
      placebos       = cp$placebos,
      n_effects      = h$l_eff,
      n_placebos     = h$l_pl,
      horizon_notes  = c(pre_notes, h$notes),
      norm_weights   = norm_w,
      desc_tables    = if (iter_seed == 0L) .dcdh_desc_tables(prepped, args, h$l_eff),
      avg_cumul      = if (iter_seed == 0L && isTRUE(args$avg_time_periods))
                         .dcdh_avg_cumul(prepped, h$l_eff, same_switchers = ss,
                                         switchers = sw, continuous = args$continuous),
      save_sample    = if (isTRUE(args$save_sample)) .dcdh_sample_tags(prepped, extras$tag),
      max_pl         = h$max_pl,
      max_pl_gap     = h$max_pl_gap,
      ate_N          = extras$ate_N,
      ate_N_w        = extras$ate_N_w,
      n_eff_union    = extras$n_eff,
      n_eff_w_union  = extras$n_eff_w,
      delta_D_avg_total = extras$delta_D_avg_total,
      n_inc_effects  = ce$n_inc,
      n_inc_placebos = cp$n_inc,
      se_effects     = ce$se,
      se_placebos    = cp$se,
      se_ate         = se_ate,
      u_mat_effects  = ce$u_mat,
      u_mat_placebos = cp$u_mat,
      u_scale_effects  = ce$u_scale,
      u_scale_placebos = cp$u_scale,
      se_G           = ce$G,
      se_cluster_of_group = ce$cluster_of_group,
      n_eff_effects  = ce$n_eff,
      n_eff_placebos = cp$n_eff,
      # Weighted/unweighted reported-count breakdown (4 output columns):
      #   n_eff_*  -> N        (unweighted obs)
      #   n_eff_w_*  -> N.w    (weighted obs)
      #   n_sw_unw_* -> Switchers      (unweighted switchers)
      #   n_sw_w_*   -> Switchers.w    (weighted switchers)
      n_eff_w_effects  = ce$n_eff_w,
      n_eff_w_placebos = cp$n_eff_w,
      n_sw_unw_effects  = ce$n_sw_unw,
      n_sw_unw_placebos = cp$n_sw_unw,
      n_sw_w_effects  = ce$n_sw_w,
      n_sw_w_placebos = cp$n_sw_w,
      predict_het    = het_block,
      iter_seed      = as.integer(iter_seed),
      wall_seconds   = wall,
      backend        = "r"
    )
  }
}

# Number groups or periods 1, 2, ... the way DIDmultiplegtDYN does, with
# polars' dense rank (did_multiplegt_main.R:362-363): numbers, Dates and
# date-times by value; text by byte order, so "B" comes before "a" and "10"
# before "9"; a factor by the byte order of its labels, not by its level
# order. factor() gave every date-time NA, so a POSIXct time column left
# nothing to estimate.
.dyn_rank <- function(v) {
  if (is.factor(v)) v <- as.character(v)
  as.integer(data.table::frank(v, ties.method = "dense", na.last = "keep"))
}

# Numeric unit ids as 1, 2, ... in their sorted order; other ids unchanged.
# as.character(), paste(), factor() and tapply() keep 15 significant digits,
# so numeric ids such as 1e15 + 1 and 1e15 + 2 would be taken for one unit.
.exact_id <- function(v) if (is.numeric(v)) .dyn_rank(v) else v
