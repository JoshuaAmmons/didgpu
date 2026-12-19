# ============================================================================
# predict_het: regress per-group ATE contribution on time-invariant
# covariates. For each requested event-time `i`, fits
#
#   prod_het_i = S_g_het * (Y_{F_g + i - 1} - Y_{F_g - 1})
#                ~ covariate(s) + interaction(F_g, d_sq, S_g [, trends_nonparam])
#
# weighted by the user's weight column, with HC2 (heteroskedasticity-
# robust, leverage-adjusted) standard errors on the covariate coefficients
# and a joint F-test across all covariates.
#
# NOTE on the SE estimator: DIDmultiplegtDYN <= the version didgpu was
# originally validated against used an HC1 (n/(n-k)) correction here. From
# v2.3.1 the reference fixed predict_het to use HC2 (sandwich's
# vcovHC(type = "HC2"), i.e. e_i^2 / (1 - h_ii)); see its commit
# "Fixed ... predict_het: ... explicit CI formulas + fixed bug ...". We
# match the FIXED behavior and call sandwich directly so the SE/t/CI/pF
# columns agree bit-for-bit with did_multiplegt_dyn(predict_het = ...).
#
# One row in the returned data frame per (event-time x covariate).
# Reference: did_multiplegt_main.R:1641-1745.
# ============================================================================


#' Compute predict_het block for one fit
#'
#' @param prepped The data.table coming out of .prep_panel.
#' @param het_vars Character vector of time-invariant covariate column names.
#' @param het_effects Integer vector of event-times to do het regression for.
#' @param l_eff Maximum feasible event-time.
#' @param weight_col NULL or character; user's weight column (post-prep
#'   it lives as `N_gt_XX`).
#' @param trends_nonparam_col NULL or character; cohort-extension column.
#' @param ci_level Numeric in (0, 100); confidence level for CIs.
#'
#' @return A data.frame with columns
#'   `effect, covariate, Estimate, SE, t, LB, UB, N, pF`.
#'
#' @keywords internal
#' @noRd
.compute_predict_het <- function(prepped, het_vars, het_effects,
                                   l_eff, l_pl = 0L,
                                   trends_nonparam_col = NULL,
                                   ci_level = 95,
                                   hc2bm = FALSE, cluster_col = NULL) {
  if (length(het_vars) == 0L) {
    return(data.frame(effect = integer(0), covariate = character(0),
                      Estimate = numeric(0), SE = numeric(0),
                      t = numeric(0), LB = numeric(0), UB = numeric(0),
                      N = integer(0), pF = numeric(0),
                      stringsAsFactors = FALSE))
  }
  d <- prepped

  # Which event-times and placebos, as the reference resolves them
  # (did_multiplegt_main.R:1907-1913 and 2028-2037): -1 means all.
  all_minus1 <- any(het_effects == -1L)
  eff_set <- if (all_minus1) seq_len(l_eff) else seq_len(l_eff)[het_effects]
  if (anyNA(eff_set)) {
    stop("Error in predict_het second argument: please specify only numbers ",
         "that are smaller or equal to the number you request in effects()")
  }
  pl_set <- integer(0)
  if (l_pl > 0L) {
    if (all_minus1) {
      pl_set <- seq_len(l_pl)
    } else if (max(het_effects) > l_pl) {
      stop("You specified some numbers in predict_het that exceed the ",
           "number of placebos possible to estimate! Please specify only ",
           "numbers that are smaller or equal to the number of placebos you ",
           "requested.")
    } else {
      pl_set <- het_effects
    }
  }
  for (v in het_vars) {
    if (!v %in% names(d)) {
      stop("predict_het: covariate '", v, "' not in prepped data.")
    }
  }

  # Y at F_g - 1 (the immediately pre-switch outcome). NA if F_g == 1
  # (no pre-switch obs) or if the unit is unobserved at F_g - 1.
  # Under trends_lin these are the outcomes before differencing.
  tl <- "outcome_nd_XX" %in% names(d)
  y_at <- function(off) {   # each group's outcome at F_g - 1 + off
    y <- if (tl) d$outcome_nd_XX else d$outcome_XX
    at <- which(d$time_XX == d$F_g_XX - 1L + off & !is.na(y))
    y[at][match(d$group_XX, d$group_XX[at])]
  }
  d[, Yg_Fg_min1_XX := y_at(0L)]
  d[, Yg_Fg_min2_XX := y_at(-1L)]
  # The reference asks for both, with or without trends_lin -- but only when
  # it decides which cohort variables to interact.
  d[, feasible_het_XX := !is.na(Yg_Fg_min1_XX) & !is.na(Yg_Fg_min2_XX)]

  # S_g_het: +1 for in-switchers, -1 for out-switchers, NA for never.
  d[, S_g_het_XX := ifelse(is.na(S_g_XX), NA_integer_,
                             ifelse(S_g_XX == 0L, -1L, 1L))]

  # The user's weight (default 1) on the group's first row, missing if that
  # row is not in the data. Not N_gt_XX: that is 0 where the first outcome is
  # missing, which says nothing about the group's effect.
  d[, weight_XX := wt_in_XX]

  # Effects regress Y_{F_g-1+i} - Y_{F_g-1}, placebos Y_{F_g-1-i} -
  # Y_{F_g-1} (reported as effect = -i). Both keep the groups with
  # F_g - 1 + i <= T_g: the reference's placebo block reuses the
  # effects' sample condition (main.R:2039).
  jobs <- c(lapply(eff_set, function(i) list(i = i, lab = i,  off = i)),
            lapply(pl_set,  function(i) list(i = i, lab = -i, off = -i)))
  results <- vector("list", length(jobs))

  for (idx in seq_along(jobs)) {
    i <- jobs[[idx]]$i
    lab <- jobs[[idx]]$lab
    off <- jobs[[idx]]$off

    # Per-group outcome at F_g - 1 + off; under trends_lin, net of i times the
    # last change before the switch.
    d[, Yg_Fg_i_XX := y_at(off)]
    if (tl) d[, Yg_Fg_i_XX := Yg_Fg_i_XX - i * (Yg_Fg_min1_XX - Yg_Fg_min2_XX)]

    # Signed outcome difference: positive contribution if Y went up for
    # in-switchers, also positive if Y went down for out-switchers.
    d[, prod_het_XX := S_g_het_XX * (Yg_Fg_i_XX - Yg_Fg_min1_XX)]

    # Feasible sample: groups that reach event-time i and have valid
    # Y at F_g - 1. Take one row per group (the first one in time order).
    data.table::setorder(d, group_XX, time_XX)
    d[, gr_id_XX := seq_len(.N), by = group_XX]
    sample <- d[gr_id_XX == 1L & (F_g_XX - 1L + i) <= T_g_XX &
                  !is.na(prod_het_XX) & !is.na(weight_XX), ]
    lev <- d[(F_g_XX - 1L + i) <= T_g_XX & feasible_het_XX == TRUE, ]

    # Drop rows whose covariates are NA so lm doesn't complain.
    keep <- Reduce("&",
                   lapply(het_vars,
                          function(v) !is.na(sample[[v]])))
    sample <- sample[keep, ]
    N_sample <- nrow(sample)

    if (N_sample < length(het_vars) + 2L) {
      # Too few observations to fit anything meaningful.
      for (v in het_vars) {
        results[[idx]] <- rbind(results[[idx]], data.frame(
          effect = lab, covariate = v,
          Estimate = NA_real_, SE = NA_real_, t = NA_real_,
          LB = NA_real_, UB = NA_real_,
          N = as.integer(N_sample), pF = NA_real_,
          stringsAsFactors = FALSE))
      }
      next
    }

    # Build the formula. Include cohort-interaction factors that have
    # >1 level, parametrised as full main + interaction (lm drops
    # collinear columns automatically).
    factor_vars <- c("F_g_XX", "d_sq_XX", "S_g_XX")
    if (!is.null(trends_nonparam_col)) {
      factor_vars <- c(factor_vars, "trends_np_XX")
    }
    factor_vars <- factor_vars[vapply(factor_vars, function(fv) {
      length(unique(stats::na.omit(lev[[fv]]))) > 1L
    }, logical(1))]
    if (length(factor_vars) > 0L) {
      cohort_term <- paste(sprintf("factor(%s)", factor_vars),
                            collapse = ":")
    } else {
      cohort_term <- NULL
    }
    rhs <- paste(c(het_vars, cohort_term), collapse = " + ")
    fml <- stats::as.formula(paste("prod_het_XX ~", rhs))

    fit <- tryCatch(
      stats::lm(fml, data = sample, weights = sample$weight_XX),
      error = function(e) NULL)
    if (is.null(fit)) {
      for (v in het_vars) {
        results[[idx]] <- rbind(results[[idx]], data.frame(
          effect = lab, covariate = v,
          Estimate = NA_real_, SE = NA_real_, t = NA_real_,
          LB = NA_real_, UB = NA_real_,
          N = as.integer(N_sample), pF = NA_real_,
          stringsAsFactors = FALSE))
      }
      next
    }

    # HC2 robust covariance (matches DIDmultiplegtDYN 2.3.x default:
    # sandwich::vcovHC(model, type = "HC2")). Cascades into SE/t/LB/UB/pF.
    # predict_het_hc2bm: HC2 clustered by the cluster variable, or by
    # group, with the small-sample adjustment (main.R:1990-1999).
    cl_vec <- if (isTRUE(hc2bm)) {
      if (!is.null(cluster_col) && cluster_col %in% names(sample)) sample[[cluster_col]]
      else sample$group_XX
    } else NULL
    bread <- .hc2_vcov(fit, cluster = cl_vec)
    coefs <- stats::coef(fit)
    # Identify rows in beta corresponding to het_vars.
    var_pos <- match(het_vars, names(coefs))
    if (any(is.na(var_pos))) {
      # A het_var got dropped by lm (collinear with cohort interactions).
      # Report NA for it.
      for (j in seq_along(het_vars)) {
        v <- het_vars[j]
        pos <- var_pos[j]
        if (is.na(pos)) {
          results[[idx]] <- rbind(results[[idx]], data.frame(
            effect = lab, covariate = v,
            Estimate = NA_real_, SE = NA_real_, t = NA_real_,
            LB = NA_real_, UB = NA_real_,
            N = as.integer(N_sample), pF = NA_real_,
            stringsAsFactors = FALSE))
        }
      }
      var_pos <- var_pos[!is.na(var_pos)]
      het_vars_kept <- het_vars[!is.na(match(het_vars, names(coefs)))]
    } else {
      het_vars_kept <- het_vars
    }
    if (length(var_pos) == 0L) next

    est <- unname(coefs[var_pos])
    se  <- unname(sqrt(diag(bread)[var_pos]))
    tval <- est / se
    df_resid <- stats::df.residual(fit)
    # t-distribution critical value at ci_level (matches reference: qt at
    # 0.975 for 95% CI).
    tcrit <- stats::qt(0.5 + ci_level / 200, df = df_resid)
    lb <- est - tcrit * se
    ub <- est + tcrit * se

    # Joint F-test on the het_vars block: H0: beta[var_pos] == 0.
    # Wald = (b_sub)' V_sub^{-1} b_sub, F = Wald / q.
    b_sub <- est  # = unname(coefs[var_pos]) (length q)
    V_sub <- bread[var_pos, var_pos, drop = FALSE]
    q <- length(var_pos)
    wald <- tryCatch(
      as.numeric(matrix(b_sub, nrow = 1) %*% solve(V_sub) %*% matrix(b_sub, ncol = 1)),
      error = function(e) NA_real_)
    f_stat <- if (!is.na(wald)) wald / q else NA_real_
    pF <- if (is.na(f_stat)) NA_real_
          else stats::pf(f_stat, q, df_resid, lower.tail = FALSE)

    results[[idx]] <- rbind(results[[idx]], data.frame(
      effect    = lab,
      covariate = het_vars_kept,
      Estimate  = est,
      SE        = se,
      t         = tval,
      LB        = lb,
      UB        = ub,
      N         = as.integer(stats::nobs(fit)),
      pF        = pF,
      stringsAsFactors = FALSE))
  }

  # Clean up scratch columns.
  d[, c("Yg_Fg_min1_XX", "feasible_het_XX", "S_g_het_XX",
        "Yg_Fg_i_XX", "prod_het_XX", "gr_id_XX", "Yg_Fg_min2_XX",
        "weight_XX") := NULL]

  out <- do.call(rbind, results)
  # The reference's row order (main.R:2020, 2116).
  # Row names stay those of the order of estimation, as in the reference.
  out <- out[order(out$covariate, out$effect), , drop = FALSE]
  out
}


# HC2 robust variance for a (possibly weighted) lm fit.
#
# Matches DIDmultiplegtDYN 2.3.x, which computes the predict_het SEs with
# `sandwich::vcovHC(model, type = "HC2")`. We call the SAME function so the
# result agrees bit-for-bit, rather than re-deriving the leverage-adjusted
# meat by hand (HC2's e_i^2 / (1 - h_ii) is fiddly for the weighted case).
#
# lm aliases collinear cohort-interaction columns (their coef is NA), and
# sandwich needs a full-rank model. Since the fitted values / residuals /
# column space are unchanged by reparametrisation, we refit on the
# non-aliased basis (any basis of the same column space gives identical
# HC2 SEs for the covariates of interest), call vcovHC there, then expand
# back to the original coefficient layout with NA for the dropped columns.
#'
#' @keywords internal
#' @noRd
.hc2_vcov <- function(fit, cluster = NULL) {
  coef_full <- stats::coef(fit)
  alive <- !is.na(coef_full)
  X  <- stats::model.matrix(fit)
  Xr <- X[, alive, drop = FALSE]
  y  <- as.numeric(stats::model.response(stats::model.frame(fit)))
  w  <- stats::weights(fit)
  if (is.null(w)) w <- rep(1, nrow(Xr))

  # Rebuild a full-rank lm on the alive columns. model.matrix puts
  # "(Intercept)" first; reformulate keeps the remaining predictors in
  # order, so fitr's coefficients align positionally with colnames(Xr).
  has_int <- "(Intercept)" %in% colnames(Xr)
  cn      <- make.names(colnames(Xr), unique = TRUE)
  dat     <- data.frame(.y_XX = y, .w_XX = as.numeric(w))
  for (j in seq_len(ncol(Xr))) dat[[cn[j]]] <- Xr[, j]
  preds <- cn[colnames(Xr) != "(Intercept)"]
  fr <- stats::reformulate(if (length(preds)) preds else "1",
                           response = ".y_XX", intercept = has_int)
  fitr <- stats::lm(fr, data = dat, weights = dat$.w_XX)

  Vr <- if (is.null(cluster)) sandwich::vcovHC(fitr, type = "HC2")
        else sandwich::vcovCL(fitr, cluster = cluster, type = "HC2", cadjust = TRUE)
  # Vr is ordered like fitr's coefs == colnames(Xr); relabel to the
  # original (alive) names so callers can index by coefficient name.
  dimnames(Vr) <- list(colnames(Xr), colnames(Xr))

  V_full <- matrix(NA_real_, length(coef_full), length(coef_full),
                   dimnames = list(names(coef_full), names(coef_full)))
  V_full[alive, alive] <- Vr
  V_full
}
