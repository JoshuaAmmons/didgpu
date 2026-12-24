# Analytic standard errors for the dCDH estimator.
#
# DIDmultiplegtDYN reports SEs from the estimator's asymptotic linear
# representation in a single pass. didgpu used to get them by bootstrap,
# which was both a different number (the tests said so outright: "SEs come
# from different estimators (bootstrap vs. analytic) and are not compared
# here") and ~100x the work, since the default 100 reps means 101 full
# fits against the reference's one.
#
# The variance kernel is the SAME kernel as the point estimate, with the
# outcome difference replaced by its within-cell residual and a small-cell
# degrees-of-freedom inflation:
#
#     U^var_gt = (G / N_inc)
#                * 1{k+1 <= t <= T_g} * N_gt
#                * (dist_k - (N_t_switch / N_t_control) * never_change_k)
#                * DOF_gt * (diff_y_k - E_hat_gt)
#
# against the estimate's
#
#     U_gt     = (G / N_inc)
#                * 1{k+1 <= t <= T_g} * N_gt
#                * (dist_k - (N_t_switch / N_t_control) * never_change_k)
#                * diff_y_k
#
# E_hat_gt is the estimated mean of diff_y in the cell the row belongs to
# -- switcher cells and not-yet-switched cells are pooled separately --
# and DOF_gt is sqrt(n / (n - 1)) for that cell. Both fall back to a
# combined switcher + non-switcher cell when their own cell is a
# singleton, and to zero / NA when neither is estimable.
#
# Summing U^var by group gives one number per group. The SE is then
#
#     se_k = sqrt( sum_g (U^var_g)^2 / G^2 )
#
# (or, clustered, the same after summing U^var within cluster first).
# Keeping the per-group vectors also gives the full covariance matrix by
# polarisation, which is what the joint nullity tests need:
#
#     cov(k, j) = ( sum_g (U_k + U_j)^2 / G^2 - se_k^2 - se_j^2 ) / 2
#
# Reference: did_multiplegt_dyn_core.R:296-535 (cells, E_hat, DOF and the
# variance kernel) and did_multiplegt_main.R:1005-1060 (pooling and se),
# :1148-1190 (the covariance identity).
#
# Only the default `less_conservative_se = FALSE` branch is implemented,
# which is the only one didgpu exposes.


# The effects and placebo kernels are the same computation over
# differently-named columns; this keeps one implementation of each.
#' @keywords internal
#' @noRd
.se_cols <- function(which = c("effect", "placebo")) {
  which <- match.arg(which)
  if (identical(which, "effect")) {
    list(diff_y = "diff_y_k_XX", dist = "dist_k_XX",
         never = "never_change_k_XX", n_switch = "N_t_switch",
         ratio = "ratio_XX")
  } else {
    list(diff_y = "diff_y_pl_k_XX", dist = "dist_k_pl_XX",
         never = "never_change_k_pl_XX", n_switch = "N_t_switch_pl",
         ratio = "ratio_pl_XX")
  }
}


# Cell means and degrees of freedom for one (event-time, direction).
# Adds scratch columns to `d` by reference; the caller drops them.
#' @keywords internal
#' @noRd
.se_build_cells <- function(d, cohort_cols, cluster_col = NULL,
                             cols = .se_cols(), paths = NULL) {
  clustered <- !is.null(cluster_col) && nzchar(cluster_col) &&
                 cluster_col %in% names(d)

  # Rows eligible to inform a cell mean.
  #   ns: a not-yet-switched row in a cohort that has switcher mass now.
  #   s : a switcher row at its own event-time-k cell.
  dy <- cols$diff_y; dk <- cols$dist; nc <- cols$never; nts <- cols$n_switch
  d[, dof_ns_XX := as.integer(!is.na(N_gt_XX) & N_gt_XX != 0 &
                                !is.na(get(dy)) &
                                !is.na(get(nc)) & get(nc) == 1L &
                                !is.na(get(nts)) & get(nts) > 0)]
  d[, dof_s_XX  := as.integer(!is.na(N_gt_XX) & N_gt_XX != 0 &
                                !is.na(get(dk)) & get(dk) == 1L)]
  d[, dof_ns_s_XX := as.integer(dof_s_XX == 1L | dof_ns_XX == 1L)]
  d[, diff_y_N_XX := N_gt_XX * get(dy)]

  # Switcher cells are grouped by the treatment PATH (baseline dose and
  # the dose switched into), not just by period -- reference
  # did_multiplegt_dyn_core.R:326.
  s_cols <- c("d_sq_XX", "F_g_XX", "d_fg_XX",
              setdiff(cohort_cols, c("time_XX", "d_sq_XX")))

  .cell <- function(flag, cnt, tot, mean_c, dofc, by_cols) {
    d[get(flag) == 1L, (cnt) := sum(N_gt_XX, na.rm = TRUE), by = by_cols]
    d[get(flag) == 1L, (tot) := sum(diff_y_N_XX, na.rm = TRUE), by = by_cols]
    d[, (mean_c) := get(tot) / get(cnt)]
    if (clustered) {
      d[, cl_tmp_XX := ifelse(get(flag) == 1L, get(cluster_col), NA)]
      d[!is.na(cl_tmp_XX), (dofc) := data.table::uniqueN(cl_tmp_XX),
        by = by_cols]
      d[, "cl_tmp_XX" := NULL]
    } else {
      d[get(flag) == 1L, (dofc) := sum(get(flag), na.rm = TRUE),
        by = by_cols]
    }
  }

  for (nm in c("cnt_ns_XX", "tot_ns_XX", "dofc_ns_XX",
               "cnt_s_XX", "tot_s_XX", "dofc_s_XX",
               "cnt_nss_XX", "tot_nss_XX", "dofc_nss_XX")) {
    d[, (nm) := NA_real_]
  }
  .cell("dof_ns_XX",   "cnt_ns_XX",  "tot_ns_XX",  "mean_ns_XX",  "dofc_ns_XX",  cohort_cols)
  if (is.null(paths)) {
    .cell("dof_s_XX",  "cnt_s_XX",   "tot_s_XX",   "mean_s_XX",   "dofc_s_XX",   s_cols)
  } else {
    .se_path_cells(d, paths, cols, setdiff(cohort_cols, c("time_XX", "d_sq_XX")))
  }
  .cell("dof_ns_s_XX", "cnt_nss_XX", "tot_nss_XX", "mean_nss_XX", "dofc_nss_XX", cohort_cols)
  invisible(d)
}


# E_hat_gt: the cell mean that each row's diff_y is measured against.
# The assignment ORDER matters and mirrors the reference statement for
# statement (its compute_E_hat_gt_polars). It stays 0 where the cell holds a
# single unit or cluster, also together with its controls: a switcher whose only
# control is in its own cluster still contributes its whole diff_y.
#' @keywords internal
#' @noRd
.se_build_ehat <- function(d, k) {
  k <- as.integer(k)
  d[, E_hat_XX := NA_real_]
  d[time_XX < F_g_XX | (F_g_XX - 1L + k) == time_XX, E_hat_XX := 0]
  d[time_XX < F_g_XX & !is.na(dofc_ns_XX) & dofc_ns_XX >= 2,
    E_hat_XX := mean_ns_XX]
  d[(F_g_XX - 1L + k) == time_XX & !is.na(dofc_s_XX) & dofc_s_XX >= 2,
    E_hat_XX := mean_s_XX]
  d[(!is.na(dofc_nss_XX) & dofc_nss_XX >= 2) &
      ((((F_g_XX - 1L + k) == time_XX) & !is.na(dofc_s_XX) & dofc_s_XX == 1) |
       ((time_XX < F_g_XX) & !is.na(dofc_ns_XX) & dofc_ns_XX == 1)),
    E_hat_XX := mean_nss_XX]
  invisible(d)
}


# DOF_gt: sqrt(n / (n - 1)) for the cell backing this row, with the same
# singleton fallback as E_hat. Reference: core.R:421-447.
#' @keywords internal
#' @noRd
.se_build_dof <- function(d, k) {
  k <- as.integer(k)
  d[, DOF_XX := NA_real_]
  d[time_XX < F_g_XX | (F_g_XX - 1L + k) == time_XX, DOF_XX := 1]
  d[(F_g_XX - 1L + k) == time_XX & dofc_s_XX > 1,
    DOF_XX := sqrt(dofc_s_XX / (dofc_s_XX - 1))]
  d[time_XX < F_g_XX & dofc_ns_XX > 1,
    DOF_XX := sqrt(dofc_ns_XX / (dofc_ns_XX - 1))]
  d[dofc_nss_XX >= 2 &
      ((((F_g_XX - 1L + k) == time_XX) & dofc_s_XX == 1) |
       ((time_XX < F_g_XX) & dofc_ns_XX == 1)),
    DOF_XX := sqrt(dofc_nss_XX / (dofc_nss_XX - 1))]
  d[is.na(dofc_s_XX) & is.na(dofc_ns_XX) & is.na(dofc_nss_XX),
    DOF_XX := NA_real_]
  invisible(d)
}


# The per-group influence-function contribution for one (event-time,
# direction). Returns one value per group, in group_XX order -- the same
# order `.core_one_event_time` returns U_g in.
#' @keywords internal
#' @noRd
.se_u_g_var <- function(d, k, G, N_inc, cohort_cols, cluster_col = NULL,
                         cols = .se_cols(), less_conservative = FALSE) {
  if (!is.finite(N_inc) || N_inc == 0) return(numeric(G))
  paths <- if (isTRUE(less_conservative)) .se_paths(d, k) else NULL
  .se_build_cells(d, cohort_cols, cluster_col, cols, paths)
  .se_build_ehat(d, k)
  .se_build_dof(d, k)
  k <- as.integer(k)
  dy <- cols$diff_y; dk <- cols$dist; nc <- cols$never; rt <- cols$ratio
  d[, kern_var_XX := (G / N_inc) *
       as.integer(time_XX >= (k + 1L) & time_XX <= T_g_XX) *
       N_gt_XX *
       (get(dk) - get(rt) * get(nc)) *
       DOF_XX * (get(dy) - E_hat_XX)]
  d[is.na(kern_var_XX), kern_var_XX := 0]
  out <- d[, list(v = sum(kern_var_XX)), by = group_XX]$v
  d[, c("dof_ns_XX", "dof_s_XX", "dof_ns_s_XX", "diff_y_N_XX",
        "cnt_ns_XX", "tot_ns_XX", "mean_ns_XX", "dofc_ns_XX",
        "cnt_s_XX", "tot_s_XX", "mean_s_XX", "dofc_s_XX",
        "cnt_nss_XX", "tot_nss_XX", "mean_nss_XX", "dofc_nss_XX",
        "E_hat_XX", "DOF_XX", "kern_var_XX") := NULL]
  out
}


# se from a per-group (or per-cluster) influence vector.
#   unclustered: sqrt( sum_g U_g^2 / G^2 )
#   clustered  : sum U within cluster first, then the same.
# Reference: did_multiplegt_main.R:1032-1047.
#' @keywords internal
#' @noRd
.se_from_u <- function(u, G, cluster_of_group = NULL) {
  if (is.null(u) || !any(is.finite(u))) return(NA_real_)
  v <- .se_collapse_u(u, cluster_of_group)
  sqrt(sum(v^2, na.rm = TRUE) / (G^2))
}

#' @keywords internal
#' @noRd
.se_collapse_u <- function(u, cluster_of_group = NULL) {
  if (is.null(cluster_of_group)) return(u)
  known <- !is.na(cluster_of_group)   # a group without a row has no cluster, and u = 0
  as.numeric(rowsum(u[known], cluster_of_group[known], reorder = FALSE))
}


# Covariance between two influence vectors, by polarisation. The
# reference never forms the cross-product directly; it squares the SUM
# and subtracts, so we do the same to stay bit-comparable.
# Reference: did_multiplegt_main.R:1170-1181.
#' @keywords internal
#' @noRd
.se_cov_from_u <- function(ui, uj, se_i, se_j, G, cluster_of_group = NULL) {
  if (!is.finite(se_i) || !is.finite(se_j)) return(NA_real_)
  v <- .se_collapse_u(ui + uj, cluster_of_group)
  var_sum <- sum(v^2, na.rm = TRUE) / (G^2)
  (var_sum - se_i^2 - se_j^2) / 2
}


# Full analytic covariance matrix of a block of estimates, from their
# per-group influence vectors: se^2 on the diagonal, polarisation off it.
# Columns of U must already be on the scale of the reported estimate --
# under `normalized` that means divided by delta_k, which is exactly what
# the reference does before polarising (did_multiplegt_main.R:1170-1175).
#' @keywords internal
#' @noRd
.se_vcov_from_u <- function(U, se, G, cluster_of_group = NULL) {
  n <- length(se)
  V <- matrix(NA_real_, n, n)
  if (n == 0L || is.null(U) || !is.matrix(U) || ncol(U) != n) return(V)
  if (!is.numeric(G) || length(G) != 1L || !is.finite(G) || G <= 0) return(V)
  diag(V) <- se^2
  if (n >= 2L) {
    for (i in seq_len(n - 1L)) {
      for (j in (i + 1L):n) {
        cv <- .se_cov_from_u(U[, i], U[, j], se[i], se[j], G,
                              cluster_of_group)
        V[i, j] <- cv
        V[j, i] <- cv
      }
    }
  }
  V
}


# Joint nullity chi-square over a block, from its covariance. A
# generalised inverse, as the reference uses (Ginv at
# did_multiplegt_main.R:1188), and df = the size of the block.
#' @keywords internal
#' @noRd
.se_chisq_p <- function(est, V) {
  n <- length(est)
  if (n < 2L || is.null(V)) return(NA_real_)
  if (!all(is.finite(est)) || !all(is.finite(V))) return(NA_real_)
  Vinv <- tryCatch(MASS::ginv(V), error = function(e) NULL)
  if (is.null(Vinv)) return(NA_real_)
  chi2 <- as.numeric(t(est) %*% Vinv %*% est)
  if (!is.finite(chi2)) return(NA_real_)
  stats::pchisq(chi2, df = n, lower.tail = FALSE)
}


# Put an influence matrix on the reported estimate's scale: column k is
# divided by scale[k] (delta_k under `normalized`, 1 otherwise). A
# missing or zero scale makes that column NA rather than dividing by it.
#' @keywords internal
#' @noRd
.se_scale_u <- function(U, scale) {
  if (is.null(U) || is.null(scale)) return(U)
  if (length(scale) != ncol(U)) return(U)
  ok <- is.finite(scale) & scale != 0
  U[, !ok] <- NA_real_
  if (any(ok)) U[, ok] <- sweep(U[, ok, drop = FALSE], 2L, scale[ok], "/")
  U
}


# -------- less_conservative_se --------
#
# With less_conservative_se (or more_granular_demeaning) the reference
# pools switcher cells by treatment PATH rather than by (baseline,
# switch date, dose) (did_multiplegt_dyn_core.R:89-117, 436-487):
#   path_0 = (d_sq, F_g);  path_i = (path_{i-1}, D at F_g - 1 + i),
# the dose carried forward when unobserved. A switcher at horizon k is
# demeaned within path_k if another group shares it, else within path_1
# if one shares that, else within path_0. Its cells count observations
# even when standard errors are clustered.

# Path ids up to horizon k, and whether more than one group shares them.
.se_paths <- function(d, k) {
  k <- as.integer(k)
  g <- d$group_XX
  dfg_prev <- d$d_sq_XX
  path <- as.integer(factor(paste(d$d_sq_XX, d$F_g_XX, sep = "|")))
  shared <- function(pth) {
    n <- tapply(g, pth, function(x) length(unique(x)))
    as.integer(n[as.character(pth)] > 1L)
  }
  out <- list(p0 = path, c0 = shared(path))
  for (i in seq_len(k)) {
    at <- ifelse(d$time_XX == d$F_g_XX + i - 1L, d$treatment_XX, NA_real_)
    dfg <- stats::ave(at, g, FUN = function(x) {
      x <- x[!is.na(x)]; if (length(x)) mean(x) else NA_real_
    })
    dfg[is.na(dfg)] <- dfg_prev[is.na(dfg)]
    path <- as.integer(factor(paste(path, dfg, sep = "|")))
    if (i == 1L) { out$p1 <- path; out$c1 <- shared(path) }
    dfg_prev <- dfg
  }
  out$pk <- path; out$ck <- shared(path)
  out
}

.se_path_cells <- function(d, paths, cols, extra_cols) {
  dy <- cols$diff_y; dk <- cols$dist
  sw <- !is.na(d[[dk]]) & d[[dk]] == 1L
  dofy <- as.numeric(d$N_gt_XX != 0 & !is.na(d[[dy]]))
  stat <- function(pid) {
    key <- if (length(extra_cols)) {
      do.call(paste, c(list(pid), lapply(extra_cols, function(cn) d[[cn]]), sep = "|"))
    } else pid
    key_s <- key[sw]
    cnt <- tapply(d$N_gt_XX[sw], key_s, sum)
    tot <- tapply(d$diff_y_N_XX[sw], key_s, sum, na.rm = TRUE)
    dof <- tapply(dofy[sw], key_s, sum)
    k <- as.character(key)
    list(mean = ifelse(sw, tot[k] / cnt[k], NA_real_),
         dof  = ifelse(sw, dof[k], NA_real_))
  }
  s0 <- stat(paths$p0); s1 <- stat(paths$p1); s2 <- stat(paths$pk)
  m  <- ifelse(paths$ck == 1L, s2$mean, NA_real_)
  df <- ifelse(paths$ck == 1L, s2$dof,  NA_real_)
  use1 <- paths$ck == 0L & paths$c1 == 1L
  m[use1] <- s1$mean[use1]; df[use1] <- s1$dof[use1]
  use0 <- paths$c1 == 0L
  m[use0] <- s0$mean[use0]; df[use0] <- s0$dof[use0]
  d[, mean_s_XX := m]
  d[, dofc_s_XX := df]
  invisible(d)
}


# A group's cluster: its first non-missing value. The balancing fill-in
# rows carry no cluster, and a group whose first period is one of them --
# a late entrant, or a `reset` sub-group -- would otherwise get NA and
# drop out of the clustered variance.
.first_cluster <- function(x) {
  x[!is.na(x)][1L]   # NA of x's own type if there is none
}

# Each group's cluster, as the reference has it when it sums by cluster
# (did_multiplegt_main.R:862-868, the minimum over the group's rows in its
# panel): taken from the group's own rows that are still in that panel. A
# group left with only balancing fill-ins there has no cluster, and the
# reference sums all such groups as one cluster of their own ("<NA>"). A group
# with no row in the panel at all is not summed (NA).
#' @keywords internal
#' @noRd
.group_clusters <- function(prepped, cluster_col) {
  # Numeric clusters as 1, 2, ...: as.character() below writes clusters such
  # as 1e15 + 1 and 1e15 + 2 alike, which merged them in the clustered SE.
  x <- .exact_id(prepped[[cluster_col]])
  inp <- prepped[["ref_row_XX"]] %||% rep(TRUE, nrow(prepped))
  own <- inp & (prepped[["ref_real_XX"]] %||% rep(TRUE, nrow(prepped)))
  cl <- data.table::data.table(gq_XX = prepped$group_XX, cx_XX = x, inp_XX = inp, own_XX = own)[
    , list(cl = {
        v <- cx_XX[own_XX & !is.na(cx_XX)]
        if (length(v)) as.character(v[1L])
        else if (any(inp_XX) && "ref_real_XX" %in% names(prepped)) "<NA>"
        else as.character(.first_cluster(cx_XX))
      }), by = gq_XX]$cl
  cl
}
