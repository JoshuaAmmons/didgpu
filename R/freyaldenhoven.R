# ============================================================================
# didgpu_freyaldenhoven(): Freyaldenhoven, Hansen & Shapiro (2019) pre-event
# panel event-study estimator with an auxiliary "proxy" covariate.
#
# Standard event studies attribute confounding pre-trends to the policy. FHS
# add a covariate x_it that responds to the SAME confound but is NOT affected
# by the policy. Including x (instrumented, because x is itself endogenous)
# purges the confound, so the remaining event-study coefficients are
# consistent even when a confound generates pre-trends.
#
# We reimplement the eventstudyr parameterization exactly so coefficients
# match that reference:
#   * First-difference event study: z_fd = z - lag(z); interior leads/lags as
#     z_fd_lead{k} / z_fd_lag{k}; endpoint LEVELS z_lead{L} (entered as
#     1 - lead) and z_lag{F}; one term normalized out (omitted).
#       num_fd_leads = pre + overidpre,  num_fd_lags = post + overidpost - 1,
#       furthest_lag = num_fd_lags + 1.
#   * estimator = "OLS": TWFE (unit + time FE) on that design.
#   * estimator = "FHS": 2SLS with the proxy as an endogenous regressor,
#     instrumented by proxyIV (default: the z_fd_lead with the strongest
#     first-stage F-statistic for the proxy).
# Cluster-robust (CR1, on the unit) SEs. Coefficients match
# eventstudyr::EventStudy; SEs use CR1 (eventstudyr defaults to estimatr CR2).
#
# Reference: Freyaldenhoven, Hansen & Shapiro (2019), "Pre-event Trends in
# the Panel Event-Study Design", American Economic Review 109(9): 3307-3338.
# ============================================================================


# Build the FD-event-study design columns on a data.table (cols: id, t, z).
# Returns list(dt, terms) where terms is the ordered regressor set (minus the
# normalized column). Mirrors eventstudyr's EventStudy() construction.
#' @keywords internal
#' @noRd
.fhs_build_design <- function(dt, idvar, timevar, policyvar,
                              pre, post, overidpre, overidpost, normalize) {
  data.table::setorderv(dt, c(idvar, timevar))
  # No leads or lags: eventstudyr's static model, on the policy alone.
  if (pre + overidpre + post + overidpost == 0L)
    return(list(dt = dt, terms = policyvar, norm_col = NA_character_))
  num_fd_lags  <- post + overidpost - 1L
  num_fd_leads <- pre + overidpre
  furthest_lag <- num_fd_lags + 1L
  pvar <- policyvar          # local name chosen NOT to collide with a column
  fd <- paste0(pvar, "_fd")

  # Leads and lags are taken on plain vectors, not inside dt[, ...], where a
  # column of the data hides a local variable of the same name: a column
  # called `k` used to change the lead and lag lengths below.
  #
  # They are leads and lags in TIME, as in eventstudyr: where the period k
  # before is not in the data the value is missing. Shifting by rows instead
  # reached across the gap to whatever period came before it.
  id_n <- match(dt[[idvar]], unique(dt[[idvar]]))
  tt   <- dt[[timevar]]
  span <- diff(range(tt)) + 1
  key  <- id_n * 3 * span + (tt - min(tt))
  by_id <- function(x, n, type) {
    from <- if (type == "lag") key - n else key + n
    out <- x[match(from, key)]
    if (n >= span) out[] <- NA
    out
  }
  z  <- dt[[pvar]]
  dz <- z - by_id(z, 1L, "lag")
  data.table::set(dt, j = fd, value = dz)
  for (k in seq_len(max(num_fd_leads, 0L)))
    data.table::set(dt, j = paste0(pvar, "_fd_lead", k), value = by_id(dz, k, "lead"))
  for (k in seq_len(max(num_fd_lags, 0L)))
    data.table::set(dt, j = paste0(pvar, "_fd_lag", k), value = by_id(dz, k, "lag"))

  # Endpoint LEVELS: lead endpoint entered as (1 - lead); lag endpoint as level.
  lead_ep <- paste0(pvar, "_lead", num_fd_leads)
  # With post + overidpost = 0 the lag endpoint is the policy itself (a
  # shift of 0), which eventstudyr names and orders as a lead: z_lead0.
  lag_ep  <- if (furthest_lag == 0L) paste0(pvar, "_lead0")
             else paste0(pvar, "_lag", furthest_lag)
  data.table::set(dt, j = lead_ep, value = 1 - by_id(z, num_fd_leads, "lead"))
  data.table::set(dt, j = lag_ep, value = by_id(z, furthest_lag, "lag"))

  # Normalized (omitted) column, per eventstudyr's rule.
  if (normalize < 0) {
    if (normalize == -(pre + overidpre + 1L))
      norm_col <- paste0(pvar, "_lead", -(normalize + 1L))
    else
      norm_col <- paste0(pvar, "_fd_lead", -normalize)
  } else if (normalize == 0) {
    norm_col <- if (normalize == post + overidpost) paste0(pvar, "_lag", normalize)
                else fd
  } else {
    norm_col <- if (normalize == post + overidpost) paste0(pvar, "_lag", normalize)
                else paste0(pvar, "_fd_lag", normalize)
  }

  lead_fd <- if (num_fd_leads >= 1L) paste0(pvar, "_fd_lead", num_fd_leads:1L) else character(0)
  lag_fd  <- if (num_fd_lags  >= 1L) paste0(pvar, "_fd_lag",  1:num_fd_lags)   else character(0)
  terms <- if (furthest_lag == 0L) c(lead_ep, lag_ep, lead_fd, fd, lag_fd)
           else c(lead_ep, lead_fd, fd, lag_fd, lag_ep)
  terms <- terms[terms != norm_col]
  list(dt = dt, terms = terms, norm_col = norm_col)
}


# The columns estimatr 2.1.0 keeps (its orderedQR(), after the rule of
# stats::lm()'s dqrdc2): with every column scaled to unit norm, walk them left
# to right and drop one whose residual on the columns kept so far has norm
# below 1e-7. Returns the indices kept, ascending.
#' @keywords internal
#' @noRd
.estimatr_keep <- function(X, tol = 1e-7) {
  keep <- integer(0); Q <- matrix(0, nrow(X), 0)
  for (j in seq_len(ncol(X))) {
    x <- X[, j]; nx <- sqrt(sum(x^2))
    if (nx > 0) x <- x / nx
    if (ncol(Q) >= nrow(X)) next
    for (pass in 1:2) if (ncol(Q)) x <- x - Q %*% crossprod(Q, x)
    r <- sqrt(sum(x^2))
    if (!is.finite(r) || r < tol) next
    keep <- c(keep, j); Q <- cbind(Q, x / r)
  }
  keep
}


# Cluster-robust (CR1) sandwich for an estimator with "hat" regressors Xhat# Cluster-robust (CR1) sandwich for an estimator with "hat" regressors Xhat
# (= X for OLS; = projected X for 2SLS), bread (X'Xhat)^-1, residuals u.
#' @keywords internal
#' @noRd
.fhs_cluster_vcov <- function(bread, Xhat, resid, cl, n_obs, k) {
  cli <- as.integer(factor(.exact_id(cl)))
  G <- length(unique(cli))
  Xu <- Xhat * resid
  sg <- rowsum(Xu, cli, reorder = FALSE)
  meat <- crossprod(sg)                      # sum_g (Xhat_g' u_g)(.)'
  cc <- (G / (G - 1)) * ((n_obs - 1) / (n_obs - k))
  V <- bread %*% meat %*% t(bread) * cc
  (V + t(V)) / 2
}


#' Freyaldenhoven-Hansen-Shapiro (2019) pre-event proxy event study
#'
#' Panel event-study estimator that uses an auxiliary covariate (a "proxy"
#' affected by the confound but not the policy) to correct for confounding
#' pre-trends. `estimator = "OLS"` is the plain two-way FE event study;
#' `estimator = "FHS"` adds the proxy as an endogenous regressor and
#' instruments it (2SLS) with a far policy lead, purging the confound.
#' Reimplements `eventstudyr::EventStudy`'s first-difference parameterization,
#' so the event-study coefficients match that reference.
#'
#' @param df A data.frame / data.table panel.
#' @param outcome,policy,id,time Character column names: outcome, the (binary
#'   or continuous) policy variable, unit id, and integer time.
#' @param estimator `"OLS"` (default) or `"FHS"`.
#' @param proxy For `"FHS"`, the character name of the proxy covariate.
#' @param proxyIV For `"FHS"`, the instrument column. Default: the
#'   first-differenced policy lead with the strongest first-stage F.
#' @param pre,post Non-negative integers: anticipation leads (`pre`) and
#'   dynamic lags (`post`).
#' @param overidpre,overidpost Extra leads/lags (over-identification /
#'   endpoints). Defaults mirror eventstudyr (`overidpost = 1`,
#'   `overidpre = pre + post`).
#' @param normalize Event-time coefficient to omit (normalized to 0). Default
#'   `-(pre + 1)`.
#' @param kernel As eventstudyr's `kernel`: `"estimatr"` (its current
#'   default) or `"fixest"`. The estimates are the same; for FHS the
#'   standard errors differ by about 1.5%, because eventstudyr's fixest fit
#'   does not count the unit fixed effects (nested in the clusters) in its
#'   small-sample correction. OLS standard errors are the same with either.
#' @param anticipation_effects_normalization As in eventstudyr: with
#'   anticipation leads (`pre > 0`) and `normalize = -1`, normalize the
#'   coefficient at `-(pre + 1)` instead, with a warning. `FALSE` keeps -1.
#' @param cluster Optional unit-level cluster column for SEs. Defaults to `id`.
#' @param tol,max_iter Two-way demeaning controls.
#' @param verbose Logical.
#' @return A `didgpu_freyaldenhoven_result`: a list with `coefficients` (a
#'   matrix: Estimate / SE / LB.CI / UB.CI per event-study term, plus the
#'   proxy for FHS), `estimator`, `proxyIV`, and `args`.
#' @details Two cases differ from eventstudyr 1.2.1 on purpose, where eventstudyr has
#'   a slip: with no leads (`pre = overidpre = 0`) and `post + overidpost = 1`
#'   it builds its lags from `1:0` and adds a duplicate lead and an extra lag
#'   to the model; and when it picks `proxyIV` itself it looks only for
#'   columns named `z_fd_lead*`, so with a policy not named `z` it stops.
#'   didgpu fits the documented model in both.
#' @references Freyaldenhoven, S., Hansen, C. & Shapiro, J.M. (2019).
#'   Pre-event Trends in the Panel Event-Study Design. \emph{American Economic
#'   Review} 109(9): 3307-3338.
#' @examples
#' \donttest{
#' # eventstudyr's example data: policy z, outcome y_base, proxy x_r.
#' if (requireNamespace("eventstudyr", quietly = TRUE)) {
#'   d <- eventstudyr::example_data
#'   didgpu_freyaldenhoven(d, "y_base", "z", "id", "t",
#'                         estimator = "FHS", proxy = "x_r", pre = 0, post = 3)
#' }
#' }
#' @export
didgpu_freyaldenhoven <- function(df, outcome, policy, id, time,
                                  estimator = c("OLS", "FHS"),
                                  proxy = NULL, proxyIV = NULL,
                                  pre = 0L, post = 1L,
                                  overidpre = pre + post, overidpost = 1L,
                                  normalize = -(pre + 1L),
                                  anticipation_effects_normalization = TRUE,
                                  kernel = c("estimatr", "fixest"),
                                  cluster = NULL, tol = 1e-10,
                                  max_iter = 1000L, verbose = TRUE) {
  estimator <- match.arg(estimator)
  kernel <- match.arg(kernel)
  for (nm in c("outcome", "policy", "id", "time")) {
    v <- get(nm)
    if (!is.character(v) || length(v) != 1L || !nzchar(v))
      stop("`", nm, "` must be a single non-empty column name.")
    if (!v %in% names(df)) stop("column not in df: ", v)
  }
  if (estimator == "FHS" && is.null(proxy))
    stop("`proxy` must be supplied when estimator = 'FHS'.")
  if (estimator == "FHS" && isTRUE(pre == 0) && isTRUE(overidpre == 0) &&
      is.null(proxyIV))
    stop("When estimator is 'FHS' and there are no leads in the model, ",
         "proxyIV must be specified explicitly.")
  # eventstudyr::EventStudy's checks, with its messages.
  whole <- function(x) is.numeric(x) && length(x) == 1L && !is.na(x) &&
    x >= 0 && x %% 1 == 0
  for (nm in c("post", "overidpost", "pre", "overidpre"))
    if (!whole(get(nm))) stop(nm, " should be a whole number.")
  if (normalize == 0 && post == 0 && overidpost == 0 && pre == 0 && overidpre == 0)
    stop("normalize cannot be zero when post = overidpost = pre = overidpre = 0.")
  if (!(is.numeric(normalize) && normalize %% 1 == 0 &&
        normalize >= -(pre + overidpre + 1) && normalize <= post + overidpost))
    stop("normalize should be an integer between -(pre + overidpre + 1) and ",
         "(post + overidpost).")
  pre <- as.integer(pre); post <- as.integer(post)
  overidpre <- as.integer(overidpre); overidpost <- as.integer(overidpost)
  normalize <- as.integer(normalize)
  # eventstudyr::EventStudy: with anticipation leads, normalize = -1 moves
  # to the last period before them.
  if (pre != 0L && normalize == -1L && isTRUE(anticipation_effects_normalization)) {
    normalize <- -pre - 1L
    warning(paste("You allowed for anticipation effects", pre,
                  "periods before the event, so the coefficient at", normalize,
                  "was selected to be normalized to zero.",
                  "To override this, change anticipation_effects_normalization to FALSE."),
            call. = FALSE)
  }
  cluster_col <- cluster %||% id

  keep_cols <- unique(c(outcome, policy, id, time, cluster_col, proxy,
                        intersect(proxyIV, names(df))))
  dt <- data.table::as.data.table(as.data.frame(df)[, keep_cols, drop = FALSE])
  # Resolve the column vectors BEFORE subsetting. `[.data.table` evaluates
  # its `i` expression with the table's COLUMNS in scope, so a user column
  # named `outcome` / `group` / `time` / `treatment` shadows the argument
  # holding that column's NAME and get() receives a vector instead of a
  # string: "invalid first argument" for a numeric column, "first argument
  # has length > 1" for a character one. Ordinary analysis frames carry
  # columns with exactly these names.
  # A row without an outcome still says what the policy was, so it stays until
  # the leads and lags are built.
  # eventstudyr's two checks, with its messages (EventStudy.R:204-207).
  if (!is.numeric(dt[[time]]))
    stop("timevar column in dataset should be numeric.")
  if (any(dt[[time]] %% 1 != 0, na.rm = TRUE))
    stop("timevar column in dataset should be a vector of integers.")
  .didgpu_keep <- !is.na(dt[[id]]) & !is.na(dt[[time]])
  dt <- dt[.didgpu_keep]
  # Numeric unit ids as 1, 2, ... in sorted order: paste(), tapply() and factor()
  # keep 15 significant digits, so ids such as 1e15 + 1 and 1e15 + 2 were
  # one unit (a false "do not uniquely identify" stop).
  data.table::set(dt, j = id, value = .exact_id(dt[[id]]))
  # eventstudyr's checks on the panel, with its messages.
  n_keys <- nrow(unique(data.table::data.table(dt[[id]], dt[[time]])))
  if (n_keys != length(unique(dt[[id]])) * length(unique(dt[[time]])))
    warning("Dataset is unbalanced.", call. = FALSE)
  if (n_keys != nrow(dt))
    stop("idvar-timevar pairs do not uniquely identify all rows in the data.")
  holes <- tapply(dt[[time]], dt[[id]], function(v) any(diff(sort(v)) != 1))
  if (any(holes, na.rm = TRUE))
    warning("Note: gaps of more than one unit in the time variable '", time,
            "' were detected. Treating these as gaps in the panel dimension.",
            call. = FALSE)
  if (pre + overidpre + post + overidpost > diff(range(dt[[time]])) - 1)
    stop("overidpre + pre + post + overidpost cannot exceed the data window.")
  for (tag in c("_fd", "_lead", "_lag"))
    if (any(grepl(paste0(policy, tag), names(df))))
      warning("Variables starting with ", policy, tag,
              " should be reserved for usage by eventstudyr.", call. = FALSE)
  des <- .fhs_build_design(dt, id, time, policy,
                           pre, post, overidpre, overidpost, normalize)
  dt <- des$dt; terms <- des$terms
  static <- pre + overidpre + post + overidpost == 0L
  if (static && estimator == "FHS")
    stop("static model is not compatible with FHS estimator.")
  if (!static && length(terms) <= 1L)
    stop("str_policy_vars must have more than one variable with static = FALSE.")

  # FHS: pick the proxyIV (strongest first-stage lead) if unspecified.
  if (estimator == "FHS" && is.null(proxyIV)) {
    fd_leads <- grep(paste0("^", policy, "_fd_lead"), names(dt), value = TRUE)
    fd_leads <- fd_leads[fd_leads %in% terms]
    bestF <- -Inf
    for (v in fd_leads) {
      sub <- as.data.frame(dt)[!is.na(dt[[proxy]]) & !is.na(dt[[v]]), ]
      fm <- stats::lm(stats::reformulate(v, proxy), data = sub)
      Fv <- tryCatch(summary(fm)$fstatistic[["value"]], error = function(e) NA_real_)
      if (is.finite(Fv) && Fv > bestF) { bestF <- Fv; proxyIV <- v }
    }
    if (is.null(proxyIV)) stop("proxyIV must be specified when estimator is FHS.")
    if (isTRUE(verbose)) {
      message("Defaulting to strongest lead of differenced policy variable: proxyIV = ",
              proxyIV, ". To specify a different proxyIV use the proxyIV argument.")
    }
  }

  # Assemble the modelling columns and drop rows with any NA (matches the
  # reference's listwise deletion at panel edges).
  exog <- terms
  if (estimator == "FHS") exog <- terms[terms != proxyIV]
  used <- c(outcome, exog, if (estimator == "FHS") c(proxy, proxyIV))
  used <- unique(used)
  .didgpu_keep <- stats::complete.cases(dt[, used, with = FALSE])
  mdt <- dt[.didgpu_keep]
  if (nrow(mdt) == 0L) stop("no complete rows after building leads/lags.")

  g_idx <- as.integer(factor(.exact_id(mdt[[id]])))
  t_idx <- as.integer(factor(mdt[[time]]))
  cl    <- mdt[[cluster_col]]

  # Two-way FE absorption via the shared iterative demeaner.
  Mcols <- c(outcome, exog, if (estimator == "FHS") c(proxy, proxyIV))
  M <- as.matrix(mdt[, Mcols, with = FALSE])
  Md <- .twfe_demean(M, g_idx, t_idx, tol = tol, max_iter = max_iter)
  yd <- Md[, 1L]
  n_obs <- nrow(Md)
  n_units <- length(unique(g_idx)); n_times <- length(unique(t_idx))

  # Collinear columns are dropped, and their coefficients reported as NA, as
  # estimatr (which eventstudyr calls) does: .estimatr_keep() is its rule.
  if (estimator == "OLS") {
    coef_names <- exog
    X <- Md[, exog, drop = FALSE]
    kp <- .estimatr_keep(X)
    X <- X[, kp, drop = FALSE]
    beta <- rep(NA_real_, length(coef_names)); se <- beta
    if (length(kp)) {
      XtXi <- solve(crossprod(X))
      b <- as.numeric(XtXi %*% crossprod(X, yd))
      resid <- as.numeric(yd - X %*% b)
      kpar <- ncol(X) + n_units + (n_times - 1L)
      V <- .fhs_cluster_vcov(XtXi, X, resid, cl, n_obs, kpar)
      beta[kp] <- b; se[kp] <- sqrt(pmax(diag(V), 0))
    }
  } else {
    coef_names <- c(exog, proxy)
    Xe <- Md[, exog, drop = FALSE]
    X  <- cbind(Xe, proxy = Md[, proxy])       # regressors (proxy endogenous)
    Z  <- cbind(Xe, proxyIV = Md[, proxyIV])   # instruments (proxyIV excluded)
    # estimatr::iv_robust: the first stage drops collinear instruments, the
    # second collinear columns of the fitted regressors.
    Z <- Z[, .estimatr_keep(Z), drop = FALSE]
    PZX <- if (ncol(Z)) Z %*% solve(crossprod(Z), crossprod(Z, X)) else 0 * X
    kp <- .estimatr_keep(PZX)
    X <- X[, kp, drop = FALSE]; PZX <- PZX[, kp, drop = FALSE]
    beta <- rep(NA_real_, length(coef_names)); se <- beta
    if (length(kp)) {
      bread <- solve(crossprod(X, PZX))       # (X'P_Z X)^-1
      b <- as.numeric(bread %*% crossprod(PZX, yd))
      resid <- as.numeric(yd - X %*% b)
      # estimatr's Stata-type covariance counts every fixed effect; fixest's
      # default (which eventstudyr's kernel = "fixest" FHS fit uses) leaves
      # out the unit effects, nested in the unit clusters.
      kpar <- if (kernel == "fixest") ncol(X) + n_times
              else ncol(X) + n_units + (n_times - 1L)
      V <- .fhs_cluster_vcov(bread, PZX, resid, cl, n_obs, kpar)
      # eventstudyr's EventStudyFHS() rescales estimatr's Stata-type IV
      # covariance by (N - n - K + 1) / (N - K), n clusters and K = time
      # effects + regressors, "to have SE line up w/ STATA" (its commit).
      n_cl <- length(unique(cl)); K <- n_times + ncol(X)
      V <- V * (n_obs - n_cl - K + 1) / (n_obs - K)
      beta[kp] <- b; se[kp] <- sqrt(pmax(diag(V), 0))
    }
  }

  names(beta) <- names(se) <- coef_names
  z975 <- stats::qnorm(0.975)
  cmat <- cbind(Estimate = beta, SE = se,
                LB.CI = beta - z975 * se, UB.CI = beta + z975 * se)
  rownames(cmat) <- coef_names

  out <- structure(list(
    coefficients = cmat, estimator = estimator, proxyIV = proxyIV,
    norm_col = des$norm_col,
    args = list(outcome = outcome, policy = policy, id = id, time = time,
                proxy = proxy, pre = pre, post = post, overidpre = overidpre,
                overidpost = overidpost, normalize = normalize,
                cluster = cluster_col, n_obs = n_obs, n_units = n_units)
  ), class = c("didgpu_freyaldenhoven_result", "list"))
  if (verbose) print(out)
  invisible(out)
}


#' Print method for didgpu_freyaldenhoven_result
#' @param x A `didgpu_freyaldenhoven_result`.
#' @param ... Unused.
#' @return `x`, invisibly.
#' @export
print.didgpu_freyaldenhoven_result <- function(x, ...) {
  cat(sprintf("Freyaldenhoven-Hansen-Shapiro (2019) event study [%s]\n",
              x$estimator))
  cat(sprintf("  %d obs, %d units; normalized term: %s",
              x$args$n_obs, x$args$n_units, x$norm_col))
  if (x$estimator == "FHS")
    cat(sprintf("; proxy = %s, proxyIV = %s", x$args$proxy, x$proxyIV))
  cat("\n\n")
  print(round(x$coefficients, 5))
  if (x$estimator == "OLS")
    cat("\n  OLS = plain TWFE event study (no confound correction).\n")
  else
    cat("\n  FHS: proxy instrumented to purge a pre-trend confound.\n")
  invisible(x)
}
