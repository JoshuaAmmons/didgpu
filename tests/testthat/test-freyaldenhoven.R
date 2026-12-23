# Tests for didgpu_freyaldenhoven() — FHS (2019) pre-event proxy event study.

make_fhs_panel <- function(seed = 1L, nU = 80L, Tn = 24L) {
  set.seed(seed)
  d <- data.frame(id = rep(1:nU, each = Tn), t = rep(1:Tn, times = nU))
  # Adoption spread widely across interior periods (+ ~25% never-treated) so
  # the lead/lag endpoint design has ample variation after FE absorption.
  adopt <- sample(c(rep(Inf, nU %/% 4L),
                    sample(6:20, nU - nU %/% 4L, replace = TRUE)))
  d$z <- as.integer(d$t >= adopt[d$id])
  eta <- rnorm(nU)[d$id] + 0.2 * d$t                  # confound (trends)
  d$x <- eta + rnorm(nrow(d), 0, 0.3)                 # proxy responds to confound
  d$y <- rnorm(nU)[d$id] + 0.1 * d$t + 0.5 * d$z + 0.4 * eta + rnorm(nrow(d), 0, 0.3)
  d
}

test_that("OLS returns the expected first-difference event-study term set", {
  d <- make_fhs_panel()
  r <- didgpu_freyaldenhoven(d, "y", "z", "id", "t", estimator = "OLS",
                             pre = 0, post = 3, verbose = FALSE)
  expect_s3_class(r, "didgpu_freyaldenhoven_result")
  expect_true(all(c("Estimate", "SE", "LB.CI", "UB.CI") %in% colnames(r$coefficients)))
  nm <- rownames(r$coefficients)
  expect_true(all(c("z_lead3", "z_fd_lead2", "z_fd", "z_fd_lag1", "z_lag4") %in% nm))
  expect_false("z_fd_lead1" %in% nm)            # normalized out
  expect_true(all(is.finite(r$coefficients[, "Estimate"])))
})

test_that("FHS adds the proxy, auto-selects an instrument, drops it from regressors", {
  d <- make_fhs_panel()
  r <- didgpu_freyaldenhoven(d, "y", "z", "id", "t", estimator = "FHS",
                             proxy = "x", pre = 0, post = 3, verbose = FALSE)
  expect_true("x" %in% rownames(r$coefficients))
  expect_match(r$proxyIV, "^z_fd_lead")
  expect_false(r$proxyIV %in% rownames(r$coefficients))
})

test_that("FHS requires a proxy", {
  d <- make_fhs_panel()
  expect_error(
    didgpu_freyaldenhoven(d, "y", "z", "id", "t", estimator = "FHS", verbose = FALSE),
    "proxy")
})

test_that("print runs and returns invisibly", {
  d <- make_fhs_panel()
  r <- didgpu_freyaldenhoven(d, "y", "z", "id", "t", estimator = "OLS",
                             pre = 0, post = 3, verbose = FALSE)
  expect_output(print(r), "Freyaldenhoven")
  expect_identical(withVisible(print(r))$visible, FALSE)
})

# Primary correctness check: event-study coefficients match eventstudyr's
# OLS and FHS to numerical precision (skipped where eventstudyr is absent).
test_that("matches eventstudyr OLS + FHS coefficients and SEs when available", {
  skip_if_not_installed("eventstudyr")
  d <- as.data.frame(eventstudyr::example_data)
  cfgs <- list(list("OLS", "y_base", 0, 3, 3, 1, -1), list("FHS", "y_base", 0, 3, 3, 1, -1),
               list("OLS", "y_r", 2, 2, 1, 2, -1),   # normalize = -1 moves to -3
               list("FHS", "y_jump_m", 1, 2, 1, 1, -1),
               list("FHS", "y_smooth_m", 2, 1, 2, 0, -2),
               list("OLS", "y_jump_m", 1, 4, 2, 2, 2))
  for (cf in cfgs) {
    names(cf) <- c("est", "y", "pre", "post", "oip", "oipost", "norm")
    es_args <- list(estimator = cf$est, data = d, outcomevar = cf$y,
                    policyvar = "z", idvar = "id", timevar = "t",
                    pre = cf$pre, post = cf$post, overidpre = cf$oip,
                    overidpost = cf$oipost, normalize = cf$norm, kernel = "estimatr")
    if (cf$est == "FHS") es_args$proxy <- "x_r"
    es <- suppressMessages(suppressWarnings(do.call(eventstudyr::EventStudy, es_args)))
    ref <- stats::coef(es$output); ref_se <- sqrt(diag(stats::vcov(es$output)))
    our_args <- list(df = d, outcome = cf$y, policy = "z", id = "id", time = "t",
                     estimator = cf$est, pre = cf$pre, post = cf$post,
                     overidpre = cf$oip, overidpost = cf$oipost,
                     normalize = cf$norm, verbose = FALSE)
    if (cf$est == "FHS") our_args$proxy <- "x_r"
    ours <- suppressWarnings(do.call(didgpu_freyaldenhoven, our_args))$coefficients
    lbl <- paste(unlist(cf), collapse = " ")
    expect_setequal(rownames(ours), names(ref))
    expect_equal(unname(ours[names(ref), "Estimate"]), unname(ref),
                 tolerance = 1e-8, label = lbl)
    expect_equal(unname(ours[names(ref), "SE"]), unname(ref_se[names(ref)]),
                 tolerance = 1e-8, label = paste(lbl, "SE"))
  }
  expect_warning(didgpu_freyaldenhoven(d, "y_base", "z", "id", "t", pre = 2,
                                       post = 2, normalize = -1, verbose = FALSE),
                 "coefficient at -3 was selected to be normalized")
  expect_error(didgpu_freyaldenhoven(d, "y_base", "z", "id", "t", estimator = "FHS",
                                     proxy = "x_r", pre = 0, overidpre = 0,
                                     verbose = FALSE),
               "proxyIV must be specified explicitly")
})

test_that("collinear event-study terms are NA, as estimatr reports them, not rounding noise", {
  # Five periods leave two once the leads and lags are taken: not enough to
  # identify every term. estimatr (behind eventstudyr) drops the collinear
  # columns, left to right, and reports them NA; so does didgpu.
  # eventstudyr fits with estimatr; its rule for collinear columns is that of
  # estimatr 2.1.0.
  has_ref <- requireNamespace("eventstudyr", quietly = TRUE) &&
    isTRUE(tryCatch(utils::packageVersion("estimatr") >= "2.1.0",
                    error = function(e) FALSE))
  n_na <- 0L
  for (s in 1:40) {
    set.seed(s); n <- 30
    g <- sample(c(0, 2, 3, 5), n, TRUE)
    d <- data.frame(id = rep(seq_len(n), each = 5), t = rep(1:5, n))
    d$z <- as.integer(g[d$id] > 0 & d$t >= g[d$id])
    d$y <- rnorm(n)[d$id] + d$z + rnorm(nrow(d))
    r <- suppressWarnings(didgpu_freyaldenhoven(d, "y", "z", "id", "t", pre = 0L,
           post = 1L, overidpre = 1L, verbose = FALSE))$coefficients
    n_na <- n_na + any(is.na(r[, "Estimate"]))
    expect_true(all(is.na(r[, "Estimate"]) == is.na(r[, "SE"])))
    expect_true(all(abs(r[, "Estimate"]) < 50, na.rm = TRUE))
    if (has_ref) {
      es <- suppressMessages(suppressWarnings(eventstudyr::EventStudy(
        estimator = "OLS", data = d, outcomevar = "y", policyvar = "z",
        idvar = "id", timevar = "t", pre = 0, post = 1, overidpre = 1)))$output
      cf <- stats::coef(es)
      expect_identical(is.na(unname(r[names(cf), "Estimate"])), is.na(unname(cf)))
      expect_equal(unname(r[names(cf), "Estimate"]), unname(cf), tolerance = 1e-8)
      se <- sqrt(diag(stats::vcov(es)))
      k <- names(cf)[!is.na(cf)]
      expect_equal(unname(r[k, "SE"]), unname(se[k]), tolerance = 1e-8)
    }
  }
  expect_gt(n_na, 0L)
  # The same for didgpu_twfe(): everyone switches in period 3, so the lag is
  # the treatment less a period effect.
  d <- expand.grid(t = 1:4, id = 1:20); d$D <- as.integer(d$t >= 3)
  set.seed(1); d$Y <- rnorm(80)
  expect_error(didgpu_twfe(d, "Y", "id", "t", "D", effects = 2L, verbose = FALSE),
               "rank-deficient")
})

test_that("kernel = 'fixest' gives eventstudyr's fixest-kernel standard errors", {
  skip_if_not_installed("eventstudyr")
  skip_if_not_installed("fixest")
  d <- as.data.frame(eventstudyr::example_data)
  for (cf in list(c(0, 3, 3, 1), c(1, 2, 1, 1), c(2, 2, 2, 2))) for (est in c("OLS", "FHS")) {
    a <- list(estimator = est, data = d, outcomevar = "y_base", policyvar = "z",
              idvar = "id", timevar = "t", pre = cf[1], post = cf[2],
              overidpre = cf[3], overidpost = cf[4], kernel = "fixest")
    if (est == "FHS") a$proxy <- "x_r"
    es <- suppressMessages(suppressWarnings(do.call(eventstudyr::EventStudy, a)))$output
    ref <- stats::coef(es); se <- sqrt(diag(stats::vcov(es)))
    names(ref) <- names(se) <- sub("^fit_", "", names(ref))
    ours <- suppressWarnings(didgpu_freyaldenhoven(d, "y_base", "z", "id", "t",
      estimator = est, proxy = if (est == "FHS") "x_r", pre = cf[1], post = cf[2],
      overidpre = cf[3], overidpost = cf[4], kernel = "fixest",
      verbose = FALSE))$coefficients
    lbl <- paste(est, paste(cf, collapse = ","))
    expect_equal(unname(ours[names(ref), "Estimate"]), unname(ref), tolerance = 1e-8, label = lbl)
    expect_equal(unname(ours[names(ref), "SE"]), unname(se), tolerance = 1e-8, label = paste(lbl, "SE"))
  }
})
