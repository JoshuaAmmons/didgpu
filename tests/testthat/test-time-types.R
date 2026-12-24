# Time columns that are not integers. didgpu() numbers the periods as
# DIDmultiplegtDYN does (polars' dense rank): numbers, Dates and date-times by
# value, text by byte order, a factor by the byte order of its labels. A
# date-time column used to leave nothing to estimate. didgpu_cs() stops as did
# does on a time column that is not numeric; with a Date it counted event time
# in days.

.tt_panel <- function() {
  set.seed(4); n <- 80L; TT <- 10L
  g <- sample(c(0, 4:8), n, TRUE)
  d <- data.frame(id = rep(seq_len(n), each = TT), t = rep(seq_len(TT), n))
  d$D <- as.integer(g[d$id] > 0 & d$t >= g[d$id])
  d$Y <- stats::rnorm(n)[d$id] + 0.1 * d$t + d$D * (1 + 0.2 * d$t) +
    stats::rnorm(nrow(d))
  d
}
.tt_q <- function(e) suppressMessages(suppressWarnings({utils::capture.output(v <- e); v}))
.tt_fit <- function(p) .tt_q(didgpu(p, "Y", "id", "t", "D", effects = 3L,
  placebo = 2L, graph_off = TRUE, backend = "r"))$results$Effects

test_that("didgpu(): dates and date-times are periods in time order", {
  d <- .tt_panel(); e0 <- .tt_fit(d)
  for (tt in list(as.Date("2001-01-01") + 30 * d$t,
                  as.POSIXct("2001-01-01", tz = "UTC") + 86400 * 30 * d$t,
                  sprintf("%02d", d$t), factor(sprintf("%02d", d$t)))) {
    p <- d; p$t <- tt
    expect_identical(.tt_fit(p), e0)
  }
})

test_that("didgpu(): text and factor periods in byte order of their labels", {
  d <- .tt_panel()
  pc <- d; pc$t <- as.character(d$t)                # "10" comes before "2"
  pf <- d; pf$t <- factor(d$t, levels = 10:1)       # the level order is not used
  expect_identical(.tt_fit(pf), .tt_fit(pc))
  lab <- c("apr", "Aug", "dec", "Feb", "jan", "Jul", "jun", "Mar", "may", "nov")
  pm <- d; pm$t <- lab[d$t]                         # upper case first
  pn <- d; pn$t <- match(lab[d$t], sort(lab, method = "radix"))
  expect_identical(.tt_fit(pm), .tt_fit(pn))
  skip_on_cran()
  skip_if_not_installed("DIDmultiplegtDYN")
  skip_if_not_installed("polars")
  skip_if(utils::packageVersion("DIDmultiplegtDYN") < "2.4.2")
  suppressPackageStartupMessages(library(polars))
  for (p in list(pc, pf, pm, transform(d, t = as.POSIXct("2001-01-01", tz = "UTC") + 86400 * d$t))) {
    r <- .tt_q(DIDmultiplegtDYN::did_multiplegt_dyn(p, "Y", "id", "t", "D",
      effects = 3, placebo = 2, graph_off = TRUE))
    expect_equal(unname(.tt_fit(p)[, 1:2]), unname(r$results$Effects[, 1:2]),
                 tolerance = 1e-10)
  }
})

test_that("didgpu_cs(): a time column that is not numeric stops as did does", {
  d <- .tt_panel()
  for (tt in list(as.Date("2001-01-01") + 30 * d$t, as.character(d$t), factor(d$t))) {
    p <- d; p$t <- tt
    expect_error(didgpu_cs(p, "Y", "id", "t", "D", bootstrap_reps = 0L,
                           verbose = FALSE),
                 "The time variable 't' must be numeric. Please convert it.",
                 fixed = TRUE)
  }
  d$G <- as.character(ifelse(d$D > 0, 1, 0))
  expect_error(didgpu_cs(d, "Y", "id", "t", "D", first_treat = "G",
                         bootstrap_reps = 0L, verbose = FALSE),
               "The group variable 'G' must be numeric. Please convert it.",
               fixed = TRUE)
})

test_that("didgpu_twfe() and didgpu_freyaldenhoven() say what a time column must be", {
  d <- .tt_panel(); p <- d; p$t <- as.character(d$t)
  expect_error(didgpu_twfe(p, "Y", "id", "t", "D", verbose = FALSE),
               "`time` must be numeric, a Date or a date-time", fixed = TRUE)
  expect_error(didgpu_freyaldenhoven(p, "Y", "D", "id", "t", verbose = FALSE),
               "timevar column in dataset should be numeric.", fixed = TRUE)
  p$t <- d$t + 0.5
  expect_error(didgpu_freyaldenhoven(p, "Y", "D", "id", "t", verbose = FALSE),
               "timevar column in dataset should be a vector of integers.",
               fixed = TRUE)
  p <- d; p$t <- as.Date("2001-01-01") + d$t        # consecutive days: one apart
  expect_identical(didgpu_twfe(p, "Y", "id", "t", "D", effects = 2L,
                               verbose = FALSE)$results$Effects,
                   didgpu_twfe(d, "Y", "id", "t", "D", effects = 2L,
                               verbose = FALSE)$results$Effects)
})

test_that("didgpu_twfe(): a treatment that is not numeric or logical stops", {
  d <- .tt_panel()
  expect_identical(didgpu_twfe(transform(d, D = D > 0), "Y", "id", "t", "D",
                               verbose = FALSE)$results$Effects,
                   didgpu_twfe(d, "Y", "id", "t", "D", verbose = FALSE)$results$Effects)
  expect_error(didgpu_twfe(transform(d, D = factor(D)), "Y", "id", "t", "D",
                           verbose = FALSE),
               "`treatment` must be numeric or logical", fixed = TRUE)
})

test_that("didgpu_fect(): a factor time column is read by its labels, as fect does", {
  set.seed(5); n <- 70L; TT <- 11L; g <- sample(c(0, 3:8), n, TRUE)
  d <- data.frame(id = rep(seq_len(n), each = TT), t = rep(seq_len(TT), n))
  d$D <- as.integer(g[d$id] > 0 & d$t >= g[d$id])
  d$Y <- stats::rnorm(n)[d$id] + 0.1 * d$t + d$D * d$t / 2 + stats::rnorm(nrow(d))
  fit <- function(p) .tt_q(didgpu_fect(p, "Y", "id", "t", "D", method = "fe",
    effects = 3L, bootstrap_reps = 0L, verbose = FALSE))$results$Effects[, 1]
  pc <- d; pc$t <- as.character(d$t)
  pf <- d; pf$t <- factor(d$t, levels = TT:1)       # the level order is not used
  e <- fit(pc)
  expect_false(anyNA(e))
  expect_identical(fit(pf), e)
  skip_if_not_installed("fect")
  r <- .tt_q(fect::fect(Y ~ D, data = pf, index = c("id", "t"), method = "fe",
                        se = FALSE, force = "two-way"))
  expect_equal(unname(e), unname(r$att[match(1:3, r$time)]), tolerance = 1e-6)
})
