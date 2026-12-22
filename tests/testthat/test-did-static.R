# Tests for didgpu_did_static() — dCDH (2020) DID_M instantaneous estimator.

test_that("DID_M matches a hand-computed value", {
  # 4 units x 3 periods. At t3: switch-in dY=3 vs stay0 dY=1 -> DID+=2;
  # switch-out dY=0 vs stay1 dY=1 -> DID-=1. DID_M = (2+1)/2 = 1.5.
  d <- data.frame(
    Y = c(1, 2, 5,  1, 2, 3,  4, 5, 5,  4, 5, 6),
    unit = rep(1:4, each = 3), period = rep(1:3, times = 4),
    D = c(0, 0, 1,  0, 0, 0,  1, 1, 0,  1, 1, 1))
  r <- didgpu_did_static(d, "Y", "unit", "period", "D",
                         bootstrap_reps = 0L, verbose = FALSE)
  expect_s3_class(r, "didgpu_did_static_result")
  expect_equal(r$did, 1.5, tolerance = 1e-10)
  expect_equal(r$n_switchers, 2)
})

test_that("a single absorbing switch reduces to the 2x2 DiD", {
  d <- data.frame(Y = c(1, 4, 2, 3), unit = c(1, 1, 2, 2),
                  period = c(1, 2, 1, 2), D = c(0, 1, 0, 0))
  r <- didgpu_did_static(d, "Y", "unit", "period", "D",
                         bootstrap_reps = 0L, verbose = FALSE)
  expect_equal(r$did, (4 - 1) - (3 - 2), tolerance = 1e-10)   # 2
})

test_that("switch-OUT direction is handled (reversible treatment)", {
  # unit 1 stays treated (control), unit 2 switches out 1->0.
  # DID- = stay1 dY - switchout dY = (6-5) - (3-5) = 3.
  d <- data.frame(Y = c(5, 6, 5, 3), unit = c(1, 1, 2, 2),
                  period = c(1, 2, 1, 2), D = c(1, 1, 1, 0))
  r <- didgpu_did_static(d, "Y", "unit", "period", "D",
                         bootstrap_reps = 0L, verbose = FALSE)
  expect_equal(r$did, (6 - 5) - (3 - 5), tolerance = 1e-10)   # 3
})

test_that("result structure + cluster bootstrap SE", {
  set.seed(1); nU <- 60L; Tn <- 6L
  d <- data.frame(unit = rep(1:nU, each = Tn), period = rep(1:Tn, times = nU))
  d$D <- as.integer(stats::runif(nrow(d)) < 0.4)            # non-absorbing on/off
  d$Y <- rnorm(nU)[d$unit] + 0.1 * d$period + 0.7 * d$D + rnorm(nrow(d), 0, 0.3)
  r <- didgpu_did_static(d, "Y", "unit", "period", "D",
                         bootstrap_reps = 40L, seed = 2L, verbose = FALSE)
  expect_true(is.finite(r$did))
  expect_true(is.finite(r$se) && r$se > 0)
  expect_length(r$ci, 2L)
  expect_true(all(c("time", "n_switch_in", "n_switch_out", "did_in", "did_out")
                  %in% names(r$per_period)))
})

test_that("weighted DID_M respects observation weights", {
  # Two switch-in units at t2 with different dY; weight one heavily.
  d <- data.frame(
    Y = c(0, 2,  0, 6,  0, 0,  0, 0),         # u1 dY=2, u2 dY=6, stay0 u3/u4 dY=0
    unit = rep(1:4, each = 2), period = rep(1:2, times = 4),
    D = c(0, 1,  0, 1,  0, 0,  0, 0),
    w = c(3, 3,  1, 1,  1, 1,  1, 1))
  r <- didgpu_did_static(d, "Y", "unit", "period", "D", weight = "w",
                         bootstrap_reps = 0L, verbose = FALSE)
  # weighted mean dY of switchers = (3*2 + 1*6)/4 = 3; stay0 dY = 0 -> DID_M=3.
  expect_equal(r$did, 3, tolerance = 1e-10)
})

test_that("a multi-valued treatment: DiDs over treatment changes", {
  # From level 0: unit 1 goes to 2 (dY 3), unit 2 stays (dY 1).
  # From level 1: unit 3 goes to 0 (dY -2), unit 4 stays (dY 0).
  # numerator 1 * (3 - 1) + 1 * (0 - (-2)) = 4; denominator 2 + 1 = 3.
  d <- data.frame(unit = rep(1:4, each = 2), period = rep(1:2, 4),
                  D = c(0, 2, 0, 0, 1, 0, 1, 1),
                  Y = c(0, 3, 0, 1, 0, -2, 0, 0))
  r <- didgpu_did_static(d, "Y", "unit", "period", "D",
                         bootstrap_reps = 0L, verbose = FALSE)
  expect_equal(r$did, 4 / 3)
  expect_equal(r$n_switchers, 2)
})

test_that("errors on a non-finite treatment", {
  d <- data.frame(Y = 1:4, unit = c(1, 1, 2, 2), period = c(1, 2, 1, 2),
                  D = c(0, Inf, 0, 1))
  expect_error(didgpu_did_static(d, "Y", "unit", "period", "D", verbose = FALSE),
               "finite")
})

test_that("print runs and returns invisibly", {
  d <- data.frame(Y = c(1, 4, 2, 3), unit = c(1, 1, 2, 2),
                  period = c(1, 2, 1, 2), D = c(0, 1, 0, 0))
  r <- didgpu_did_static(d, "Y", "unit", "period", "D",
                         bootstrap_reps = 0L, verbose = FALSE)
  expect_output(print(r), "DID_M")
  expect_identical(withVisible(print(r))$visible, FALSE)
})

# Cross-check against the reference DID_M when DIDmultiplegt is installed
# (skipped in CI / on machines without it).
#
# DIDmultiplegt 2.1.0 imports lag() from stats rather than dplyr, so every
# first difference x - lag(x) it takes is 0: its old mode finds no switcher
# and returns NaN, on its own wagepan_mgt example too. The test points that
# import at dplyr's lag() -- dplyr's namespace is where DIDmultiplegt's
# lead() comes from -- for the duration of the call.
.ref_did_m <- function(...) {
  ie <- parent.env(asNamespace("DIDmultiplegt"))
  lag_ok <- get("lag", envir = environment(get("lead", envir = ie)))
  if (!identical(get("lag", envir = ie), lag_ok)) {
    old <- get("lag", envir = ie)
    unlockBinding("lag", ie)
    assign("lag", lag_ok, envir = ie)
    on.exit({ assign("lag", old, envir = ie); lockBinding("lag", ie) })
  }
  suppressMessages(DIDmultiplegt::did_multiplegt(mode = "old", ...))
}

test_that("matches DIDmultiplegt::did_multiplegt DID_M when available", {
  skip_if_not_installed("DIDmultiplegt")
  set.seed(11); nU <- 100L; Tn <- 6L
  d <- data.frame(unit = rep(1:nU, each = Tn), period = rep(1:Tn, times = nU))
  d$D <- as.integer(stats::runif(nrow(d)) < 0.45)
  d$Y <- rnorm(nU)[d$unit] + 0.1 * d$period + 0.8 * d$D + rnorm(nrow(d), 0, 0.4)
  ours <- didgpu_did_static(d, "Y", "unit", "period", "D",
                            bootstrap_reps = 0L, verbose = FALSE)
  ref <- .ref_did_m(d, "Y", "unit", "period", "D")
  expect_equal(ours$did, as.numeric(ref$effect), tolerance = 1e-12)
  expect_equal(ours$n_switchers, as.numeric(ref$N_switchers_effect))
  # and on the reference's own example
  wp <- get(utils::data("wagepan_mgt", package = "DIDmultiplegt",
                        envir = environment()))
  ours <- didgpu_did_static(wp, "lwage", "nr", "year", "union",
                            bootstrap_reps = 0L, verbose = FALSE)
  ref <- .ref_did_m(wp, "lwage", "nr", "year", "union")
  expect_equal(ours$did, as.numeric(ref$effect), tolerance = 1e-12)
  expect_equal(ours$n_switchers, as.numeric(ref$N_switchers_effect))  # a treatment taking three values, switching both ways
  d$D <- sample(0:2, nrow(d), TRUE)
  ours <- didgpu_did_static(d, "Y", "unit", "period", "D",
                            bootstrap_reps = 0L, verbose = FALSE)
  ref <- .ref_did_m(d, "Y", "unit", "period", "D")
  expect_equal(ours$did, as.numeric(ref$effect), tolerance = 1e-12)
  expect_equal(ours$n_switchers, as.numeric(ref$N_switchers_effect))  # several rows (individuals) per unit and period
  ind <- d[rep(seq_len(nrow(d)), sample(1:3, nrow(d), TRUE)), ]
  ind$Y <- ind$Y + rnorm(nrow(ind))
  ours <- didgpu_did_static(ind, "Y", "unit", "period", "D",
                            bootstrap_reps = 0L, verbose = FALSE)
  ref <- .ref_did_m(ind, "Y", "unit", "period", "D")
  expect_equal(ours$did, as.numeric(ref$effect), tolerance = 1e-12)
  expect_equal(ours$n_switchers, as.numeric(ref$N_switchers_effect))
})

test_that("several rows per unit and period form one cell", {
  # unit 1: two rows in period 2 with Y 2 and 4 (cell mean 3, weight 2)
  d <- data.frame(unit = c(1, 1, 1, 2, 2), period = c(1, 2, 2, 1, 2),
                  D = c(0, 1, 1, 0, 0), Y = c(0, 2, 4, 0, 1))
  r <- didgpu_did_static(d, "Y", "unit", "period", "D",
                         bootstrap_reps = 0L, verbose = FALSE)
  expect_equal(r$did, 3 - 1)
  expect_equal(r$n_switchers, 2)
})
