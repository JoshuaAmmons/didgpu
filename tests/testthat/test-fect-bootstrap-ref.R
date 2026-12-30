# didgpu_fect()'s bootstrap is fect's: the same replicates (treated, control
# and reversing units drawn separately, from the random-number stream fect
# gives each replicate on its default path), refitted as fect refits them.

.fb_panel <- function(seed, rev = FALSE) {
  set.seed(seed); N <- 26L; TT <- 10L
  d <- expand.grid(id = seq_len(N), t = seq_len(TT))
  g <- sample(c(Inf, 4:6), N, TRUE, prob = c(.4, .2, .2, .2))
  d$D <- as.integer(d$t >= g[d$id])
  if (rev) { off <- sample(which(g < Inf), 2); d$D[d$id %in% off & d$t >= TT - 1] <- 0 }
  d$Y <- stats::rnorm(N)[d$id] + stats::rnorm(TT)[d$t] +
    stats::rnorm(N)[d$id] * stats::rnorm(TT)[d$t] + d$D + stats::rnorm(nrow(d))
  d
}

test_that("bootstrap draws leave the session's random-number state as it was", {
  set.seed(3); before <- .Random.seed; k <- RNGkind()
  D <- matrix(c(0, 0, 1, 1,  0, 0, 0, 0,  0, 1, 1, 0), 4, 3)   # treated, control, reversing
  b <- didgpu:::.fect_boot_ids(D, matrix(1, 4, 3), 5L, 3L)
  expect_identical(.Random.seed, before); expect_identical(RNGkind(), k)
  expect_length(b, 3L)
  # a period no draw can cover: fect draws without end; didgpu stops
  expect_error(didgpu:::.fect_boot_ids(matrix(c(0, 0, 1, 0, 0, 0, 1, 1), 4, 2),
                                       matrix(1, 4, 2), 5L, 1L), "10,000 draws")
  expect_identical(.Random.seed, before)
})

test_that("fe, ife and mc bootstrap SEs are fect's, with and without reversals", {
  skip_on_cran()
  skip_if_not_installed("fect")
  q <- function(e) suppressMessages(suppressWarnings({utils::capture.output(v <- e); v}))
  for (rv in c(FALSE, TRUE)) {
    d <- .fb_panel(if (rv) 904L else 901L, rv)
    for (m in c("fe", "ife", "mc")) {
      set.seed(1)
      theirs <- q(fect::fect(Y ~ D, data = d, index = c("id", "t"), method = m, r = 1,
                             CV = (m == "mc"), se = TRUE, nboots = 12, seed = 4,
                             cores = 1, force = "two-way",
                             tol = 1e-5, max.iteration = 5000))   # fect 2.4.5's defaults, didgpu's
      set.seed(2)
      ours <- q(didgpu_fect(d, "Y", "id", "t", "D", method = m, r = 1L, effects = 3L,
                            bootstrap_reps = 12L, seed = 4L, verbose = FALSE))
      expect_equal(ours$results$ATE[1, 1], unname(theirs$att.avg), tolerance = 1e-8)
      expect_equal(ours$results$ATE[1, 2], unname(theirs$est.avg[1, "S.E."]), tolerance = 1e-8)
      i <- match(1:3, theirs$time)
      expect_equal(unname(ours$results$Effects[1:3, "SE"]),
                   unname(theirs$est.att[i, "S.E."]), tolerance = 1e-8)
    }
  }
})

test_that("a resumed mc bootstrap equals one run straight through", {
  skip_on_cran()
  d <- .fb_panel(907L)
  ck <- file.path(tempdir(), "fect_boot_resume"); unlink(ck, recursive = TRUE)
  on.exit(unlink(ck, recursive = TRUE), add = TRUE)
  f <- function(b, dir) suppressWarnings(didgpu_fect(d, "Y", "id", "t", "D", method = "mc",
    effects = 3L, bootstrap_reps = b, seed = 8L, verbose = FALSE, checkpoint_dir = dir))
  f(4L, ck); set.seed(99); resumed <- f(10L, ck)
  set.seed(5); straight <- f(10L, NULL)
  expect_equal(resumed$results$ATE, straight$results$ATE, tolerance = 1e-12)
})

test_that("mc without lambda stops as fect does when no unit can be cross-validated", {
  set.seed(5); N <- 20L; TT <- 8L
  d <- expand.grid(id = seq_len(N), t = seq_len(TT)); g <- sample(3:7, N, TRUE)
  d$D <- as.integer(d$t >= g[d$id]); d$Y <- stats::rnorm(nrow(d)) + d$D
  expect_error(suppressWarnings(didgpu_fect(d, "Y", "id", "t", "D", method = "mc",
    bootstrap_reps = 0L, verbose = FALSE)), "need >= min.T0 \\+ cv.nobs = 8")
  fit <- suppressWarnings(didgpu_fect(d, "Y", "id", "t", "D", method = "mc", lambda = 0.02,
    bootstrap_reps = 0L, verbose = FALSE))
  expect_true(is.finite(fit$results$ATE[1, 1]))
})

test_that("placebo bootstrap SEs are fect(placeboTest = TRUE, se = TRUE)'s", {
  skip_on_cran()
  skip_if_not_installed("fect")
  q <- function(e) suppressMessages(suppressWarnings({utils::capture.output(v <- e); v}))
  set.seed(3002); N <- 28L; TT <- 12L
  d <- expand.grid(id = seq_len(N), t = seq_len(TT))
  g <- sample(c(Inf, 7:9), N, TRUE, prob = c(.4, .2, .2, .2))
  d$D <- as.integer(d$t >= g[d$id])
  d$Y <- stats::rnorm(N)[d$id] + stats::rnorm(TT)[d$t] + d$D + stats::rnorm(nrow(d))
  for (m in c("fe", "mc")) {
    set.seed(1)
    theirs <- q(fect::fect(Y ~ D, data = d, index = c("id", "t"), method = m,
      lambda = if (m == "mc") 0.02, CV = FALSE, force = "two-way", se = TRUE,
      nboots = 12, seed = 7, cores = 1, min.T0 = if (m == "fe") 1 else 5,
      placeboTest = TRUE, placebo.period = c(-1, 0), tol = 1e-5, max.iteration = 5000))
    set.seed(2)
    ours <- q(didgpu_fect_placebo(d, "Y", "id", "t", "D", method = m,
      lambda = if (m == "mc") 0.02, n_placebos = 2L, bootstrap_reps = 12L, seed = 7L))
    i <- match(c(0, -1), theirs$time)
    expect_equal(ours$estimate, unname(theirs$att[i]), tolerance = 1e-8)
    expect_equal(ours$se, unname(theirs$est.att[i, "S.E."]), tolerance = 1e-8)
  }
})

test_that("a negative seed resamples every replicate (none is the point estimate)", {
  skip_on_cran()
  d <- .fb_panel(901L)
  ck <- file.path(tempdir(), "fect_negseed"); unlink(ck, recursive = TRUE)
  on.exit(unlink(ck, recursive = TRUE), add = TRUE)
  fit <- suppressWarnings(didgpu_fect(d, "Y", "id", "t", "D", method = "fe",
    bootstrap_reps = 4L, seed = -2L, verbose = FALSE, checkpoint_dir = ck))
  ate <- vapply(sort(list.files(file.path(ck, "cells"), full.names = TRUE)),
                function(f) readRDS(f)$ate, numeric(1))
  expect_false(any(ate[-1] == ate[1]))
  p <- didgpu_simulate_panel(n_units = 40L, n_periods = 6L, seed = 3L)
  ck2 <- file.path(tempdir(), "dyn_negseed"); unlink(ck2, recursive = TRUE)
  on.exit(unlink(ck2, recursive = TRUE), add = TRUE)
  suppressWarnings(didgpu(p, "Y", "unit", "period", "D", effects = 1L, bootstrap_reps = 4L,
    seed = -3L, graph_off = TRUE, backend = "r", checkpoint_dir = ck2))
  e1 <- vapply(sort(list.files(file.path(ck2, "cells"), full.names = TRUE)),
               function(f) readRDS(f)$effects[1], numeric(1))
  expect_false(any(e1[-1] == e1[1]))
})

test_that("a treated cell without an outcome is not a reversal in the bootstrap draws", {
  skip_on_cran()
  skip_if_not_installed("fect")
  q <- function(e) suppressMessages(suppressWarnings({utils::capture.output(v <- e); v}))
  d <- .fb_panel(911L)
  d$Y[which(d$D == 1)[3]] <- NA                        # row kept, D = 1
  set.seed(1)
  theirs <- q(fect::fect(Y ~ D, data = d, index = c("id", "t"), method = "fe",
                         se = TRUE, nboots = 12, seed = 4, cores = 1, force = "two-way",
                         tol = 1e-5, max.iteration = 5000))
  ours <- q(didgpu_fect(d, "Y", "id", "t", "D", method = "fe", effects = 3L,
                        bootstrap_reps = 12L, seed = 4L, verbose = FALSE))
  expect_equal(ours$results$ATE[1, 2], unname(theirs$est.avg[1, "S.E."]), tolerance = 1e-8)
})
