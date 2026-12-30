# Long regression tests: they run in the full local check (NOT_CRAN=true)
# but take too long for CRAN's check-time budget.
skip_on_cran()

# didgpu() against the fixes 'DIDmultiplegtDYN' made on GitHub on 18 December
# 2026 (commit bbaa6d5), on CRAN since 2.4.2. The stored numbers come from
# that version (commit c20b1d0, the same code as 2.4.2). 2.4.1 gives a smaller placebo N (0 with
# switchers = "out"), and wrong off-diagonal entries in coef$vcov.

dyn_gh_panel <- function() {
  set.seed(11)
  n <- 60; np <- 7
  d <- expand.grid(id = 1:n, t = 1:np)
  g <- sample(c(0, 3:6), n, TRUE)
  s <- ifelse(seq_len(n) %% 3 == 0, -1, 1)   # every third unit switches down
  d$D <- 1 + s[d$id] * as.numeric(g[d$id] > 0 & d$t >= g[d$id])
  d$Y <- rnorm(n)[d$id] + 0.2 * d$t + 0.5 * d$D + rnorm(nrow(d))
  d
}

dyn_gh_fit <- function(...) {
  suppressMessages(didgpu(dyn_gh_panel(), "Y", "id", "t", "D",
                          effects = 2, placebo = 2, graph_off = TRUE,
                          backend = "r", ...))
}

test_that("placebo N counts comparisons for both directions", {
  m <- dyn_gh_fit()
  expect_equal(unname(m$results$Placebos[, "N"]), c(167, 82))
  expect_equal(unname(m$results$Placebos[, "Switchers"]), c(50, 40))
  o <- dyn_gh_fit(switchers = "out")
  expect_equal(unname(o$results$Placebos[, "N"]), c(133, 56))
  expect_equal(unname(o$results$Placebos[, "Switchers"]), c(16, 14))
})

test_that("coef$vcov is the covariance of the estimates", {
  m <- dyn_gh_fit()
  V <- unname(as.matrix(m$coef$vcov))
  ref <- matrix(c(0.037380863, 0.0132730841, 0.0147063997, 0.017266856,
                  0.0132730841, 0.0312883133, 0.0062736039, 0.0198339328,
                  0.0147063997, 0.0062736039, 0.0290350219, 0.0237728826,
                  0.017266856, 0.0198339328, 0.0237728826, 0.0582288894),
                4L, 4L)
  expect_equal(V, ref, tolerance = 1e-7)
  expect_equal(rownames(m$coef$vcov),
               c("Effect_1", "Effect_2", "Placebo_1", "Placebo_2"))
  expect_true(all(eigen(V, only.values = TRUE)$values > 0))
  se <- c(m$results$Effects[, "SE"], m$results$Placebos[, "SE"])
  expect_equal(sqrt(diag(V)), unname(se), tolerance = 1e-10)
})

test_that("effects_equal gives NA when there is nothing to compare", {
  one <- dyn_gh_fit(effects_equal = TRUE)
  expect_true("p_equality_effects" %in% names(one$results))
  m1 <- suppressMessages(didgpu(dyn_gh_panel(), "Y", "id", "t", "D",
                                effects = 1, effects_equal = TRUE,
                                graph_off = TRUE, backend = "r"))
  expect_identical(m1$results$p_equality_effects, NA_real_)
  m2 <- dyn_gh_fit(effects_equal = "2, 4")
  expect_identical(m2$results$p_equality_effects, NA_real_)
})

# A switcher whose trends_nonparam value is missing on its switch row: the
# reference drops that row, adds it back when it balances the panel, and keeps
# the group through it in the controls part of the variance, in a cluster of
# its own (missing) if there is a cluster. Standard errors from the reference.
test_that("controls with a missing trends_nonparam value: standard errors", {
  d <- readRDS(test_path("fixtures", "na-trends-nonparam.rds"))
  fit <- function(...) {
    r <- suppressWarnings(suppressMessages(didgpu(
      d, "Y", "id", "t", "D", effects = 1, placebo = 2, controls = "x",
      trends_nonparam = "tn", graph_off = TRUE, backend = "r", ...)))$results
    unname(c(r$Effects[, "SE"], r$Placebos[, "SE"]))
  }
  expect_equal(fit(), c(0.0783802037102, 0.100571282771), tolerance = 1e-10)
  expect_equal(fit(cluster = "st"), c(0.0680116031317, 0.107197740686),
               tolerance = 1e-10)
})

# HonestDiD run on the reference's own coef$b and coef$vcov (placebos oldest
# first, then effects; the placebos are Y(F-1-l) - Y(F-1), as event-study
# coefficients before treatment are) gives these bounds.
test_that("didgpu_honest_did() on a didgpu() fit: HonestDiD on the reference", {
  skip_if_not_installed("HonestDiD")
  m <- dyn_gh_fit()
  expect_equal(as.numeric(m$coef$b),
               c(0.667215842, 0.2148713181, 0.1953388264, -0.2061528121),
               tolerance = 1e-8)
  rm <- didgpu_honest_did(m, event_post = 1, method = "RM", Mbar = c(0, 1))
  expect_equal(rm$lb, c(0.2903022704, -0.2128883316), tolerance = 1e-6)
  expect_equal(rm$ub, c(1.041217477, 1.513442503), tolerance = 1e-6)
  sm <- didgpu_honest_did(m, event_post = 2, method = "M", Mbar = c(0, 0.1))
  expect_equal(sm$lb, c(-0.5500468751, -0.6356090673), tolerance = 1e-6)
  expect_equal(sm$ub, c(0.8380859482, 1.2552271879), tolerance = 1e-6)
})
