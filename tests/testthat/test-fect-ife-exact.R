# The interactive-fixed-effects fit must be the least-squares one on the
# control cells. It used to set the treated cells to zero in the factor step.
factor_panel <- function(n, np, noise, seed) {
  set.seed(seed)
  f <- matrix(rnorm(np * 2), np); l <- matrix(rnorm(n * 2), n)
  g <- sample(c(rep(0, n / 2), sample((np %/% 2):(np - 3), n / 2, TRUE)))
  d <- expand.grid(t = seq_len(np), id = seq_len(n))
  d$D <- as.integer(g[d$id] > 0 & d$t >= g[d$id])
  d$Y <- rnorm(n)[d$id] + rnorm(np)[d$t] + rowSums(l[d$id, ] * f[d$t, ]) +
    d$D + rnorm(nrow(d), 0, noise)
  d
}
ife <- function(d, tol) suppressWarnings(didgpu_fect(
  d, "Y", "id", "t", "D", method = "ife", r = 2L, tol = tol,
  max_iter = 100000L, bootstrap_reps = 0L, verbose = FALSE))$results$ATE[1, 1]

test_that("ife recovers the effect exactly when the model is exact", {
  expect_equal(ife(factor_panel(60, 20, 0, 1), 1e-9), 1, tolerance = 1e-6)
  d <- factor_panel(60, 20, 0, 2)
  set.seed(1); d <- d[-sample(which(d$D == 0), 40), ]   # missing rows
  expect_equal(ife(d, 1e-9), 1, tolerance = 1e-6)
})

test_that("ife matches fect", {
  skip_if_not_installed("fect")
  for (s in 1:3) {
    d <- factor_panel(60, 20, 0.5, s)
    ref <- suppressMessages(suppressWarnings(fect::fect(
      Y ~ D, data = d, index = c("id", "t"), method = "ife", r = 2,
      force = "two-way", CV = FALSE, se = FALSE, tol = 1e-8,
      max.iteration = 1e5)))
    expect_equal(ife(d, 1e-8), unname(ref$att.avg), tolerance = 1e-6)
  }
})
