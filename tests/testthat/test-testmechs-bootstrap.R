# The bootstrap of the cell probabilities P(Y, M | D) and its GPU version.

test_that(".testmechs_bootstrap produces a B x dim_beta matrix with correct row sums per D-block", {
  set.seed(1L)
  n <- 600L
  d <- sample(c(0L, 1L), n, replace = TRUE)
  m <- sample(c(1L, 2L), n, replace = TRUE)
  y <- sample(c(1L, 2L, 3L), n, replace = TRUE)
  boot <- didgpu:::.testmechs_bootstrap(d, m, y, B = 20L,
                                          method = "nonparametric",
                                          seed = 1L, backend = "r")
  expect_equal(nrow(boot), 20L)
  expect_equal(ncol(boot), 2L * 2L * 3L)
  # Each per-D block should sum to roughly 1 in each row (it's a
  # joint distribution over Y, M | D).
  K  <- 2L; dy <- 3L
  for (b in 1L:5L) {
    block_0 <- boot[b, 1:(K * dy)]
    block_1 <- boot[b, (K * dy + 1L):(2L * K * dy)]
    expect_lt(abs(sum(block_0) - 1), 1e-10)
    expect_lt(abs(sum(block_1) - 1), 1e-10)
  }
})

test_that(".testmechs_bootstrap is deterministic given the same seed", {
  set.seed(1L)
  n <- 200L
  d <- sample(c(0L, 1L), n, replace = TRUE)
  m <- sample(c(1L, 2L), n, replace = TRUE)
  y <- sample(c(1L, 2L), n, replace = TRUE)
  b1 <- didgpu:::.testmechs_bootstrap(d, m, y, B = 5L, seed = 42L,
                                        backend = "r")
  b2 <- didgpu:::.testmechs_bootstrap(d, m, y, B = 5L, seed = 42L,
                                        backend = "r")
  expect_equal(b1, b2)
})

test_that(".testmechs_partial_density computes a correctly-sized beta vector", {
  set.seed(1L)
  n <- 1000L
  d <- sample(c(0L, 1L), n, replace = TRUE)
  m <- sample(seq_len(3L), n, replace = TRUE)
  y <- sample(seq_len(4L), n, replace = TRUE)
  out <- didgpu:::.testmechs_partial_density(d, m, y)
  # Length = 2 * K * d_y = 2 * 3 * 4 = 24.
  expect_equal(length(out$beta), 24L)
  expect_equal(out$K, 3L)
  expect_equal(out$d_y, 4L)
  # Each per-d block sums to 1 (it's a joint distribution over Y, M
  # conditional on D).
  block_d0 <- out$beta[1:(3L * 4L)]
  block_d1 <- out$beta[(3L * 4L + 1L):24L]
  expect_lt(abs(sum(block_d0) - 1), 1e-10)
  expect_lt(abs(sum(block_d1) - 1), 1e-10)
})
