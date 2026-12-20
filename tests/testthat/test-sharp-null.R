# didgpu_test_sharp_null() against TestMechs::test_sharp_null(method = "CS").
# 'TestMechs' is on GitHub only, so its results are stored here (version 0.1.0,
# commit d95a999). The data use no random numbers.

.sn_data <- function(K, direct, n = 900) {
  i <- seq_len(n)
  u <- (i * 0.6180339887) %% 1
  v <- (i * 0.7548776662) %% 1
  w <- (i * 0.5698402910) %% 1
  D <- i %% 2
  M <- pmin(K - 1, floor(u * K) + (v < 0.35) * D)
  Y <- findInterval(w + 0.12 * M + direct * D, c(0.3, 0.6, 0.9))
  data.frame(D, M, Y, g = i %/% 6)
}

test_that("sharp null: the numbers of TestMechs", {
  skip_if_not_installed("quadprog")
  skip_if_not_installed("osqp")
  skip_if_not_installed("Rglpk")
  want <- read.table(text = "
    2 0    FALSE 0            0             1
    2 0    TRUE  0            0             1
    2 0.25 FALSE 56.76221226  7.814727903   2.888486971e-12
    2 0.25 TRUE  54.28996912  5.991464547   1.625859430e-12
    3 0    FALSE 0            16.91897760   1
    3 0    TRUE  0            16.91897760   1
    3 0.25 FALSE 23.42518927  7.814727903   3.292628010e-05
    3 0.25 TRUE  23.22784542  7.814727903   3.619916313e-05",
    col.names = c("K", "direct", "cluster", "stat", "cv", "pval"))
  for (r in seq_len(nrow(want))) {
    w <- want[r, ]
    o <- didgpu_test_sharp_null(.sn_data(w$K, w$direct), "D", "M", "Y",
                                cluster = if (w$cluster) "g")
    expect_equal(o$test_stat, w$stat, tolerance = 1e-5, info = paste("case", r))
    expect_equal(o$cv, w$cv, tolerance = 1e-6, info = paste("case", r))
    expect_equal(o$pval, w$pval, tolerance = 1e-6, info = paste("case", r))
    expect_equal(o$reject, w$stat > w$cv, info = paste("case", r))
  }
})

test_that("sharp null: rejects a direct effect, seldom a true null", {
  skip_if_not_installed("quadprog")
  share <- function(direct) {
    mean(vapply(1:60, function(s) {
      set.seed(s)
      D <- rbinom(800, 1, 0.5)
      M <- as.integer(runif(800) < 0.3 + 0.3 * D)
      Y <- rbinom(800, 1, 0.2 + 0.2 * M + direct * D)
      didgpu_test_sharp_null(data.frame(D, M, Y), "D", "M", "Y")$reject
    }, logical(1)))
  }
  expect_lt(share(0), 0.12)
  expect_gt(share(0.5), 0.8)
})

test_that("sharp null: a cell that is always empty does no harm", {
  skip_if_not_installed("quadprog")
  d <- .sn_data(2, 0)
  d$Y[d$M == 0 & d$Y == 3] <- 2
  o <- didgpu_test_sharp_null(d, "D", "M", "Y")
  expect_false(o$reject)
  expect_gt(o$pval, 0.999)
})

test_that("sharp null: input", {
  skip_if_not_installed("quadprog")
  d <- .sn_data(2, 0.25)
  o <- didgpu_test_sharp_null(d, "D", "M", "Y")
  # The coding of the levels does not matter, and missing rows are left out.
  e <- rbind(d, data.frame(D = c(NA, 1, 0), M = c(1, NA, 0), Y = c(1, 1, NA), g = 1))
  e$M <- c(10, 20)[e$M + 1]
  expect_equal(didgpu_test_sharp_null(e, "D", "M", "Y"), o)
  expect_error(didgpu_test_sharp_null(d, "D", "M", "Y", method = "ARP"), "TestMechs")
  expect_error(didgpu_test_sharp_null(d, "g", "M", "Y"), "must be 0 or 1")
  expect_error(didgpu_test_sharp_null(d, "nope", "M", "Y"), "column not in df: nope")
  expect_error(didgpu_test_sharp_null(transform(d, M = 1), "D", "M", "Y"), "2 levels")
  d$Y <- d$Y + seq_len(nrow(d)) / 1e4
  expect_message(didgpu_test_sharp_null(d, "D", "M", "Y"), "5 bins")
})
