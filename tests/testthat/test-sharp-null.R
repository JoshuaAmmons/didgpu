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

test_that("sharp null: the statistic of TestMechs to the last bit, where GLPK stalled", {
  skip_if_not_installed("osqp")
  skip_if_not_installed("Rglpk")
  # Five levels of the mediator, one treated person, 8 clusters. Before the
  # moments followed TestMechs' order of operations, they differed from its
  # by 5e-15, and GLPK cycled for ever on one of the linear programs.
  Y <- as.integer(strsplit(paste0(
    "3313333331333323333333133323333332312323333333333323232333333332331320",
    "3333332233331233333333333333233333333333223133333333333333333333333233",
    "3323333333"), "")[[1]])
  M <- as.integer(strsplit(paste0(
    "4314223341241411132143232224433441211313132443434323122344133211321311",
    "4134443333243114444124113444241242214211413423342421233234413204413331",
    "2312423311"), "")[[1]])
  g <- c(1,2,5,5,1,8,7,8,3,8,3,2,5,7,1,1,7,8,5,4,2,6,2,6,5,5,4,4,6,7,7,2,2,5,
         4,1,2,1,6,7,4,3,4,7,6,4,5,1,1,8,5,5,5,3,6,8,5,4,7,8,2,5,2,1,7,2,1,5,
         8,7,6,1,3,7,4,6,6,2,8,1,6,3,4,4,7,4,1,5,3,6,4,8,7,6,4,2,5,4,8,5,1,3,
         2,7,4,8,2,3,4,1,4,5,3,4,6,6,5,1,8,7,3,1,4,6,3,5,2,8,5,5,4,3,5,4,6,1,
         7,7,4,7,3,2,5,7,2,7,8,8,1,6)
  d <- data.frame(D = as.integer(seq_along(Y) == 2), M = M, Y = Y, g = g)
  o <- didgpu_test_sharp_null(d, "D", "M", "Y", cluster = "g")
  # TestMechs 0.1.0 (d95a999): T_CC 221.25648569322718, df 1, pval 0.
  # Bit-identical to TestMechs on the same machine; other BLAS and LAPACK
  # builds move the last digits.
  expect_equal(o$test_stat, 221.25648569322718, tolerance = 1e-8)
  expect_identical(o$df, 1L)
  expect_identical(o$pval, 0)
  expect_true(o$reject)
})

test_that("sharp null: no degrees of freedom and a positive statistic reject, as in TestMechs", {
  skip_if_not_installed("osqp")
  skip_if_not_installed("Rglpk")
  digits <- function(s) as.integer(strsplit(s, "")[[1]])
  d <- data.frame(
    D = digits("010011110111110000010101101101110001101100110001101101010110"),
    M = digits("122222210222102122112200210111120002011101200102102011201111"),
    Y = digits("666666655565246666564654565544566363024334550414646244614065"),
    g = digits("331131123231121212133112132211213131133213322333313222233231"))
  o <- didgpu_test_sharp_null(d, "D", "M", "Y", num_Ybins = 10L, cluster = "g")
  # TestMechs 0.1.0 (d95a999): T_CC 2.6329828194006475, cv_CC 0, df 0,
  # reject TRUE.
  # Bit-identical to TestMechs on the same machine; other BLAS and LAPACK
  # builds move the last digits (by 1e-11 here, with only 3 clusters).
  expect_equal(o$test_stat, 2.6329828194006475, tolerance = 1e-8)
  expect_identical(o$df, 0L)
  expect_identical(o$cv, 0)
  expect_true(o$reject)
  expect_identical(o$pval, 0)
})

test_that("sharp null: factor, text and logical mediators", {
  skip_if_not_installed("quadprog")
  skip_if_not_installed("osqp")
  skip_if_not_installed("Rglpk")
  g <- function(p) unlist(didgpu_test_sharp_null(p, "D", "M", "Y")[c("test_stat", "cv", "pval")])
  d <- .sn_data(3, 0.25); a <- g(d)
  expect_equal(g(transform(d, M = factor(M))), a)
  expect_equal(g(transform(d, M = c("a", "b", "c")[M + 1])), a)
  expect_equal(g(transform(d, M = factor(2 - M, levels = 2:0))), a)
  expect_equal(g(transform(d, M = c("c", "b", "a")[M + 1])), g(transform(d, M = 2 - M)))
  d <- .sn_data(2, 0.25)
  expect_equal(g(transform(d, M = M == 1)), g(d))
})
