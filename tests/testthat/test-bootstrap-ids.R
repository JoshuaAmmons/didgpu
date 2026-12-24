# The cluster bootstrap with ids that are not numbers. A unit drawn more than
# once is relabelled; for text or factor ids the relabelling gave NA, so every
# repeated draw became one unit and the bootstrap SEs were wrong (didgpu() and
# didgpu_fect(); DIDmultiplegtDYN's do not depend on the type of the ids).

skip_on_cran()

.bi_panel <- function() {
  set.seed(1); n <- 120L; TT <- 7L
  g <- sample(c(0, 4:6), n, TRUE)
  d <- data.frame(id = rep(seq_len(n), each = TT), t = rep(seq_len(TT), n))
  d$D <- as.integer(g[d$id] > 0 & d$t >= g[d$id])
  d$Y <- stats::rnorm(n)[d$id] + 0.1 * d$t + d$D + stats::rnorm(nrow(d))
  d
}
.bi_q <- function(e) suppressMessages(suppressWarnings({utils::capture.output(v <- e); v}))

test_that("didgpu(): the bootstrap does not depend on the type of the ids", {
  d <- .bi_panel()
  # Text in the same order as the numbers, and a factor.
  dc <- d; dc$id <- sprintf("u%03d", dc$id)
  df <- d; df$id <- factor(df$id)
  se <- function(x) .bi_q(didgpu(x, "Y", "id", "t", "D", effects = 2L,
    bootstrap = list(reps = 15, seed = 3), graph_off = TRUE, backend = "r"))$results$Effects[, "SE"]
  s0 <- se(d)
  expect_identical(se(dc), s0)
  expect_identical(se(df), s0)
})

test_that("didgpu_fect(): the bootstrap does not depend on the type of the ids", {
  d <- .bi_panel()
  dc <- d; dc$id <- sprintf("u%03d", dc$id)
  se <- function(x) .bi_q(didgpu_fect(x, "Y", "id", "t", "D", method = "fe",
    bootstrap_reps = 15L, backend = "r", verbose = FALSE))$results$Effects[, "SE"]
  expect_identical(se(dc), se(d))
})

test_that("didgpu(): text ids give DIDmultiplegtDYN's bootstrap", {
  skip_if_not_installed("DIDmultiplegtDYN")
  skip_if_not_installed("polars")
  skip_if(utils::packageVersion("DIDmultiplegtDYN") < "2.4.2")
  d <- .bi_panel(); d$id <- paste0("u", d$id)     # text order is not numeric order
  suppressPackageStartupMessages(library(polars))
  r <- .bi_q(DIDmultiplegtDYN::did_multiplegt_dyn(d, "Y", "id", "t", "D", effects = 2,
    bootstrap = list(reps = 15, seed = 3), graph_off = TRUE))
  m <- .bi_q(didgpu(d, "Y", "id", "t", "D", effects = 2L,
    bootstrap = list(reps = 15, seed = 3), graph_off = TRUE, backend = "r"))
  expect_equal(unname(m$results$Effects[, "SE"]), unname(r$results$Effects[, "SE"]),
               tolerance = 1e-10)
})

test_that("didgpu_cs(): the cluster bootstrap does not depend on the type of the ids", {
  d <- .bi_panel()
  se <- function(x) .bi_q(didgpu_cs(x, "Y", "id", "t", "D", bootstrap_reps = 15L,
    bootstrap_kind = "cluster", backend = "r", verbose = FALSE))$att_gt$se
  s0 <- se(d)
  expect_identical(se(transform(d, id = sprintf("u%03d", id))), s0)
  expect_identical(se(transform(d, id = factor(id))), s0)
  expect_identical(se(transform(d, id = as.character(id))), s0)
})
