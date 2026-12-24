# Duplicated (unit, period) rows and missing ids or periods, as the reference
# packages handle them.

.ir_panel <- function() {
  set.seed(5); n <- 40L; TT <- 6L; g <- sample(c(0, 3:5), n, TRUE)
  d <- data.frame(id = rep(seq_len(n), each = TT), t = rep(seq_len(TT), n))
  d$D <- as.integer(g[d$id] > 0 & d$t >= g[d$id])
  d$Y <- rnorm(n)[d$id] + 0.1 * d$t + d$D + rnorm(nrow(d))
  d$G <- ifelse(g[d$id] > 0, g[d$id], 0)
  d
}
.ir_cs <- function(p) suppressWarnings(suppressMessages(
  didgpu_cs(p, "Y", "id", "t", "D", bootstrap_reps = 0L, backend = "r",
            verbose = FALSE)))
.ir_fect <- function(p) suppressWarnings(suppressMessages(
  didgpu_fect(p, "Y", "id", "t", "D", method = "fe", bootstrap_reps = 0L,
              verbose = FALSE)))
.ir_cs_msg <- "The value of idname must be unique \\(by tname\\)"
.ir_fect_msg <- "Observations are not uniquely defined by unit and time indicators."

test_that("didgpu_cs stops on a duplicated unit-period row, as did does", {
  d <- .ir_panel()
  dup <- rbind(d, d[c(3, 50), ])
  expect_error(.ir_cs(dup), .ir_cs_msg)
  skip_if_not_installed("did")
  expect_error(suppressWarnings(suppressMessages(
    did::att_gt("Y", "t", "id", "G", data = dup, est_method = "reg",
                bstrap = FALSE, cband = FALSE))), .ir_cs_msg)
})

test_that("didgpu_cs: rows without an id or period are not duplicates", {
  d <- .ir_panel()
  p <- d; p$id[c(3, 9, 15)] <- NA            # three NA ids in period 3
  base <- .ir_cs(d[-c(3, 9, 15), ])
  expect_equal(.ir_cs(p)$att_gt$att, base$att_gt$att)
  p <- d; p$t[c(2, 8)] <- NA
  expect_equal(.ir_cs(p)$att_gt$att, .ir_cs(d[-c(2, 8), ])$att_gt$att)
})

test_that("didgpu_fect stops on a duplicated unit-period row, as fect does", {
  d <- .ir_panel()
  dup <- rbind(d, d[c(3, 50), ])
  expect_error(.ir_fect(dup), .ir_fect_msg, fixed = TRUE)
  # fect checks before it looks for missing values: two missing ids in one
  # period are a duplicate too.
  p <- d; p$id[c(3, 9)] <- NA
  expect_error(.ir_fect(p), .ir_fect_msg, fixed = TRUE)
  p <- d; p$id[c(3, 10)] <- NA                # periods 3 and 4
  expect_error(.ir_fect(p), "Missing values in variable \"id\"", fixed = TRUE)
  skip_if_not_installed("fect")
  expect_error(suppressWarnings(fect::fect(Y ~ D, data = dup,
    index = c("id", "t"), method = "fe", se = FALSE)), .ir_fect_msg,
    fixed = TRUE)
})

test_that("row order and table class do not change didgpu_cs or didgpu_fect", {
  d <- .ir_panel()
  set.seed(1); s <- d[sample(nrow(d)), ]
  a <- .ir_cs(d)$att_gt$att
  expect_equal(.ir_cs(s)$att_gt$att, a)
  expect_equal(.ir_cs(data.table::as.data.table(d))$att_gt$att, a)
  f <- .ir_fect(d)$results$ATE[1, 1]
  expect_equal(.ir_fect(s)$results$ATE[1, 1], f)
  expect_equal(.ir_fect(data.table::as.data.table(d))$results$ATE[1, 1], f)
})
