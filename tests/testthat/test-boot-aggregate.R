# Bootstrap SEs from replicates that reach fewer horizons than the full
# sample. DIDmultiplegtDYN (did_multiplegt_bootstrap) puts a replicate's
# first estimates in the first columns of its replicate matrix, leaves the
# rest NA, and takes each column's sd over its non-missing draws
# (bootstrap_compute_sd_cpp). didgpu used to drop such a replicate for every
# horizon, and to require min(30, reps / 2) draws per horizon.

test_that("a replicate with fewer horizons counts where it has estimates", {
  cells <- list(
    "0" = list(effects = c(0.5, 0.4, 0.3), placebos = 0.1, ate = 0.45),
    "1" = list(effects = c(1, 2, 3), placebos = 0.2, ate = 1),
    "2" = list(effects = c(2, 4), placebos = numeric(0), ate = 2),
    "3" = list(effects = c(5, 6, 7), placebos = 0.5, ate = NA)
  )
  r <- didgpu:::.aggregate_to_result(cells, list(ci_level = 95, effects = 3,
                                                 placebo = 1), "h")$results
  expect_equal(unname(r$Effects[, "SE"]),
               c(sd(c(1, 2, 5)), sd(c(2, 4, 6)), sd(c(3, 7))))
  expect_equal(unname(r$Placebos[, "SE"]), sd(c(0.2, 0.5)))
  expect_equal(unname(r$ATE[, "SE"]), sd(c(1, 2)))
  expect_identical(r$n_boot, 3L)
  expect_identical(r$n_boot_dropped, 0L)
})

test_that("two draws are enough for a bootstrap SE, as in DIDmultiplegtDYN", {
  # 40 replicates, the third effect estimable in only 2 of them: the
  # reference reports their sd; didgpu used to report NA (fewer than 20).
  set.seed(1)
  cells <- c(list("0" = list(effects = c(0, 0, 0), ate = 0)),
             lapply(seq_len(40), function(j) {
               list(effects = if (j <= 2) rnorm(3) else rnorm(2), ate = rnorm(1))
             }))
  names(cells) <- as.character(0:40)
  r <- didgpu:::.aggregate_to_result(cells, list(ci_level = 95, effects = 3,
                                                 placebo = 0), "h")$results
  e3 <- vapply(cells[as.character(1:2)], function(z) z$effects[3], numeric(1))
  expect_equal(unname(r$Effects[3, "SE"]), sd(e3))
})

test_that("a replicate with no estimable effect is still dropped, with a warning", {
  cells <- list(
    "0" = list(effects = c(0.5, 0.4), ate = 0.45),
    "1" = list(effects = c(1, 2), ate = 1),
    "2" = list(effects = numeric(0), ate = NA),
    "3" = list(effects = c(NA, NA), ate = NA),
    "4" = list(effects = c(5, 6), ate = 3)
  )
  expect_warning(
    r <- didgpu:::.aggregate_to_result(cells, list(ci_level = 95, effects = 2,
                                                   placebo = 0), "h")$results,
    "dropped 2 of 4"
  )
  expect_equal(unname(r$Effects[, "SE"]), c(sd(c(1, 5)), sd(c(2, 6))))
  expect_identical(r$n_boot_dropped, 2L)
})
