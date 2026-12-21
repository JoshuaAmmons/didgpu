# Leave-one-out robustness analysis across all five estimator families.

test_that("didgpu_loo on didgpu_cs drops one cohort at a time", {
  p <- didgpu_simulate_panel(n_units = 60L, n_periods = 10L,
                              tau_profile = c(0.5, 1.0), seed = 17L)
  fit <- didgpu_cs(p, "Y", "unit", "period", "D",
                    est_method = "OR", aggregation = "overall",
                    bootstrap_reps = 0L,
                    backend = "r", verbose = FALSE)
  loo <- didgpu_loo(fit, by = "cohort", df = p, verbose = FALSE)
  expect_s3_class(loo, "didgpu_loo_result")
  expect_true(all(c("leave_out", "estimate", "delta", "delta_pct") %in%
                   names(loo)))
  # One row per cohort.
  n_cohorts <- length(unique(stats::na.omit(p$D * p$period)[p$D == 1L]))
  expect_gt(nrow(loo), 1L)
  expect_equal(attr(loo, "by"), "cohort (F_g)")
})

test_that("CS cohort-LOO fast path (re-aggregate) == refit, bit-for-bit (never controls)", {
  p <- didgpu_simulate_panel(n_units = 50L, n_periods = 10L,
                              tau_profile = c(0.5, 1.0), seed = 17L)
  p$D <- as.integer(p$D >= 0.5)
  for (agg in c("overall", "event", "group")) {
    fit <- didgpu_cs(p, "Y", "unit", "period", "D", est_method = "OR",
                      control_group = "never", aggregation = agg,
                      bootstrap_reps = 0L, backend = "r", verbose = FALSE)
    fast <- didgpu_loo(fit, by = "cohort", df = p, verbose = FALSE)
    expect_identical(attr(fast, "method"), "reaggregate (no refit)")

    # Manual refit reference: drop each cohort's units, refit, aggregate.
    d <- data.table::as.data.table(p)
    # as.double on both branches so the never-treated Inf doesn't trip
    # data.table's "assigning double to integer column" warning.
    d[, F_g := if (any(D == 1L)) as.double(min(period[D == 1L])) else Inf,
      by = unit]
    cohorts <- sort(unique(d$F_g[is.finite(d$F_g)]))
    ref_est <- vapply(cohorts, function(g) {
      keep <- unique(d$unit[d$F_g != g | !is.finite(d$F_g)])
      pm <- p[p$unit %in% keep, , drop = FALSE]
      # Small leave-out subsets can emit benign glm/rank warnings from
      # the reference refit; suppress so the suite stays warning-clean.
      fb <- suppressWarnings(didgpu_cs(pm, "Y", "unit", "period", "D",
                       est_method = "OR",
                       control_group = "never", aggregation = agg,
                       bootstrap_reps = 0L, backend = "r", verbose = FALSE))
      # Reference is the OVERALL ATT of the refit. It used to be
      # fb$aggregation$estimate[1], which for aggregation = "event" is the
      # longest PRE-treatment horizon -- the very bug didgpu_loo() had, so
      # the old reference asserted the broken contract rather than testing
      # it. didgpu_loo() now always reports the overall ATT.
      didgpu:::.cs_aggregate(fb$att_gt, "overall", fb$args)$estimate[1]
    }, numeric(1))
    fast_ord <- fast[order(as.numeric(fast$leave_out)), ]
    expect_equal(fast_ord$estimate, ref_est, tolerance = 1e-12,
                 info = sprintf("aggregation=%s", agg))
  }
})

test_that("CS cohort-LOO with notyet controls falls back to the refit path", {
  p <- didgpu_simulate_panel(n_units = 60L, n_periods = 10L,
                              tau_profile = c(0.5, 1.0), seed = 17L)
  p$D <- as.integer(p$D >= 0.5)
  fit <- didgpu_cs(p, "Y", "unit", "period", "D", est_method = "OR",
                    control_group = "notyet", aggregation = "overall",
                    bootstrap_reps = 0L, backend = "r", verbose = FALSE)
  loo <- didgpu_loo(fit, by = "cohort", df = p, verbose = FALSE)
  # The fast re-aggregation is invalid for notyet controls -> generic
  # refit path, which does NOT set the "reaggregate" method attribute.
  expect_false(identical(attr(loo, "method"), "reaggregate (no refit)"))
  expect_s3_class(loo, "didgpu_loo_result")
  expect_gt(nrow(loo), 1L)
})

test_that("didgpu_loo on didgpu drops cohorts and reports finite delta", {
  p <- didgpu_simulate_panel(n_units = 60L, n_periods = 10L,
                              tau_profile = c(0.5, 1.0), seed = 17L)
  fit <- didgpu(p, "Y", "unit", "period", "D",
                 effects = 2L, bootstrap_reps = 0L,
                 backend = "r", verbose = FALSE)
  loo <- didgpu_loo(fit, by = "cohort", df = p, verbose = FALSE)
  expect_true(any(is.finite(loo$delta)))
})

test_that("didgpu_loo on didgpu_fect works", {
  p <- didgpu_simulate_panel(n_units = 60L, n_periods = 10L,
                              tau_profile = c(0.5, 1.0), seed = 17L)
  fit <- didgpu_fect(p, "Y", "unit", "period", "D",
                      method = "fe", effects = 1L,
                      bootstrap_reps = 0L,
                      backend = "r", verbose = FALSE)
  loo <- didgpu_loo(fit, by = "cohort", df = p, verbose = FALSE)
  expect_s3_class(loo, "didgpu_loo_result")
  expect_gt(nrow(loo), 1L)
})

test_that("didgpu_loo accepts an arbitrary column as the drop key", {
  p <- didgpu_simulate_panel(n_units = 60L, n_periods = 10L,
                              tau_profile = c(0.5, 1.0), seed = 17L)
  p$region <- ifelse(p$unit %% 2L == 0L, "north", "south")
  fit <- didgpu_cs(p, "Y", "unit", "period", "D",
                    est_method = "OR", aggregation = "overall",
                    bootstrap_reps = 0L,
                    backend = "r", verbose = FALSE)
  loo <- didgpu_loo(fit, by = "region", df = p, verbose = FALSE)
  # Two levels of region; two rows in the LOO.
  expect_equal(nrow(loo), 2L)
  expect_setequal(loo$leave_out, c("north", "south"))
})

test_that("didgpu_loo errors clearly without df", {
  p <- didgpu_simulate_panel(n_units = 40L, n_periods = 8L, seed = 17L)
  fit <- didgpu_cs(p, "Y", "unit", "period", "D",
                    est_method = "OR",
                    bootstrap_reps = 0L, backend = "r", verbose = FALSE)
  expect_error(didgpu_loo(fit, by = "cohort"), "original panel")
})

test_that("didgpu_loo errors on unrecognised fit class", {
  expect_error(didgpu_loo(list(x = 1), by = "cohort", df = data.frame()),
                "didgpu_result")
})

test_that("didgpu_loo sorts results by abs(delta) descending", {
  p <- didgpu_simulate_panel(n_units = 60L, n_periods = 10L,
                              tau_profile = c(0.5, 1.0), seed = 17L)
  fit <- didgpu_cs(p, "Y", "unit", "period", "D",
                    est_method = "OR", aggregation = "overall",
                    bootstrap_reps = 0L, backend = "r", verbose = FALSE)
  loo <- didgpu_loo(fit, by = "cohort", df = p, verbose = FALSE)
  abs_d <- abs(loo$delta)
  ok <- !is.na(abs_d)
  if (sum(ok) >= 2L) {
    diffs <- diff(abs_d[ok])
    expect_true(all(diffs <= 1e-10))   # monotonically non-increasing
  }
})

test_that("print.didgpu_loo_result runs without error", {
  p <- didgpu_simulate_panel(n_units = 40L, n_periods = 8L, seed = 17L)
  fit <- didgpu_cs(p, "Y", "unit", "period", "D",
                    est_method = "OR", aggregation = "overall",
                    bootstrap_reps = 0L, backend = "r", verbose = FALSE)
  loo <- didgpu_loo(fit, by = "cohort", df = p, verbose = FALSE)
  expect_output(print(loo), "Leave-one-out")
  expect_output(print(loo), "full-sample estimate")
})

# Each leave-one-out fit must use every option of the full fit: here
# normalized and same_switchers, which change the estimate. The reference
# refit on the same subset gives the same ATE.
loo_dyn_panel <- function() {
  set.seed(3)
  n <- 45; np <- 7
  d <- expand.grid(id = 1:n, t = 1:np)
  g <- sample(c(0, 3:6), n, TRUE)
  d$D <- 1 + (g[d$id] > 0 & d$t >= g[d$id]) * (1 + (d$id %% 2))  # 1 -> 2 or 3
  d$Y <- rnorm(n)[d$id] + 0.2 * d$t + 0.5 * d$D + rnorm(nrow(d))
  d$region <- d$id %% 3
  d$region[d$id == 7] <- NA
  d
}

test_that("didgpu_loo on didgpu refits with all the options of the fit", {
  skip_if_no_reference()
  d <- loo_dyn_panel()
  o <- list(effects = 2, placebo = 1, normalized = TRUE, same_switchers = TRUE)
  fit <- suppressMessages(do.call(didgpu, c(list(d, "Y", "id", "t", "D",
    graph_off = TRUE, backend = "r"), o)))
  loo <- didgpu_loo(fit, by = "region", df = d, verbose = FALSE)
  expect_setequal(loo$leave_out, c("0", "1", "2"))
  for (k in 0:2) {
    s <- d[!(d$region %in% k), ]
    ref <- suppressMessages(do.call(DIDmultiplegtDYN::did_multiplegt_dyn,
      c(list(s, "Y", "id", "t", "D", graph_off = TRUE), o)))
    expect_equal(loo$estimate[loo$leave_out == k],
                 unname(ref$results$ATE[1, 1]), tolerance = 1e-8)
  }
})

test_that("didgpu_loo cohorts of a didgpu fit are first changes of treatment", {
  d <- loo_dyn_panel()
  fit <- suppressMessages(didgpu(d, "Y", "id", "t", "D", effects = 2,
                                 graph_off = TRUE, backend = "r"))
  loo <- didgpu_loo(fit, by = "cohort", df = d, verbose = FALSE)
  first <- tapply(seq_len(nrow(d)), d$id, function(i) {
    ch <- d$t[i][d$D[i] != d$D[i][1]]
    if (length(ch)) min(ch) else Inf
  })
  expect_setequal(as.numeric(loo$leave_out), sort(unique(first[is.finite(first)])))
  # Leaving out a cohort is the same as refitting without its units.
  k <- as.numeric(loo$leave_out[1])
  s <- d[d$id %in% names(first)[first != k], ]
  m <- suppressMessages(didgpu(s, "Y", "id", "t", "D", effects = 2,
                               graph_off = TRUE, backend = "r"))
  expect_equal(loo$estimate[1], m$results$ATE[1, "Estimate"])
})

test_that("didgpu_loo keeps rows whose drop key is missing", {
  d <- loo_dyn_panel()
  fit <- suppressMessages(didgpu(d, "Y", "id", "t", "D", effects = 1,
                                 graph_off = TRUE, backend = "r"))
  loo <- didgpu_loo(fit, by = "region", df = d, verbose = FALSE)
  s <- d[!(d$region %in% 0), ]
  m <- suppressMessages(didgpu(s, "Y", "id", "t", "D", effects = 1,
                               graph_off = TRUE, backend = "r"))
  expect_equal(loo$estimate[loo$leave_out == "0"], m$results$ATE[1, "Estimate"])
})

test_that("didgpu_loo on didgpu_cs keeps the options of the fit", {
  p <- didgpu_simulate_panel(n_units = 50L, n_periods = 8L,
                             tau_profile = c(0.5, 1.0), seed = 17L)
  p$D <- as.integer(p$D >= 0.5)
  p$grp <- p$unit %% 4
  set.seed(2); p <- p[-sample(nrow(p), 25), ]   # unbalanced
  cs <- function(x) suppressWarnings(didgpu_cs(x, "Y", "unit", "period", "D",
    est_method = "OR", control_group = "notyet", base_period = "universal",
    allow_unbalanced_panel = TRUE, aggregation = "overall", backend = "r",
    verbose = FALSE))
  loo <- suppressWarnings(didgpu_loo(cs(p), by = "grp", df = p, verbose = FALSE))
  expect_equal(loo$estimate[loo$leave_out == "2"],
               cs(p[p$grp != 2, ])$aggregation$estimate[1])
})
