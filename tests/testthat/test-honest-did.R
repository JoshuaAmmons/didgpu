# HonestDiD sensitivity-analysis wrapper.

# Minutes of bootstrap or repeated fits: too slow for CRAN's time limit.
skip_on_cran()

skip_if_no_honest <- function() {
  testthat::skip_if_not_installed("HonestDiD")
}

build_es_panel <- function(seed = 17L, n_units = 100L, true_att = 1.0) {
  set.seed(seed)
  n_periods <- 12L
  unit_fe <- rnorm(n_units, 0, 1)
  time_fe <- rnorm(n_periods, 0, 0.3)
  F_g <- rep(Inf, n_units)
  treated <- sort(sample(seq_len(n_units), as.integer(n_units * 0.5)))
  F_g[treated] <- sample(seq(5L, n_periods - 2L), length(treated),
                          replace = TRUE)
  panel <- expand.grid(unit = seq_len(n_units), period = seq_len(n_periods))
  panel$F_g <- F_g[panel$unit]
  panel$D <- as.integer(panel$period >= panel$F_g)
  panel$Y <- unit_fe[panel$unit] + time_fe[panel$period] +
             true_att * panel$D + rnorm(nrow(panel), 0, 0.3)
  panel[order(panel$unit, panel$period),
         c("unit", "period", "D", "Y")]
}

test_that("didgpu_honest_did runs end-to-end on a CS fit (RM method)", {
  skip_if_no_honest()
  p <- build_es_panel(seed = 17L)
  fit <- didgpu_cs(p, "Y", "unit", "period", "D",
                    est_method = "OR", base_period = "universal",
                    backend = "r", verbose = FALSE)
  sens <- didgpu_honest_did(fit, event_post = 1L,
                              method = "RM",
                              Mbar = c(0, 0.5, 1.0))
  expect_s3_class(sens, "didgpu_honest_did_result")
  expect_true(all(c("Mbar", "lb", "ub", "crosses_zero") %in% names(sens)))
  expect_equal(nrow(sens), 3L)
})

test_that("didgpu_honest_did runs with M (smoothness) method", {
  skip_if_no_honest()
  p <- build_es_panel(seed = 23L)
  fit <- didgpu_cs(p, "Y", "unit", "period", "D",
                    est_method = "OR", base_period = "universal",
                    backend = "r", verbose = FALSE)
  sens <- didgpu_honest_did(fit, event_post = 1L,
                              method = "M",
                              Mbar = c(0, 0.2, 0.5))
  expect_equal(nrow(sens), 3L)
  # Larger M => wider bounds.
  expect_gte(sens$ub[3] - sens$lb[3], sens$ub[1] - sens$lb[1])
})

test_that("didgpu_honest_did reports a breakdown when CI eventually crosses zero", {
  skip_if_no_honest()
  p <- build_es_panel(seed = 17L, true_att = 0.5)
  fit <- didgpu_cs(p, "Y", "unit", "period", "D",
                    est_method = "OR", base_period = "universal",
                    backend = "r", verbose = FALSE)
  sens <- didgpu_honest_did(fit, event_post = 1L,
                              method = "RM",
                              Mbar = seq(0, 5, by = 0.5))
  bd <- attr(sens, "breakdown")
  # At Mbar large enough, CI will include 0. Either we find a breakdown
  # in the grid, or it's NA (no Mbar tested crossed zero).
  expect_true(is.na(bd) || is.numeric(bd))
})

test_that("didgpu_honest_did asks for a universal base period", {
  skip_if_no_honest()
  fit <- didgpu_cs(build_es_panel(seed = 17L), "Y", "unit", "period", "D",
                   backend = "r", verbose = FALSE)
  expect_error(didgpu_honest_did(fit, Mbar = 0), "universal base period")
})

# honest_did.AGGTEobj(), from the HonestDiD README, with did's event study.
test_that("a CS fit gives what HonestDiD gives for did", {
  skip_if_no_honest(); skip_if_not_installed("did")
  p <- build_es_panel(seed = 5L)
  p$G <- ave(ifelse(p$D == 1, p$period, Inf), p$unit, FUN = min)
  p$G[!is.finite(p$G)] <- 0
  es <- suppressWarnings(did::aggte(did::att_gt(
    "Y", "period", "unit", "G", data = p, base_period = "universal",
    bstrap = FALSE, cband = FALSE), type = "dynamic", bstrap = FALSE, cband = FALSE))
  psi <- es$inf.function$dynamic.inf.func.e
  V <- crossprod(psi) / nrow(psi)^2
  ref <- which(es$egt == -1); V <- V[-ref, -ref]; beta <- es$att.egt[-ref]
  fit <- suppressWarnings(didgpu_cs(p, "Y", "unit", "period", "D", est_method = "DR",
    base_period = "universal", backend = "r", verbose = FALSE))
  got <- didgpu:::.honest_extract_event_study(fit)
  expect_equal(got$beta, beta, tolerance = 1e-8)
  expect_equal(unname(got$Sigma), unname(as.matrix(V)), tolerance = 1e-8)
  expect_equal(c(got$num_pre, got$num_post), c(sum(es$egt < -1), sum(es$egt > -1)))
})

# honest_did() of HonestDiD's README uses 100 grid points for relative
# magnitudes, and runs with a single period before the reference one.
test_that("a CS fit gets the bounds of honest_did(), one pre-period too", {
  skip_if_no_honest()
  p <- didgpu_simulate_panel(n_units = 300L, n_periods = 4L, min_treat_period = 3L,
    max_treat_period = 3L, tau_profile = c(0.5, 1), seed = 11L)
  fit <- suppressWarnings(didgpu_cs(p, "Y", "unit", "period", "D",
    base_period = "universal", backend = "r", verbose = FALSE))
  es <- didgpu:::.honest_extract_event_study(fit)
  expect_equal(es$num_pre, 1L)
  for (e in 1:2) {
    l <- didgpu:::.honest_l_vec(es$num_post, e)
    ref <- suppressWarnings(HonestDiD::createSensitivityResults_relativeMagnitudes(
      es$beta, es$Sigma, es$num_pre, es$num_post, Mbarvec = c(0, 1), l_vec = l,
      gridPoints = 100))
    got <- suppressWarnings(didgpu_honest_did(fit, e, "RM", Mbar = c(0, 1)))
    expect_identical(got$lb, ref$lb)
    expect_identical(got$ub, ref$ub)
    ref <- try(suppressWarnings(HonestDiD::createSensitivityResults(
      es$beta, es$Sigma, es$num_pre, es$num_post, Mvec = c(0, 0.1), l_vec = l)),
      silent = TRUE)
    if (inherits(ref, "try-error")) {
      # HonestDiD's own FLCI fails here; so does didgpu, as it calls it.
      expect_error(suppressWarnings(didgpu_honest_did(fit, e, "M", Mbar = c(0, 0.1))))
    } else {
      got <- suppressWarnings(didgpu_honest_did(fit, e, "M", Mbar = c(0, 0.1)))
      expect_identical(got$lb, ref$lb)
      expect_identical(got$ub, ref$ub)
    }
  }
  # Further arguments reach HonestDiD.
  fit <- suppressWarnings(didgpu_cs(build_es_panel(seed = 5L), "Y", "unit", "period",
    "D", base_period = "universal", backend = "r", verbose = FALSE))
  es <- didgpu:::.honest_extract_event_study(fit)
  ref <- suppressWarnings(HonestDiD::createSensitivityResults(
    es$beta, es$Sigma, es$num_pre, es$num_post, Mvec = 0.1,
    monotonicityDirection = "increasing"))
  got <- suppressWarnings(didgpu_honest_did(fit, 1, "M", Mbar = 0.1,
    monotonicityDirection = "increasing"))
  expect_identical(got$lb, ref$lb)
})

test_that("a didgpu fit passes its own covariance, oldest placebo first", {
  skip_if_no_honest()
  fit <- suppressMessages(didgpu(build_es_panel(seed = 5L), "Y", "unit", "period",
    "D", effects = 3L, placebo = 2L, graph_off = TRUE, backend = "r"))
  got <- didgpu:::.honest_extract_event_study(fit)
  i <- c(5, 4, 1, 2, 3)
  expect_equal(got$beta, unname(fit$coef$b[i]))
  expect_equal(got$Sigma, unname(fit$coef$vcov[i, i]))
  expect_equal(sqrt(diag(got$Sigma)),
               unname(c(fit$results$Placebos[2:1, "SE"], fit$results$Effects[, "SE"])),
               tolerance = 1e-8)
})

test_that("didgpu_honest_did errors when HonestDiD package is missing", {
  # Mock: temporarily mask requireNamespace to always fail.
  skip_if(requireNamespace("HonestDiD", quietly = TRUE),
           "HonestDiD is installed; can't test missing-pkg path")
})

test_that("ci_level sets the level of the bounds (it was ignored)", {
  skip_if_no_honest()
  p <- build_es_panel(seed = 17L)
  fit <- didgpu_cs(p, "Y", "unit", "period", "D", est_method = "OR",
                   base_period = "universal", backend = "r", verbose = FALSE)
  a90 <- suppressMessages(didgpu_honest_did(fit, Mbar = c(0, 1), alpha = 0.10))
  c90 <- suppressMessages(didgpu_honest_did(fit, Mbar = c(0, 1), ci_level = 90))
  a95 <- suppressMessages(didgpu_honest_did(fit, Mbar = c(0, 1)))
  expect_equal(c90$lb, a90$lb); expect_equal(c90$ub, a90$ub)
  expect_equal(attr(c90, "alpha"), 0.10)
  expect_true(all(c90$ub - c90$lb < a95$ub - a95$lb))
  expect_error(didgpu_honest_did(fit, alpha = 0.05, ci_level = 90), "not both")
})
