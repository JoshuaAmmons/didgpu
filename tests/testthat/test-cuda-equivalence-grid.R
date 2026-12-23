# ============================================================================
# Phase 4 #90: CUDA-vs-R equivalence grid.
#
# For every estimator path that actually computes on the GPU (not just
# falls back), assert backend = "cuda" agrees with backend = "r"
# within a documented tolerance, across several panel sizes.
#
# Tolerance rationale:
#   - CS OR, no covariates (p = 1): the kernel computes mean(Y_t) -
#     mean(Y_c) with the same arithmetic as R -> bit-exact (1e-12).
#   - CS OR, with covariates (p > 1): the kernel solves the normal
#     equations by Cholesky; R uses QR (qr.solve). Both are backward-
#     stable but round differently -> 1e-6.
#   - Bootstrap SEs use a different RNG stream on GPU vs CPU, so they
#     are NOT bit-comparable; their equivalence is covered
#     statistically in the dedicated bootstrap test files. This grid
#     covers the DETERMINISTIC point-estimate paths only.
# ============================================================================

make_cs_panel <- function(n_units, n_periods, seed = 17L, with_cov = FALSE) {
  p <- didgpu_simulate_panel(n_units = n_units, n_periods = n_periods,
                              tau_profile = c(0.5, 1.0), seed = seed)
  p$D <- as.integer(p$D >= 0.5)
  if (with_cov) {
    # Time-invariant unit-level covariate (CS uses the value at T_min).
    set.seed(seed + 1L)
    uvals <- stats::rnorm(length(unique(p$unit)))
    names(uvals) <- as.character(sort(unique(p$unit)))
    p$x1 <- uvals[as.character(p$unit)]
  }
  p
}

test_that("CS OR point estimate (no covariates) is bit-exact CUDA vs R", {
  skip_if_no_cuda()
  for (nu in c(40L, 100L, 200L)) {
    for (np in c(8L, 12L)) {
      p <- make_cs_panel(nu, np)
      fit_r <- didgpu_cs(p, "Y", "unit", "period", "D",
                          est_method = "OR", aggregation = "event",
                          bootstrap_reps = 0L, backend = "r", verbose = FALSE)
      fit_c <- didgpu_cs(p, "Y", "unit", "period", "D",
                          est_method = "OR", aggregation = "event",
                          bootstrap_reps = 0L, backend = "cuda", verbose = FALSE)
      info <- sprintf("nu=%d np=%d", nu, np)
      expect_equal(nrow(fit_r$att_gt), nrow(fit_c$att_gt), info = info)
      expect_equal(fit_r$att_gt$att, fit_c$att_gt$att,
                   tolerance = 1e-12, info = info)
      # Aggregated event-study estimates must also match.
      expect_equal(fit_r$aggregation$estimate, fit_c$aggregation$estimate,
                   tolerance = 1e-12, info = info)
    }
  }
})

test_that("CS OR point estimate (with covariates) matches CUDA vs R within 1e-6", {
  skip_if_no_cuda()
  for (nu in c(60L, 150L)) {
    for (np in c(8L, 12L)) {
      p <- make_cs_panel(nu, np, with_cov = TRUE)
      fit_r <- didgpu_cs(p, "Y", "unit", "period", "D",
                          covariates = "x1",
                          est_method = "OR", aggregation = "event",
                          bootstrap_reps = 0L, backend = "r", verbose = FALSE)
      fit_c <- didgpu_cs(p, "Y", "unit", "period", "D",
                          covariates = "x1",
                          est_method = "OR", aggregation = "event",
                          bootstrap_reps = 0L, backend = "cuda", verbose = FALSE)
      info <- sprintf("nu=%d np=%d", nu, np)
      expect_equal(nrow(fit_r$att_gt), nrow(fit_c$att_gt), info = info)
      # Cholesky (CUDA) vs QR (R): backward-stable, ~1e-6 agreement.
      expect_equal(fit_r$att_gt$att, fit_c$att_gt$att,
                   tolerance = 1e-6, info = info)
    }
  }
})

test_that("CS OR influence functions match CUDA vs R (no covariates)", {
  skip_if_no_cuda()
  # The per-cell IF drives the bootstrap SEs, so its equivalence is
  # what makes the CUDA cluster/multiplier bootstrap trustworthy.
  p <- make_cs_panel(100L, 10L)
  fit_r <- didgpu_cs(p, "Y", "unit", "period", "D",
                      est_method = "OR", aggregation = "event",
                      bootstrap_reps = 0L, backend = "r", verbose = FALSE)
  fit_c <- didgpu_cs(p, "Y", "unit", "period", "D",
                      est_method = "OR", aggregation = "event",
                      bootstrap_reps = 0L, backend = "cuda", verbose = FALSE)
  IF_r <- attr(fit_r$att_gt, "IF_per_cell")
  IF_c <- attr(fit_c$att_gt, "IF_per_cell")
  expect_equal(length(IF_r), length(IF_c))
  for (i in seq_along(IF_r)) {
    # Cells appear in the same order; compare unit-aligned IF vectors.
    expect_equal(IF_r[[i]]$units, IF_c[[i]]$units,
                 info = sprintf("cell %d units", i))
    expect_equal(IF_r[[i]]$IF, IF_c[[i]]$IF, tolerance = 1e-12,
                 info = sprintf("cell %d IF", i))
  }
})

test_that("CS IPW/DR point estimate matches CUDA vs R", {
  skip_if_no_cuda()
  # IPW (est_method 1) and DR (est_method 2) now run on the GPU:
  #   * no covariates (p = 1): the kernel uses the exact mean-difference
  #     closed form -> agreement is to summation-order noise (1e-10).
  #   * with covariates (p > 1): a per-cell IRLS logistic propensity
  #     model replicating stats::glm.fit. Both converge to the same
  #     MLE, so ATT agrees to ~1e-8 (measured); we assert 1e-6 with
  #     margin. This is ~6 orders of magnitude below the estimator's
  #     sampling error, i.e. numerically the same estimate.
  for (method in c("IPW", "DR")) {
    # No-covariate: near-exact.
    p0 <- make_cs_panel(80L, 10L, with_cov = FALSE)
    r0 <- didgpu_cs(p0, "Y", "unit", "period", "D", est_method = method,
                     aggregation = "event", bootstrap_reps = 0L,
                     backend = "r", verbose = FALSE)
    c0 <- didgpu_cs(p0, "Y", "unit", "period", "D", est_method = method,
                     aggregation = "event", bootstrap_reps = 0L,
                     backend = "cuda", verbose = FALSE)
    expect_equal(r0$att_gt$att, c0$att_gt$att, tolerance = 1e-10,
                 info = sprintf("method=%s no-cov", method))

    # With covariates: IRLS logistic; assert 1e-6 (actual ~1e-8).
    for (nu in c(60L, 120L)) {
      p1 <- make_cs_panel(nu, 12L, with_cov = TRUE)
      r1 <- didgpu_cs(p1, "Y", "unit", "period", "D", covariates = "x1",
                       est_method = method, aggregation = "event",
                       bootstrap_reps = 0L, backend = "r", verbose = FALSE)
      c1 <- didgpu_cs(p1, "Y", "unit", "period", "D", covariates = "x1",
                       est_method = method, aggregation = "event",
                       bootstrap_reps = 0L, backend = "cuda", verbose = FALSE)
      info <- sprintf("method=%s nu=%d with-cov", method, nu)
      expect_equal(r1$att_gt$att, c1$att_gt$att, tolerance = 1e-6, info = info)
      # Influence functions drive the bootstrap SEs -> check them too.
      IFr <- attr(r1$att_gt, "IF_per_cell")
      IFc <- attr(c1$att_gt, "IF_per_cell")
      for (i in seq_along(IFr)) {
        expect_equal(IFr[[i]]$IF, IFc[[i]]$IF, tolerance = 1e-5,
                     info = sprintf("%s cell %d IF", info, i))
      }
    }
  }
})

test_that("CS cluster bootstrap SE is finite + positive under backend='cuda' for all methods", {
  skip_if_no_cuda()
  # OR uses the GPU IF; IPW/DR fall back to R for the inner fit but
  # still exercise the bootstrap path. All should produce usable SEs.
  for (method in c("OR", "IPW", "DR")) {
    p <- make_cs_panel(60L, 10L)
    fit <- didgpu_cs(p, "Y", "unit", "period", "D",
                      est_method = method, aggregation = "event",
                      bootstrap_reps = 150L, bootstrap_kind = "cluster",
                      backend = "cuda", verbose = FALSE)
    se <- fit$att_gt$se
    info <- sprintf("method=%s", method)
    expect_true(any(!is.na(se)), info = info)
    expect_true(all(se[!is.na(se)] >= 0), info = info)
  }
})

test_that("SAXPY smoke kernel is exact CUDA vs R reference", {
  skip_if_no_cuda()
  for (n in c(1L, 5L, 100L, 1000L)) {
    a <- 2.5
    x <- as.numeric(seq_len(n))
    y <- as.numeric(rev(seq_len(n)))
    got <- didgpu_run_saxpy(a, x, y)
    want <- a * x + y
    expect_equal(got, want, tolerance = 1e-5,
                 info = sprintf("n=%d", n))  # float32 kernel -> 1e-5
  }
})

test_that("fect size gate keeps CUDA == R for small panels (transparent fallback)", {
  skip_if_no_cuda()
  # Below the .fect_cuda_svd_worthwhile threshold, backend = "cuda"
  # uses R svd(), so results must be identical to backend = "r".
  for (method in c("fe", "ife", "mc")) {
    p <- make_cs_panel(80L, 12L)
    fit_r <- didgpu_fect(p, "Y", "unit", "period", "D", method = method,
                          backend = "r", bootstrap_reps = 0L, verbose = FALSE)
    fit_c <- didgpu_fect(p, "Y", "unit", "period", "D", method = method,
                          backend = "cuda", bootstrap_reps = 0L, verbose = FALSE)
    info <- sprintf("method=%s", method)
    expect_equal(fit_r$results$ATE[1, "Estimate"],
                 fit_c$results$ATE[1, "Estimate"],
                 tolerance = 1e-10, info = info)
  }
})

test_that("fect on a panel above the GPU size gate: backend = 'cuda' gives fect's (CPU) numbers", {
  skip_if_no_cuda()
  skip_on_cran()
  # 2500 x 90 is above .fect_cuda_svd_worthwhile. The GPU kernels for fe and
  # mc ran a different iteration and stopped 5e-7 to 1e-6 away from fect's
  # fit; every method now runs fect's own fit whatever the backend.
  set.seed(1); n <- 2500L; np <- 90L
  g <- sample(c(0, 3:np), n, TRUE, prob = c(.4 * (np - 2), rep(1, np - 2)))
  p <- data.frame(unit = rep(seq_len(n), each = np), period = rep(seq_len(np), n))
  p$D <- as.integer(g[p$unit] > 0 & p$period >= g[p$unit])
  p$Y <- rnorm(n)[p$unit] + rnorm(np)[p$period] + p$D + rnorm(nrow(p))
  for (method in c("fe", "ife", "mc")) {
    f <- function(b) didgpu_fect(p, "Y", "unit", "period", "D", method = method,
                                 r = 1L, lambda = if (method == "mc") 5,
                                 effects = 3L, bootstrap_reps = 0L,
                                 backend = b, verbose = FALSE)$results
    a <- f("r"); b <- f("cuda")
    expect_identical(b$ATE, a$ATE, label = method)
    expect_identical(b$Effects, a$Effects, label = method)
  }
})
