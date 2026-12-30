# Tests for didgpu_cs_continuous() — Callaway-Goodman-Bacon-Sant'Anna (2024).

# A 2-period continuous-dose panel: half never-treated (G=0, D=0), half
# treated at period 2 with a continuous dose and a concave dose-response.
make_cont_panel <- function(seed = 1L, nU = 400L) {
  set.seed(seed)
  half <- nU %/% 2L
  G <- rep(c(0, 2), times = c(nU - half, half))
  D <- ifelse(G == 2, stats::runif(nU, 0.1, 1), 0)
  a <- stats::rnorm(nU)
  d <- data.frame(id = rep(seq_len(nU), each = 2L),
                  time_period = rep(1:2, times = nU),
                  G = rep(G, each = 2L), D = rep(D, each = 2L))
  d$Y <- a[d$id] + 0.3 * d$time_period +
         ifelse(d$time_period == 2L, 2 * d$D - 1.2 * d$D^2, 0) +
         stats::rnorm(nrow(d), 0, 0.3)
  d
}

test_that("dose-response has the documented structure", {
  skip_if_not_installed("splines2")
  d <- make_cont_panel()
  r <- didgpu_cs_continuous(d, "Y", "D", "G", "time_period", "id",
                            dvals = seq(0.2, 0.9, length.out = 5), degree = 3,
                            num_knots = 2, bootstrap_reps = 0, verbose = FALSE)
  expect_s3_class(r, "didgpu_cs_continuous_result")
  expect_length(r$att.d, 5L); expect_length(r$acrt.d, 5L)
  expect_true(all(is.finite(r$att.d)) && all(is.finite(r$acrt.d)))
  expect_true(is.finite(r$overall_att) && is.finite(r$overall_acrt))
})

test_that("recovers a roughly concave dose-response (ACRT decreasing)", {
  skip_if_not_installed("splines2")
  d <- make_cont_panel(seed = 5L, nU = 1500L)
  # degree >= 2 so the spline derivative (ACRT) can vary; degree 1 would give
  # a constant ACRT. The DGP marginal effect 2 - 2.4*d is decreasing.
  r <- didgpu_cs_continuous(d, "Y", "D", "G", "time_period", "id",
                            dvals = c(0.2, 0.8), degree = 2, num_knots = 0,
                            bootstrap_reps = 0, verbose = FALSE)
  expect_gt(r$acrt.d[1], r$acrt.d[2])
})

test_that("bootstrap SEs are finite and non-negative", {
  skip_if_not_installed("splines2")
  d <- make_cont_panel()
  r <- didgpu_cs_continuous(d, "Y", "D", "G", "time_period", "id",
                            degree = 3, num_knots = 1, bootstrap_reps = 50,
                            seed = 2L, verbose = FALSE)
  expect_true(all(is.finite(r$att.d_se)) && all(r$att.d_se >= 0))
  expect_true(all(is.finite(r$acrt.d_se)))
  expect_length(r$att.d_lower, length(r$dose))
})

test_that("errors on misuse", {
  skip_if_not_installed("splines2")
  d <- make_cont_panel()
  expect_error(didgpu_cs_continuous(d, "nope", "D", "G", "time_period", "id",
                                    verbose = FALSE), "column not in df")
  d2 <- d; d2$G[d2$id %in% 1:40] <- 1L     # inject a second treated cohort
  expect_error(didgpu_cs_continuous(d2, "Y", "D", "G", "time_period", "id",
                                    verbose = FALSE), "single treated cohort")
})

test_that("print runs and returns invisibly", {
  skip_if_not_installed("splines2")
  d <- make_cont_panel()
  r <- didgpu_cs_continuous(d, "Y", "D", "G", "time_period", "id",
                            degree = 3, num_knots = 1, bootstrap_reps = 0, verbose = FALSE)
  expect_output(print(r), "continuous-treatment")
  expect_identical(withVisible(print(r))$visible, FALSE)
})

# The effect is an exact cubic in the dose, so a cubic spline must return it and
# its derivative at any dose, not only when dvals spans the range of doses.
test_that("the dose-response is exact inside the range of doses", {
  skip_if_not_installed("splines2")
  dose <- c(rep(0, 50), seq(0.05, 1, length.out = 150))
  f  <- function(x) 1 + 2 * x - 3 * x^2 + 1.5 * x^3
  f1 <- function(x) 2 - 6 * x + 4.5 * x^2
  d <- data.frame(id = rep(1:200, 2), t = rep(1:2, each = 200), D = rep(dose, 2),
                  G = rep(ifelse(dose > 0, 2, 0), 2),
                  Y = c(rep(0, 200), 0.3 + ifelse(dose > 0, f(dose), 0)))
  for (dv in list(c(0.3, 0.5, 0.7), 0.4)) for (k in c(0, 2)) {
    r <- didgpu_cs_continuous(d, "Y", "D", "G", "t", "id", dvals = dv,
                              degree = 3, num_knots = k, bootstrap_reps = 0,
                              verbose = FALSE)
    expect_equal(r$att.d, f(dv), tolerance = 1e-8)
    expect_equal(r$acrt.d, f1(dv), tolerance = 1e-8)
  }
})

test_that("bootstrap SEs agree with the analytical ones", {
  skip_if_not_installed("splines2")
  d <- make_cont_panel(); dv <- c(0.3, 0.5, 0.8)
  r <- didgpu_cs_continuous(d, "Y", "D", "G", "time_period", "id", dvals = dv,
                            degree = 2, num_knots = 0, bootstrap_reps = 4000,
                            verbose = FALSE)
  dy <- d$Y[d$time_period == 2] - d$Y[d$time_period == 1]
  x <- d$D[d$time_period == 1]; tr <- x > 0
  X <- outer(x[tr], 0:2, `^`); br <- solve(crossprod(X))
  e <- dy[tr] - as.numeric(X %*% (br %*% crossprod(X, dy[tr])))
  V <- br %*% crossprod(X * e) %*% br
  P <- outer(dv, 0:2, `^`); Q <- cbind(0, 1, 2 * dv)
  se <- sqrt(diag(P %*% V %*% t(P)) + mean((dy[!tr] - mean(dy[!tr]))^2) / sum(!tr))
  expect_equal(r$att.d_se, se, tolerance = 0.05)
  expect_equal(r$acrt.d_se, sqrt(diag(Q %*% V %*% t(Q))), tolerance = 0.05)
})

# ATT(d)/ACRT(d) match contdid::cont_did. Before 0.1.3 contdid evaluated the
# curve with a different basis from the one it fitted.
test_that("ATT(d) and ACRT(d) match contdid::cont_did", {
  skip_if_not_installed("splines2")
  skip_if_not_installed("contdid", "0.1.3")
  set.seed(1); d <- contdid::simulate_contdid_data(n = 600, num_time_periods = 2)
  dv <- seq(0.2, 0.9, length.out = 5)
  ref <- suppressWarnings(contdid::cont_did(
    yname = "Y", dname = "D", gname = "G", tname = "time_period", idname = "id",
    data = d, target_parameter = "level", aggregation = "dose",
    treatment_type = "continuous", control_group = "nevertreated",
    degree = 3, num_knots = 2, dvals = dv, bstrap = FALSE, cband = FALSE))
  ours <- didgpu_cs_continuous(d, "Y", "D", "G", "time_period", "id",
                               dvals = dv, degree = 3, num_knots = 2,
                               bootstrap_reps = 0, verbose = FALSE)
  expect_equal(ours$att.d,  as.numeric(ref$att.d),  tolerance = 1e-9)
  expect_equal(ours$acrt.d, as.numeric(ref$acrt.d), tolerance = 1e-9)
  expect_equal(ours$overall_att,  ref$overall_att,  tolerance = 1e-9)
  expect_equal(ours$overall_acrt, ref$overall_acrt, tolerance = 1e-9)
})

test_that("control_group other than \"nevertreated\" stops (it was ignored)", {
  skip_if_not_installed("splines2")
  d <- make_cont_panel()
  expect_error(didgpu_cs_continuous(d, "Y", "D", "G", "time_period", "id",
                                    control_group = "notyettreated", verbose = FALSE),
               "Only control_group")
})
