# Long regression tests: they run in the full local check (NOT_CRAN=true)
# but take too long for CRAN's check-time budget.
skip_on_cran()

# The estimators compute inside data.table's `[`, where a column of the data
# hides a local variable of the same name. A panel with a column called `G`
# used to change didgpu()'s results even when the call never mentioned it.
# These are the names that did so, in some estimator, before 0.2.1.
bad_names <- c("G", "N_inc", "by_cols", "cohort_cols", "direction", "t_min",
               "T_max", "T_max1", "tg_by", "cohort_c", "keep_g", "t_col",
               "b_col", "k", "tot", "dy", "dk", "nc", "nts", "rt", "cnt",
               "flag", "d", "time_XX", "group_XX", "outcome_XX",
               "treatment_XX", "present_XX")

name_panel <- function() {
  p <- as.data.frame(didgpu_simulate_panel(
    n_units = 40L, n_periods = 8L, frac_treated = 0.6, min_treat_period = 3L,
    max_treat_period = 6L, tau_profile = c(0.5, 1), seed = 1L))
  p$D <- as.integer(p$D >= 0.5)
  set.seed(3)
  p$ctl <- rnorm(nrow(p)); p$wt <- 1 + runif(nrow(p)); p$cl <- p$unit %% 12
  p$fx <- rnorm(40)[p$unit]
  p
}

# Each case: the columns it uses, and the numbers it returns.
name_cases <- list(
  didgpu = list(c("Y", "unit", "period", "D"), function(p, m) {
    r <- didgpu(p, m[1], m[2], m[3], m[4], effects = 2L, placebo = 1L,
                graph_off = TRUE, backend = "r")$results
    c(r$Effects, r$Placebos, r$ATE)
  }),
  didgpu_options = list(c("Y", "unit", "period", "D", "ctl", "wt", "cl"), function(p, m) {
    r <- didgpu(p, m[1], m[2], m[3], m[4], controls = m[5], weight = m[6],
                cluster = m[7], effects = 2L, placebo = 1L, graph_off = TRUE,
                backend = "r")$results
    c(r$Effects, r$Placebos, r$ATE)
  }),
  cs = list(c("Y", "unit", "period", "D", "fx"), function(p, m) {
    r <- didgpu_cs(p, m[1], m[2], m[3], m[4], covariates = m[5],
                   est_method = "DR", backend = "r", verbose = FALSE)
    c(r$aggregation$estimate, r$aggregation$se)
  }),
  freyaldenhoven = list(c("Y", "D", "unit", "period"), function(p, m) {
    r <- didgpu_freyaldenhoven(p, m[1], m[2], m[3], m[4], estimator = "OLS",
                               pre = 0L, post = 1L, verbose = FALSE)
    c(r$coefficients)
  }))

quiet <- function(e) suppressMessages(suppressWarnings(e))

test_that("the continuous-treatment estimators ignore column names", {
  skip_if_not_installed("splines2")
  set.seed(4)
  a <- data.frame(id = rep(1:120, 2), t = rep(1:2, each = 120))
  a$G <- ifelse(a$id <= 60, 0, 2)
  a$D <- ifelse(a$id <= 60, 0, (a$id - 60) / 60)
  a$Y <- rnorm(240) + a$D * (a$t == 2)
  b <- a; b$D <- ifelse(b$t == 1, 0, rnorm(120)[b$id])
  cs <- function(d, m) unlist(didgpu_cs_continuous(d, m[1], m[2], m[3], m[4], m[5],
    dvals = c(0.3, 0.6), degree = 2, bootstrap_reps = 3, verbose = FALSE)[1:7])
  dc <- function(d, m) unlist(didgpu_did_continuous(d, m[1], m[2], m[3], m[4],
    bootstrap_reps = 3, verbose = FALSE)[2:4])
  cols <- c("Y", "D", "G", "t", "id")
  for (nm in c("g", "dy", "dY", "dD", "base_period", "yv", "dv", "tname", "gname")) {
    for (i in 0:5) {
      x <- a; y <- b; m <- cols
      if (i == 0) { x[[nm]] <- -7.5; y[[nm]] <- -7.5 } else {
        names(x)[names(x) == cols[i]] <- nm; names(y)[names(y) == cols[i]] <- nm
        m[i] <- nm
      }
      expect_equal(cs(x, m), cs(a, cols), label = paste("cs", nm, i))
      if (i != 3) expect_equal(dc(y, m[c(1, 2, 5, 4)]), dc(b, cols[c(1, 2, 5, 4)]),
                               label = paste("did", nm, i))
    }
  }
})

test_that("an extra column never changes the results, whatever its name", {
  p <- name_panel()
  q <- p
  for (nm in bad_names) q[[nm]] <- rep(c(3.5, -1.25, 7), length.out = nrow(p))
  for (cs in names(name_cases)) {
    cols <- name_cases[[cs]][[1]]; f <- name_cases[[cs]][[2]]
    expect_identical(quiet(f(q, cols)), quiet(f(p, cols)), label = cs)
  }
  for (b in c("cpu", if (didgpu_has_cuda_support()) "cuda")) {
    f <- function(x) quiet(didgpu(x, "Y", "unit", "period", "D", effects = 2L,
      placebo = 1L, graph_off = TRUE, backend = b))$results[c("Effects", "Placebos")]
    expect_identical(f(q), f(p), label = b)
  }
})

test_that("didgpu_summarize_panel ignores other columns", {
  p <- name_panel(); q <- p; q$F_g <- 1
  f <- function(x) didgpu_summarize_panel(x, "Y", "unit", "period", "D", verbose = FALSE)
  expect_equal(f(q), f(p))
})

test_that("the columns used may have any name", {
  p <- name_panel()
  for (cs in names(name_cases)) {
    cols <- name_cases[[cs]][[1]]; f <- name_cases[[cs]][[2]]
    base <- quiet(f(p, cols))
    for (nm in c("G", "k", "tot", "d", "T_max")) for (i in seq_along(cols)) {
      q <- p; names(q)[names(q) == cols[i]] <- nm
      m <- cols; m[i] <- nm
      expect_equal(quiet(f(q, m)), base, tolerance = 1e-12,
                   label = paste(cs, cols[i], "called", nm))
    }
  }
})

test_that("results still carry the user's names", {
  p <- name_panel(); names(p)[names(p) == "fx"] <- "G"
  r <- quiet(didgpu(p, "Y", "unit", "period", "D", effects = 2L, graph_off = TRUE,
                    predict_het = list("G", -1), backend = "r"))
  expect_true(all(r$results$predict_het$covariate == "G"))
  expect_false(any(grepl("user_col", capture.output(print(r$results), str(r)))))
  for (nm in c("y_", "d_", "v")) {
    q <- p; names(q)[names(q) == "G"] <- nm
    h <- quiet(didgpu(q, "Y", "unit", "period", "D", effects = 2L, graph_off = TRUE,
                      predict_het = list(nm, -1), backend = "r"))
    expect_equal(h$results$predict_het$Estimate, r$results$predict_het$Estimate)
  }
  p$k <- 1
  s <- quiet(didgpu(p, "Y", "unit", "period", "D", effects = 2L, graph_off = TRUE,
                    save_sample = TRUE, backend = "r"))$save_sample
  expect_true(all(names(p) %in% names(s)))
})
