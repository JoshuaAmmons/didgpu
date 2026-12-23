# Bit-for-bit parity with the `did` package: ATT(g, t), its SE, and the
# dynamic (event-study) aggregation with ITS SE.
#
# didgpu_cs() delegates nothing -- it reimplements the estimator -- so the
# only way to keep the equivalence claim honest is to check it against the
# oracle. The per-cell estimators mirror DRDID function for function,
# because that is what did::att_gt() calls:
#     est_method = "reg" -> DRDID::reg_did_panel
#     est_method = "ipw" -> DRDID::std_ipw_did_panel
#     est_method = "dr"  -> DRDID::drdid_panel
#
# Why this file exists. The influence functions used to omit both the
# nuisance-estimation terms and the correct normalisers, and the
# aggregation had no SEs at all. Against did on a 200-unit panel the
# multiplier-bootstrap SEs came out at ~0.13x (OR) and ~0.50x (IPW/DR) of
# the truth -- confidence intervals two to eight times too narrow -- while
# every point estimate matched exactly. Point-estimate parity alone would
# not have caught it, so this file pins the SEs too.
#
# NOTE on pre-treatment cells: didgpu uses a universal base period and did
# defaults to a varying one, so ATT(g, t) for t < g legitimately differs.
# Parity is asserted on post-treatment cells and non-negative event times.

# Minutes of bootstrap or repeated fits: too slow for CRAN's time limit.
skip_on_cran()

skip_if_no_did <- function() testthat::skip_if_not_installed("did")

.parity_panel <- function(seed = 17L, n_units = 200L, with_X = FALSE) {
  set.seed(seed)
  n_periods <- 12L
  ufe <- stats::rnorm(n_units, 0, 1)
  tfe <- stats::rnorm(n_periods, 0, 0.3)
  Fg <- rep(Inf, n_units)
  tr <- sort(sample(seq_len(n_units), as.integer(n_units * 0.6)))
  Fg[tr] <- sample(seq(3L, n_periods - 1L), length(tr), replace = TRUE)
  p <- expand.grid(unit = seq_len(n_units), period = seq_len(n_periods))
  p$D <- as.integer(p$period >= Fg[p$unit])
  p$Y <- ufe[p$unit] + tfe[p$period] + 1.0 * p$D +
         stats::rnorm(nrow(p), 0, 0.4)
  # did wants gname numeric with 0 for never-treated. An INTEGER column
  # makes did coerce Inf to NA internally, silently destroying the
  # never-treated group -- keep this double.
  p$G <- as.numeric(ifelse(is.finite(Fg[p$unit]), Fg[p$unit], 0))
  if (with_X) {
    xu <- stats::rnorm(n_units)
    p$x1 <- xu[p$unit]
    p$Y <- p$Y + 0.5 * p$x1
  }
  p[order(p$unit, p$period), ]
}

.did_map <- c(OR = "reg", IPW = "ipw", DR = "dr")

.fit_pair <- function(p, em, with_X) {
  xf <- if (with_X) ~x1 else ~1
  ref <- suppressMessages(suppressWarnings(did::att_gt(
    yname = "Y", tname = "period", idname = "unit", gname = "G",
    xformla = xf, data = p, control_group = "nevertreated",
    est_method = .did_map[[em]], bstrap = FALSE, cband = FALSE)))
  ours <- didgpu_cs(df = p, outcome = "Y", group = "unit", time = "period",
                    treatment = "D", control_group = "never",
                    est_method = em,
                    covariates = if (with_X) "x1" else NULL,
                    aggregation = "event", bootstrap_reps = 0L,
                    backend = "r", verbose = FALSE)
  list(ref = ref, ours = ours)
}

# Per-cell SE implied by the influence function, in DRDID's convention.
.cell_se <- function(fit) {
  IF <- attr(fit$att_gt, "IF_per_cell")
  vapply(seq_along(IF), function(k) {
    cl <- IF[[k]]
    if (is.null(cl) || !length(cl$IF)) return(NA_real_)
    nn <- length(cl$IF)
    stats::sd(cl$IF) * sqrt(nn - 1) / nn
  }, numeric(1))
}

test_that("ATT(g,t) and its SE match did::att_gt for every est_method", {
  skip_if_no_did()
  for (with_X in c(FALSE, TRUE)) {
    p <- .parity_panel(with_X = with_X)
    for (em in c("OR", "IPW", "DR")) {
      fp <- .fit_pair(p, em, with_X)
      o <- data.frame(g = fp$ours$att_gt$g, t = fp$ours$att_gt$t,
                      att = fp$ours$att_gt$att, se = .cell_se(fp$ours))
      d <- data.frame(g = fp$ref$group, t = fp$ref$t,
                      att_d = fp$ref$att, se_d = fp$ref$se)
      m <- merge(o, d, by = c("g", "t"))
      m <- m[m$t >= m$g & is.finite(m$se) & is.finite(m$se_d), ]
      expect_gt(nrow(m), 20L)
      lbl <- paste(em, "X =", with_X)
      expect_lt(max(abs(m$att - m$att_d)), 1e-10, label = paste("ATT", lbl))
      expect_lt(max(abs(m$se  - m$se_d)),  1e-10, label = paste("SE",  lbl))
      # The fit reports the same SE (and NA where did reports NA).
      a <- merge(data.frame(g = fp$ours$att_gt$g, t = fp$ours$att_gt$t,
                            se = fp$ours$att_gt$se), d, by = c("g", "t"))
      expect_identical(is.na(a$se), is.na(a$se_d), label = paste("NA SE", lbl))
      expect_lt(max(abs(a$se - a$se_d), na.rm = TRUE), 1e-10,
                label = paste("stored SE", lbl))
    }
  }
})

test_that("event-study aggregation and its SE match did::aggte(dynamic)", {
  skip_if_no_did()
  for (with_X in c(FALSE, TRUE)) {
    p <- .parity_panel(with_X = with_X)
    for (em in c("OR", "IPW", "DR")) {
      fp <- .fit_pair(p, em, with_X)
      ag <- suppressMessages(suppressWarnings(
        did::aggte(fp$ref, type = "dynamic", bstrap = FALSE, cband = FALSE)))
      d1 <- data.frame(event_time = ag$egt, est_d = ag$att.egt,
                       se_d = ag$se.egt)
      m <- merge(fp$ours$aggregation, d1, by = "event_time")
      m <- m[m$event_time >= 0 & is.finite(m$se) & is.finite(m$se_d), ]
      expect_gt(nrow(m), 5L)
      lbl <- paste(em, "X =", with_X)
      expect_lt(max(abs(m$estimate - m$est_d)), 1e-10,
                label = paste("agg est", lbl))
      expect_lt(max(abs(m$se - m$se_d)), 1e-10,
                label = paste("agg SE", lbl))
    }
  }
})

test_that("the aggregation table carries SEs and CIs", {
  # Regression: .cs_aggregate() used to propagate point estimates only, so
  # every aggregate SE was absent and didgpu_tidy() reported NA for them.
  p <- .parity_panel()
  f <- didgpu_cs(df = p, outcome = "Y", group = "unit", time = "period",
                 treatment = "D", aggregation = "event",
                 bootstrap_reps = 0L, backend = "r", verbose = FALSE)
  expect_true(all(c("se", "ci_low", "ci_high") %in% names(f$aggregation)))
  expect_true(any(is.finite(f$aggregation$se)))
  fin <- f$aggregation[is.finite(f$aggregation$se), ]
  expect_true(all(fin$ci_low < fin$estimate & fin$estimate < fin$ci_high))
})

test_that("multiplier and cluster bootstrap SEs now agree with each other", {
  # The multiplier bootstrap consumes the influence functions; the cluster
  # bootstrap recomputes from scratch. They disagreed by a factor of two
  # to eight while the IFs were wrong.
  p <- .parity_panel(n_units = 120L)
  f1 <- didgpu_cs(df = p, outcome = "Y", group = "unit", time = "period",
                  treatment = "D", est_method = "DR", bootstrap_reps = 400L,
                  bootstrap_kind = "multiplier", seed = 1, backend = "r",
                  verbose = FALSE)
  f2 <- didgpu_cs(df = p, outcome = "Y", group = "unit", time = "period",
                  treatment = "D", est_method = "DR", bootstrap_reps = 400L,
                  bootstrap_kind = "cluster", seed = 1, backend = "r",
                  verbose = FALSE)
  m <- merge(data.frame(g = f1$att_gt$g, t = f1$att_gt$t, se1 = f1$att_gt$se),
             data.frame(g = f2$att_gt$g, t = f2$att_gt$t, se2 = f2$att_gt$se),
             by = c("g", "t"))
  m <- m[m$t >= m$g & is.finite(m$se1) & is.finite(m$se2), ]
  expect_gt(nrow(m), 10L)
  # Both are noisy at B = 400, so this is a sanity band, not equality.
  expect_lt(abs(stats::median(m$se1 / m$se2) - 1), 0.15)
})

test_that("the pre-test is did's Wald pre-test, the placebos its event study", {
  skip_if_no_did()
  for (with_X in c(FALSE, TRUE)) {
    p <- .parity_panel(with_X = with_X)
    for (em in c("OR", "IPW", "DR")) {
      fp <- .fit_pair(p, em, with_X)
      lbl <- paste(em, "X =", with_X)
      expect_equal(fp$ours$placebo$wald_stat, as.numeric(fp$ref$W),
                   tolerance = 1e-10, label = paste("W", lbl))
      # did rounds the p-value to 5 decimals
      expect_identical(fp$ours$placebo$joint_pval, as.numeric(fp$ref$Wpval),
                       label = paste("p", lbl))
      ev <- suppressMessages(suppressWarnings(
        did::aggte(fp$ref, type = "dynamic", bstrap = FALSE, cband = FALSE)))
      m <- merge(fp$ours$placebo$per_event,
                 data.frame(event_time = ev$egt, e = ev$att.egt, s = ev$se.egt))
      expect_gt(nrow(m), 0L)
      expect_equal(m$estimate, m$e, tolerance = 1e-10, label = paste("pre est", lbl))
      expect_equal(m$se, m$s, tolerance = 1e-10, label = paste("pre SE", lbl))
    }
  }
})

test_that("every aggregation, its overall summary and the window options equal did::aggte", {
  skip_if_no_did()
  p <- .parity_panel(n_units = 120L, with_X = TRUE)
  fp <- .fit_pair(p, "DR", TRUE)
  type <- c(event = "dynamic", group = "group", calendar = "calendar",
            overall = "simple")
  cases <- list(list("event"), list("event", min_e = -3, max_e = 2),
                list("event", balance_e = 2), list("event", balance_e = 1, min_e = 0),
                list("group"), list("group", max_e = 1), list("calendar"),
                list("overall"), list("overall", max_e = 2))
  for (cs in cases) {
    ty <- cs[[1]]; w <- cs[-1]
    ag <- suppressMessages(suppressWarnings(do.call(did::aggte, c(list(fp$ref,
      type = type[[ty]], bstrap = FALSE, cband = FALSE), w))))
    ours <- do.call(didgpu_cs_aggregate, c(list(fp$ours, ty), w))$aggregation
    lbl <- paste(ty, paste(names(w), unlist(w), collapse = " "))
    if (ty == "overall") {
      expect_equal(ours$estimate, ag$overall.att, tolerance = 1e-10, label = lbl)
      expect_equal(ours$se, ag$overall.se, tolerance = 1e-10, label = lbl)
      next
    }
    expect_equal(ours[[1]], as.numeric(ag$egt), label = paste(lbl, "levels"))
    expect_equal(ours$estimate, ag$att.egt, tolerance = 1e-10, label = lbl)
    expect_equal(ours$se, ag$se.egt, tolerance = 1e-10, label = lbl)
    ov <- attr(ours, "overall")
    expect_equal(ov$estimate, ag$overall.att, tolerance = 1e-10,
                 label = paste(lbl, "overall"))
    expect_equal(ov$se, ag$overall.se, tolerance = 1e-10,
                 label = paste(lbl, "overall SE"))
  }
  expect_warning(didgpu_cs_aggregate(fp$ours, "calendar", max_e = 2), "ignored")
  expect_error(didgpu_cs_aggregate(fp$ours, "event", min_e = 50), "window")
  expect_error(didgpu_cs_aggregate(fp$ours, "event", balance_e = -1), "whole")
  td <- didgpu_tidy(didgpu_cs_aggregate(fp$ours, "group"))
  expect_equal(td$term[td$kind == "aggregate"],
               paste0("group_", sort(unique(p$G[p$G > 0]))))
  expect_equal(td$term[td$kind == "overall"], "group_overall")
  expect_output(print(fp$ours), "Overall summary")
})

test_that("min_e, max_e and balance_e follow did's GitHub version (2.5.1.906)", {
  skip_if_no_did()
  # An irregular calendar, so that event times in time units and in counted
  # periods differ, and so that some cohorts miss event times.
  p <- .parity_panel(n_units = 120L)
  cal <- c(1, 2, 3, 5, 6, 7, 9, 10, 11, 13, 14, 15)
  p$period <- cal[p$period]
  p$G[p$G > 0] <- cal[p$G[p$G > 0]]
  fp <- .fit_pair(p, "OR", FALSE)
  a <- fp$ours$att_gt
  e <- a$t - a$g
  w <- if ("n_cohort" %in% names(a)) a$n_cohort else a$n_treated
  # min_e and max_e bound e = t - g, in time units, for "group" and "overall".
  gr <- didgpu_cs_aggregate(fp$ours, "group", min_e = 1, max_e = 4)$aggregation
  for (k in seq_len(nrow(gr))) {
    s <- a$g == gr$g[k] & e >= 1 & e <= 4
    expect_equal(gr$estimate[k], mean(a$att[s]), tolerance = 1e-12)
  }
  s <- e >= 1 & e <= 4
  expect_equal(didgpu_cs_aggregate(fp$ours, "overall", min_e = 1,
                                   max_e = 4)$aggregation$estimate,
               sum(a$att[s] * w[s]) / sum(w[s]), tolerance = 1e-12)
  # balance_e keeps the cohorts with an estimate at every event time from 0
  # to balance_e that the eligible cohorts' cells hold.
  ev <- didgpu_cs_aggregate(fp$ours, "event", balance_e = 2)$aggregation
  elig <- max(a$t) - a$g >= 2
  need <- unique(e[elig & e >= 0 & e <= 2])
  keep <- Filter(function(g) all(need %in% e[a$g == g]), unique(a$g[elig]))
  expect_gt(length(keep), 0L)
  expect_lt(length(keep), length(unique(a$g[elig])))
  for (k in seq_len(nrow(ev))) {
    s <- e == ev$event_time[k] & a$g %in% keep
    expect_equal(ev$estimate[k], sum(a$att[s] * w[s]) / sum(w[s]),
                 tolerance = 1e-12)
  }
  expect_warning(didgpu_cs_aggregate(fp$ours, "group", balance_e = 1),
                 "only applies")
  expect_error(didgpu_cs_aggregate(fp$ours, "overall", min_e = 40),
               "within the requested window")
  expect_error(didgpu_cs_aggregate(fp$ours, "group", min_e = 40),
               "No groups have non-missing")
  expect_error(didgpu_cs_aggregate(fp$ours, "event", balance_e = 4),
               "every observed post-treatment event time")
  # did 2.5.1 (CRAN) ignores min_e for these two and counts max_e in periods.
  skip_if(utils::packageVersion("did") <= "2.5.1",
          "did 2.5.1 applies the older window rules")
  type <- c(event = "dynamic", group = "group", overall = "simple")
  cases <- list(list("group", min_e = 1), list("group", max_e = 2),
                list("group", min_e = 2, max_e = 6),
                list("overall", min_e = 1), list("overall", max_e = 3),
                list("event", balance_e = 2), list("event", balance_e = 1, min_e = -2))
  # didgpu drops cells and cohorts left without an estimate as did does with
  # na.rm = TRUE (with na.rm = FALSE did stops on a cohort the window empties).
  for (cs in cases) {
    ty <- cs[[1]]; wn <- cs[-1]
    ag <- suppressMessages(suppressWarnings(do.call(did::aggte, c(list(fp$ref,
      type = type[[ty]], bstrap = FALSE, cband = FALSE, na.rm = TRUE), wn))))
    ours <- do.call(didgpu_cs_aggregate, c(list(fp$ours, ty), wn))$aggregation
    lbl <- paste(ty, paste(names(wn), unlist(wn), collapse = " "))
    if (ty == "overall") {
      expect_equal(ours$estimate, ag$overall.att, tolerance = 1e-10, label = lbl)
      expect_equal(ours$se, ag$overall.se, tolerance = 1e-10, label = lbl)
      next
    }
    expect_equal(ours[[1]], as.numeric(ag$egt), label = paste(lbl, "levels"))
    expect_equal(ours$estimate, ag$att.egt, tolerance = 1e-10, label = lbl)
    expect_equal(ours$se, ag$se.egt, tolerance = 1e-10, label = lbl)
    ov <- attr(ours, "overall")
    expect_equal(ov$estimate, ag$overall.att, tolerance = 1e-10,
                 label = paste(lbl, "overall"))
    expect_equal(ov$se, ag$overall.se, tolerance = 1e-10,
                 label = paste(lbl, "overall SE"))
  }
})

test_that("time-varying covariates are taken from the earlier period of each cell, as in did", {
  skip_if_no_did()
  # didgpu used each unit's first-period covariates; did uses those of the
  # earlier of the two periods a cell compares. The two agree only when the
  # covariates do not change over time, as in every panel above.
  p <- .parity_panel(n_units = 150L, with_X = TRUE)
  set.seed(9)
  p$x1 <- p$x1 + stats::rnorm(nrow(p)) + 0.1 * p$period
  p$Y <- p$Y + 0.6 * p$x1
  for (bp in c("varying", "universal")) for (em in c("OR", "IPW", "DR")) {
    ref <- suppressMessages(suppressWarnings(did::att_gt(
      yname = "Y", tname = "period", idname = "unit", gname = "G", xformla = ~x1,
      data = p, control_group = "notyettreated", est_method = .did_map[[em]],
      base_period = bp, bstrap = FALSE, cband = FALSE)))
    ours <- didgpu_cs(df = p, outcome = "Y", group = "unit", time = "period",
                      treatment = "D", control_group = "notyet", est_method = em,
                      covariates = "x1", base_period = bp, backend = "r",
                      verbose = FALSE)
    m <- merge(data.frame(g = ref$group, t = ref$t, a = ref$att, s = ref$se),
               ours$att_gt[, c("g", "t", "att", "se")])
    lbl <- paste(em, bp)
    expect_equal(nrow(m), length(ref$att), label = lbl)
    expect_equal(m$att, m$a, tolerance = 1e-10, label = lbl)
    expect_equal(m$se, m$s, tolerance = 1e-10, label = paste(lbl, "SE"))
  }
})

test_that("near separation, the overlap check flags the cells did flags", {
  skip_if_no_did()
  # A cohort of one unit and two covariates: the propensity logit is close
  # to separated and the cell is NA in did when its fit, by fastglm, reaches
  # 0.999. didgpu fitted that logit with glm.fit() and missed some of them.
  n_cmp <- 0L
  for (s in 1:12) {
    set.seed(s); n <- 30L; np <- 6L
    g <- c(5, sample(c(0, 3, 4), n - 1L, TRUE, prob = c(.6, .2, .2)))
    p <- data.frame(unit = rep(seq_len(n), each = np), period = rep(seq_len(np), n))
    p$G <- g[p$unit]; p$D <- as.integer(p$G > 0 & p$period >= p$G)
    p$x1 <- stats::rnorm(nrow(p)); p$x2 <- stats::rnorm(nrow(p))
    p$Y <- stats::rnorm(n)[p$unit] + p$D + 0.5 * p$x1 + stats::rnorm(nrow(p))
    ref <- suppressMessages(suppressWarnings(did::att_gt(
      "Y", "period", "unit", "G", xformla = ~x1 + x2, data = p,
      est_method = "ipw", bstrap = FALSE, cband = FALSE)))
    ours <- suppressWarnings(didgpu_cs(p, "Y", "unit", "period", "D",
      est_method = "IPW", covariates = c("x1", "x2"), backend = "r",
      verbose = FALSE))
    m <- merge(data.frame(g = ref$group, t = ref$t, a = ref$att),
               ours$att_gt[, c("g", "t", "att")])
    expect_identical(is.na(m$att), is.na(m$a), label = paste("seed", s))
    k <- !is.na(m$a)
    expect_equal(m$att[k], m$a[k], tolerance = 1e-8, label = paste("seed", s))
    n_cmp <- n_cmp + sum(is.na(m$a))
  }
  expect_gt(n_cmp, 0L)
})
