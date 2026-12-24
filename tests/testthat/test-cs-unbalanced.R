# Callaway-Sant'Anna on unbalanced panels, and the base period, must
# match did::att_gt + aggte.
#
# Regressions:
#   * On an unbalanced panel didgpu_cs() used, cell by cell, whatever
#     units happened to be observed in both periods -- matching NEITHER of
#     did's modes. did either balances the panel first (the default,
#     allow_unbalanced_panel = FALSE) or switches to DRDID's
#     repeated-cross-section estimators (allow_unbalanced_panel = TRUE).
#     On a real application's non-trade sales-growth panel the overall
#     ATT was -0.060 against did's -0.096.
#   * didgpu_cs() always used the universal base period (g - 1 for every
#     cell) while did defaults to "varying", so every pre-treatment cell
#     of the event study differed under defaults.
#   * With control_group = "notyet" and a universal base, did picks
#     not-yet-treated controls by the LATER of the two periods compared;
#     didgpu used the current one.
#   * Cohorts were always inferred from the treatment column. When a
#     unit's adoption-period row is missing it lands in a later cohort;
#     did reads the cohort from gname. `first_treat` now takes it.
#
# did 2.3.0 has two bugs this file steers around, both fixed in 2.5.0:
#   * an INTEGER gname silently removes the never-treated group
#     (bcallaway11/did#264) -- the simulators here store it as double;
#   * with allow_unbalanced_panel = TRUE its influence functions land on
#     the wrong units, so every SE that combines cells depends on how the
#     units happen to be numbered. Those SEs are only compared against
#     did >= 2.5.0. Point estimates and per-cell SEs are unaffected and
#     are compared against any version.

.cu_panel <- function(seed, nu = 300L, np = 10L, drop = 0) {
  set.seed(seed)
  g <- sample(c(0, 4:8), nu, TRUE, prob = c(0.35, rep(0.13, 5)))
  d <- data.table::CJ(id = seq_len(nu), t = seq_len(np))
  d[, gv := as.numeric(g[id])]            # double: see did#264 above
  d[, D := as.integer(gv > 0 & t >= gv)]
  ufe <- stats::rnorm(nu); tfe <- stats::rnorm(np, 0, 0.3)
  d[, y := ufe[id] + tfe[t] + 0.5 * D * (1 + 0.1 * (t - gv)) +
         stats::rnorm(.N, 0, 0.5)]
  if (drop > 0) d <- d[stats::runif(.N) > drop | t == 1L]
  as.data.frame(d)
}
.cu_ours <- function(d, m, bp, unb, cg = "never") {
  suppressMessages(suppressWarnings(didgpu_cs(
    d, "y", "id", "t", "D", control_group = cg, est_method = m,
    aggregation = "event", base_period = bp, allow_unbalanced_panel = unb,
    first_treat = "gv", backend = "r", verbose = FALSE)))
}
.cu_ref <- function(d, m, bp, unb, cg = "never") {
  suppressMessages(suppressWarnings(did::att_gt(
    yname = "y", tname = "t", idname = "id", gname = "gv", data = d,
    control_group = c(never = "nevertreated", notyet = "notyettreated")[[cg]],
    est_method = c(OR = "reg", IPW = "ipw", DR = "dr")[[m]],
    base_period = bp, allow_unbalanced_panel = unb, bstrap = FALSE,
    cband = FALSE, print_details = FALSE)))
}
.cu_check <- function(d, m, bp, unb, cg = "never", combined_se = TRUE) {
  lbl <- sprintf("%s, %s, base %s, unbalanced %s", m, cg, bp, unb)
  ours <- .cu_ours(d, m, bp, unb, cg); ref <- .cu_ref(d, m, bp, unb, cg)
  a <- data.table::as.data.table(ours$att_gt)
  j <- merge(data.table::data.table(g = ref$group, t = ref$t, r = ref$att,
                                    r_se = ref$se),
             a[, list(g, t, att)], by = c("g", "t"), all = TRUE)
  expect_equal(is.na(j$att), is.na(j$r), label = paste(lbl, "NA cells"))
  expect_equal(j$att, j$r, tolerance = 1e-10, label = paste(lbl, "ATT(g,t)"))
  ev_r <- suppressWarnings(did::aggte(ref, type = "dynamic", na.rm = TRUE, bstrap = FALSE))
  s_r  <- suppressWarnings(did::aggte(ref, type = "simple",  na.rm = TRUE, bstrap = FALSE))
  ev_o <- data.table::as.data.table(ours$aggregation)
  s_o  <- data.table::as.data.table(didgpu_cs_aggregate(ours, "overall")$aggregation)
  ej <- merge(data.table::data.table(e = ev_r$egt, est = ev_r$att.egt, se = ev_r$se.egt),
              ev_o[, list(e = event_time, est_o = estimate, se_o = se)], by = "e")
  expect_equal(nrow(ej), length(ev_r$egt), label = paste(lbl, "event rows"))
  expect_equal(ej$est_o, ej$est, tolerance = 1e-10, label = paste(lbl, "event est"))
  expect_equal(s_o$estimate, s_r$overall.att, tolerance = 1e-10,
               label = paste(lbl, "overall ATT"))
  if (combined_se) {
    expect_equal(ej$se_o, ej$se, tolerance = 1e-10, label = paste(lbl, "event SE"))
    expect_equal(s_o$se, s_r$overall.se, tolerance = 1e-10,
                 label = paste(lbl, "overall SE"))
  }
}
.did_fixed_rc <- function() {
  requireNamespace("did", quietly = TRUE) &&
    utils::packageVersion("did") >= "2.5.0"
}

test_that("balanced panels match did under both base periods", {
  skip_if_not_installed("did")
  d <- .cu_panel(1)
  for (m in c("OR", "IPW", "DR")) for (bp in c("varying", "universal")) {
    .cu_check(d, m, bp, unb = FALSE)
  }
})

test_that("the not-yet-treated control group matches did, incl. universal base", {
  skip_if_not_installed("did")
  d <- .cu_panel(4)
  for (bp in c("varying", "universal")) .cu_check(d, "OR", bp, unb = FALSE, cg = "notyet")
})

test_that("unbalanced panel, default: balanced first, as did does", {
  skip_if_not_installed("did")
  d <- .cu_panel(2, drop = 0.2)
  for (m in c("OR", "IPW", "DR")) .cu_check(d, m, "varying", unb = FALSE)
})

test_that("allow_unbalanced_panel = TRUE: did's repeated-cross-section path", {
  skip_if_not_installed("did")
  d <- .cu_panel(2, drop = 0.2)
  fixed <- .did_fixed_rc()
  for (m in c("OR", "IPW", "DR")) for (bp in c("varying", "universal")) {
    .cu_check(d, m, bp, unb = TRUE, combined_se = fixed)
  }
})

test_that("allow_unbalanced_panel = TRUE with a covariate matches did and DRDID >= 1.4.0", {
  # DRDID 1.4.0 corrected the sign of the pre-period outcome-regression terms
  # in drdid_rc()'s influence function; didgpu follows the corrected sign, so
  # the DR standard errors are compared only against DRDID >= 1.4.0.
  skip_if_not_installed("did")
  d <- .cu_panel(2, drop = 0.2)
  set.seed(5); d$x1 <- stats::rnorm(max(d$id))[d$id]
  d$y <- d$y + 0.4 * d$x1 * d$t / 10
  new_drdid <- utils::packageVersion("DRDID") >= "1.4.0" && .did_fixed_rc()
  for (m in c("OR", "IPW", "DR")) for (cg in c("never", "notyet")) {
    lbl <- sprintf("%s, %s, covariate", m, cg)
    ours <- suppressMessages(suppressWarnings(didgpu_cs(
      d, "y", "id", "t", "D", control_group = cg, est_method = m,
      covariates = "x1", aggregation = "event", allow_unbalanced_panel = TRUE,
      first_treat = "gv", backend = "r", verbose = FALSE)))
    ref <- suppressMessages(suppressWarnings(did::att_gt(
      yname = "y", tname = "t", idname = "id", gname = "gv", xformla = ~x1,
      data = d, control_group = c(never = "nevertreated", notyet = "notyettreated")[[cg]],
      est_method = c(OR = "reg", IPW = "ipw", DR = "dr")[[m]],
      allow_unbalanced_panel = TRUE, bstrap = FALSE, cband = FALSE,
      print_details = FALSE)))
    a <- data.table::as.data.table(ours$att_gt)
    j <- merge(data.table::data.table(g = ref$group, t = ref$t, r = ref$att),
               a[, list(g, t, att)], by = c("g", "t"))
    expect_equal(j$att, j$r, tolerance = 1e-10, label = paste(lbl, "ATT(g,t)"))
    if (m != "DR" || new_drdid) {
      ev_r <- suppressWarnings(did::aggte(ref, type = "dynamic", na.rm = TRUE, bstrap = FALSE))
      ej <- merge(data.table::data.table(e = ev_r$egt, se = ev_r$se.egt),
                  data.table::as.data.table(ours$aggregation)[, list(e = event_time, se_o = se)],
                  by = "e")
      expect_equal(nrow(ej), length(ev_r$egt), label = paste(lbl, "event rows"))
      expect_equal(ej$se_o, ej$se, tolerance = 1e-10, label = paste(lbl, "event SE"))
    }
  }
})

test_that("repeated-cross-section SEs do not depend on unit numbering", {
  # The property did 2.3.0 lacked. Holds for didgpu regardless of the did
  # version installed.
  d <- .cu_panel(2, drop = 0.2)
  relab <- d
  set.seed(9); perm <- sample(unique(d$id))
  relab$id <- perm[match(d$id, sort(unique(d$id)))]
  se_of <- function(x) {
    f <- .cu_ours(x, "OR", "varying", TRUE)
    c(data.table::as.data.table(didgpu_cs_aggregate(f, "overall")$aggregation)$se,
      f$aggregation$se)
  }
  expect_equal(se_of(relab), se_of(d), tolerance = 1e-12)
})

test_that("without first_treat, a missing adoption row is warned about", {
  d <- .cu_panel(2, drop = 0.2)
  expect_warning(
    didgpu_cs(d, "y", "id", "t", "D", control_group = "never",
              est_method = "OR", allow_unbalanced_panel = TRUE,
              backend = "r", verbose = FALSE),
    "first_treat")
})

test_that("the default base period is did's 'varying'", {
  expect_identical(eval(formals(didgpu_cs)$base_period)[1], "varying")
  expect_false(eval(formals(didgpu_cs)$allow_unbalanced_panel))
})

test_that("a cohort that balancing empties is dropped with did's warning", {
  set.seed(3)
  n <- 60; g <- sample(c(0, 3, 4, 5), n, TRUE, prob = c(.5, .2, .2, .1))
  g[1] <- 6
  d <- expand.grid(id = 1:n, t = 1:6); d$g <- g[d$id]
  d$D <- as.integer(d$g > 0 & d$t >= d$g)
  d$Y <- stats::rnorm(nrow(d)) + d$D
  d$Y[d$id == 1 & d$t == 2] <- NA         # the only unit of cohort 6
  w <- character()
  fit <- withCallingHandlers(
    didgpu_cs(d, "Y", "id", "t", "D", backend = "r", verbose = FALSE),
    warning = function(x) { w <<- c(w, conditionMessage(x))
                            invokeRestart("muffleWarning") })
  expect_true(any(grepl("Dropped cohort(s) 6 while converting to balanced panel",
                        w, fixed = TRUE)))
  expect_setequal(unique(fit$att_gt$g), c(3, 4, 5))
  # did 2.5.1 stops here ("treated group 6 not found in cohort_vec").
  skip_if_not_installed("did", "2.5.1.900")
  ref <- suppressWarnings(did::att_gt("Y", "t", "id", "g", data = d,
                                      bstrap = FALSE, cband = FALSE))
  m <- merge(data.frame(g = ref$group, t = ref$t, a = ref$att, s = ref$se),
             fit$att_gt[, c("g", "t", "att", "se")])
  expect_equal(nrow(m), length(ref$att))
  expect_equal(m$att, m$a, tolerance = 1e-10)
  expect_equal(m$se, m$s, tolerance = 1e-10)
})

test_that("when balancing drops the last cohort standing in for the never-treated, the next one takes over", {
  set.seed(4)
  n <- 60; g <- sample(c(3, 4, 5), n, TRUE); g[1] <- 6   # no never-treated
  d <- expand.grid(id = 1:n, t = 1:7); d$g <- g[d$id]
  d$D <- as.integer(d$t >= d$g)
  d$Y <- stats::rnorm(nrow(d)) + d$D
  d$Y[d$id == 1 & d$t == 2] <- NA         # the only unit of cohort 6
  for (cg in c("never", "notyet")) {
    w <- character()
    fit <- withCallingHandlers(
      didgpu_cs(d, "Y", "id", "t", "D", control_group = cg, backend = "r",
                verbose = FALSE),
      warning = function(x) { w <<- c(w, conditionMessage(x))
                              invokeRestart("muffleWarning") })
    expect_true(any(grepl("No never-treated group is available after converting",
                          w, fixed = TRUE)), label = cg)
    # Cohort 5 is now the comparison group, and periods 5 on are dropped.
    expect_setequal(unique(fit$att_gt$g), c(3, 4))
    expect_lt(max(fit$att_gt$t), 5)
    # did 2.5.1 keeps cohort 5 as treated here; 2.5.1.906 does as didgpu.
    if (!requireNamespace("did", quietly = TRUE) ||
        utils::packageVersion("did") < "2.5.1.900") next
    ref <- suppressWarnings(did::att_gt("Y", "t", "id", "g", data = d,
      control_group = if (cg == "never") "nevertreated" else "notyettreated",
      bstrap = FALSE, cband = FALSE))
    m <- merge(data.frame(g = ref$group, t = ref$t, a = ref$att, s = ref$se),
               fit$att_gt[, c("g", "t", "att", "se")])
    expect_equal(nrow(m), length(ref$att), label = cg)
    expect_equal(m$att, m$a, tolerance = 1e-10, label = cg)
    expect_equal(m$se, m$s, tolerance = 1e-10, label = cg)
  }
})

# With no estimable cell after treatment, did::aggte(na.rm = TRUE) stops for
# every type; didgpu returned NA for "event", "overall" and "calendar".
test_that("no post-treatment cell: every aggregation stops, as did does", {
  set.seed(1)
  d <- expand.grid(t = 1:4, id = 1:40)[, 2:1]
  d$g <- ifelse(d$id <= 20, 3, 0)
  d$D <- as.integer(d$g > 0 & d$t >= d$g)
  d$y <- stats::rnorm(nrow(d)) + d$t
  d$y[d$D == 1] <- NA
  msg <- c(event = "No valid att_gt\\(\\) estimates found",
           overall = "No valid att_gt\\(\\) estimates found",
           group = "No groups have non-missing post-treatment",
           calendar = "No calendar periods have non-missing post-treatment")
  for (ag in names(msg)) {
    expect_error(suppressWarnings(didgpu_cs(d, "y", "id", "t", "D",
      allow_unbalanced_panel = TRUE, first_treat = "g", aggregation = ag,
      backend = "r", verbose = FALSE)), msg[[ag]])
  }
  if (requireNamespace("did", quietly = TRUE) && packageVersion("did") > "2.5.1") {
    a <- suppressWarnings(did::att_gt("y", "t", "id", "g", data = d,
      allow_unbalanced_panel = TRUE, bstrap = FALSE, cband = FALSE))
    for (ty in c("dynamic", "simple", "group", "calendar")) {
      expect_error(did::aggte(a, type = ty, na.rm = TRUE, bstrap = FALSE,
                              cband = FALSE),
                   msg[[c(dynamic = "event", simple = "overall", group = "group",
                          calendar = "calendar")[[ty]]]])
    }
  }
})
