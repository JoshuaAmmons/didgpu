# Long regression tests: they run in the full local check (NOT_CRAN=true)
# but take too long for CRAN's check-time budget.
skip_on_cran()

# Duplicated (unit, period) rows and missing ids or periods, as the reference
# packages handle them.

.ir_panel <- function(n = 40L) {
  set.seed(5); TT <- 6L; g <- sample(c(0, 3:5), n, TRUE)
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

test_that("didgpu_cs: factor and text covariates become did's dummies", {
  d <- .ir_panel(120L)
  set.seed(2); x <- rnorm(120)[d$id]
  d$xf <- cut(x, 3, labels = c("lo", "mid", "hi"))
  d$xc <- as.character(d$xf)
  d$x_mid <- as.numeric(d$xf == "mid"); d$x_hi <- as.numeric(d$xf == "hi")
  for (m in c("OR", "DR")) {
    fit <- function(cv) suppressWarnings(suppressMessages(
      didgpu_cs(d, "Y", "id", "t", "D", covariates = cv, est_method = m,
                bootstrap_reps = 0L, backend = "r", verbose = FALSE)))
    dum <- fit(c("x_mid", "x_hi"))$att_gt
    expect_equal(fit("xf")$att_gt$att, dum$att, tolerance = 1e-12)
    expect_equal(fit("xc")$att_gt$se, dum$se, tolerance = 1e-12)
  }
  skip_if_not_installed("did")
  ref <- suppressWarnings(suppressMessages(did::att_gt(
    "Y", "t", "id", "G", xformla = ~xf, data = d, est_method = "reg",
    bstrap = FALSE, cband = FALSE)))
  ours <- suppressWarnings(suppressMessages(didgpu_cs(
    d, "Y", "id", "t", "D", covariates = "xf", est_method = "OR", bootstrap_reps = 0L,
    backend = "r", verbose = FALSE)))
  expect_equal(ours$att_gt$att, ref$att, tolerance = 1e-10)
  expect_equal(ours$att_gt$se, ref$se, tolerance = 1e-10)
})

.ir_cont <- function() {
  set.seed(3); n <- 300L; dose <- c(rep(0, 100), runif(200))
  data.frame(id = rep(seq_len(n), 2), t = rep(1:2, each = n), D = rep(dose, 2),
             G = rep(ifelse(dose > 0, 2, 0), 2),
             Y = rnorm(2 * n) + rep(c(0, 1), each = n) * (1 + dose - dose^2))
}
.ir_cfit <- function(p, tname = "t") didgpu_cs_continuous(
  p, "Y", "D", "G", tname, "id", dvals = c(0.3, 0.6), degree = 2,
  num_knots = 1, bootstrap_reps = 0, verbose = FALSE)

test_that("didgpu_cs_continuous: missing ids, duplicates and the dose's row", {
  skip_if_not_installed("splines2")
  d <- .ir_cont(); a <- .ir_cfit(d)
  p <- d; p$id[c(5, 410)] <- NA              # rows dropped, not pooled
  expect_equal(.ir_cfit(p)$att.d, .ir_cfit(d[-c(5, 410), ])$att.d)
  expect_error(.ir_cfit(rbind(d, d[7, ])), "must be unique \\(by tname\\)")
  # The dose is read from the earlier period, whatever the row order.
  p <- d; p$D[p$t == 2] <- 0
  set.seed(4); expect_equal(.ir_cfit(p[sample(nrow(p)), ])$att.d, a$att.d)
  # Periods two apart, and a cohort after the last period (never treated).
  p <- within(d, { t <- 2 * t; G <- 2 * G })
  expect_equal(.ir_cfit(p)$att.d, a$att.d)
  p <- d; p$G[p$id %in% 1:30] <- 3
  expect_equal(.ir_cfit(p)$att.d, a$att.d)
  p <- d; p$G[p$G == 2] <- 1.5               # not one of the periods
  expect_error(.ir_cfit(p), "Every value of gname must be 0")
  p <- d; p$t <- p$t - 1
  expect_error(.ir_cfit(p), "time periods must be positive integers")
  expect_error(.ir_cfit(d[d$G == 2, ]), "none is untreated")
})

test_that("didgpu(): text or factor clusters and a logical control", {
  d <- .ir_panel(80L)
  d$cl <- ((d$id - 1) %/% 4) + 1
  set.seed(6); d$x <- rnorm(nrow(d))
  f <- function(p, ...) {
    r <- suppressMessages(didgpu(p, "Y", "id", "t", "D", effects = 2,
                                 placebo = 1, graph_off = TRUE, ...))$results
    unname(rbind(r$Effects, r$Placebos)[, 1:2])
  }
  a <- f(d, cluster = "cl")
  expect_equal(f(transform(d, cl = paste0("c", cl)), cluster = "cl"), a)
  expect_equal(f(transform(d, cl = factor(cl, levels = rev(unique(cl)))),
                 cluster = "cl"), a)
  expect_equal(f(transform(d, x = x > 0), controls = "x"),
               f(transform(d, x = as.numeric(x > 0)), controls = "x"))
})

test_that("didgpu_did_continuous: missing ids are dropped, duplicates stop", {
  set.seed(8); nU <- 400L; dD <- rnorm(nU)
  d <- data.frame(id = rep(seq_len(nU), each = 2L), t = rep(1:2, nU),
                  D = as.numeric(rbind(0, dD)),
                  Y = as.numeric(rbind(0, 0.3 + 2 * dD + rnorm(nU, 0, 0.5))))
  f <- function(p) suppressMessages(didgpu_did_continuous(
    p, "Y", "D", "id", "t", bootstrap_reps = 0, verbose = FALSE))$effect.d
  p <- d; p$id[c(1, 4)] <- NA                # unit 1's first row, unit 2's last
  expect_equal(f(p), f(d[!d$id %in% 1:2, ]))
  expect_error(f(rbind(d, d[3, ])), "must be unique \\(by tname\\)")
})

test_that("numeric ids beyond 15 significant digits stay distinct units", {
  # as.character(), paste() and factor() write 1e15 + 1 and 1e15 + 2 alike.
  d <- .ir_panel(60L)
  b <- transform(d, id = id + 1e15)
  expect_equal(nlevels(factor(b$id)) < 60L, TRUE)   # the trap itself
  Q <- function(e) suppressWarnings(suppressMessages(e))
  cs <- function(p, ...) Q(didgpu_cs(p, "Y", "id", "t", "D", backend = "r",
                                     verbose = FALSE, ...))$att_gt
  expect_equal(cs(b, bootstrap_reps = 0L)$att, cs(d, bootstrap_reps = 0L)$att)
  expect_equal(cs(b, bootstrap_reps = 20L)$se, cs(d, bootstrap_reps = 20L)$se)
  fe <- function(p, ...) Q(didgpu_fect(p, "Y", "id", "t", "D", method = "fe",
                                       verbose = FALSE, ...))$results
  expect_equal(fe(b, bootstrap_reps = 0L)$ATE[1, 1], fe(d, bootstrap_reps = 0L)$ATE[1, 1])
  expect_equal(fe(b, bootstrap_reps = 20L)$ATE, fe(d, bootstrap_reps = 20L)$ATE)
  tw <- function(p) unlist(Q(didgpu_twfe(p, "Y", "id", "t", "D",
                                         verbose = FALSE))$results$Effects[, 1])
  expect_equal(tw(b), tw(d))
  fh <- function(p) Q(didgpu_freyaldenhoven(p, "Y", "D", "id", "t", pre = 0L,
                                            post = 1L, overidpre = 1L,
                                            verbose = FALSE))$coefficients
  expect_equal(fh(b), fh(d))
  st <- function(p) Q(didgpu_did_static(p, "Y", "id", "t", "D",
                                        bootstrap_reps = 20L, verbose = FALSE))
  expect_equal(st(b)[c("did", "se")], st(d)[c("did", "se")])
  dy <- function(p) Q(didgpu(p, "Y", "id", "t", "D", effects = 2, placebo = 1,
                             bootstrap_reps = 20L, graph_off = TRUE))$results
  expect_equal(dy(b)$Effects, dy(d)$Effects)
  bc <- function(p) Q(didgpu_bacon(p, "Y", "id", "t", "D"))$beta_twfe
  expect_equal(bc(b), bc(d))
})

test_that("clusters beyond 15 significant digits stay distinct", {
  d <- .ir_panel(80L); d$cl <- ((d$id - 1) %/% 4) + 1
  f <- function(p) suppressMessages(didgpu(p, "Y", "id", "t", "D", effects = 2,
    placebo = 1, cluster = "cl", graph_off = TRUE))$results$Effects
  expect_equal(f(transform(d, cl = cl + 1e15)), f(d))
})

test_that("bootstrap SEs do not depend on the order of the rows", {
  d <- .ir_panel(60L); set.seed(9); s <- d[sample(nrow(d)), ]
  Q <- function(e) suppressWarnings(suppressMessages(e))
  cs <- function(p) Q(didgpu_cs(p, "Y", "id", "t", "D", bootstrap_reps = 15L,
                                backend = "r", verbose = FALSE))$att_gt$se
  expect_equal(cs(s), cs(d))
  st <- function(p) Q(didgpu_did_static(p, "Y", "id", "t", "D",
                                        bootstrap_reps = 15L, verbose = FALSE))$se
  expect_equal(st(s), st(d))
})

test_that("methods on edge results: glance's message, loo plot without estimates", {
  d <- .ir_panel(40L)
  cs <- suppressWarnings(suppressMessages(didgpu_cs(d, "Y", "id", "t", "D", backend = "r",
                                                   bootstrap_reps = 0L, verbose = FALSE)))
  expect_error(didgpu_glance(cs), "must be a didgpu_result; got didgpu_cs_result")
  l <- structure(data.frame(leave_out = c("3", "4"), estimate = NA_real_, delta = NA_real_,
                            delta_pct = NA_real_, note = ""),
                 full = 1, class = c("didgpu_loo_result", "data.frame"))
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  expect_message(plot(l), "Nothing to plot")
})

test_that("didgpu_cs(backend = 'auto') is the R backend, GPU or not", {
  d <- .ir_panel(60L)
  f <- function(bk, kind = "cluster") suppressWarnings(suppressMessages(
    didgpu_cs(d, "Y", "id", "t", "D", backend = bk, bootstrap_reps = 15L,
              bootstrap_kind = kind, seed = 4L, verbose = FALSE)))$att_gt
  for (k in c("cluster", "multiplier")) expect_identical(f("auto", k), f("r", k))
  skip_if_not(isTRUE(tryCatch(didgpu_has_cuda_support(), error = function(e) FALSE)))
  expect_equal(f("cuda")$att, f("r")$att, tolerance = 1e-10)
})

test_that("a bootstrap with fewer than two usable replicates gives NA SEs", {
  # As in DIDmultiplegtDYN: the SE of a bootstrap needs two draws. didgpu
  # fell back to the analytic SEs, as if no bootstrap had been asked for.
  d <- .ir_panel(60L)
  r <- suppressWarnings(suppressMessages(didgpu(d, "Y", "id", "t", "D", effects = 2,
         bootstrap_reps = 1L, seed = 2L, graph_off = TRUE)))$results
  expect_true(all(is.na(r$Effects[, "SE"])))
  expect_true(is.na(r$ATE[1, "SE"]))
})

test_that("didgpu_cs(anticipation =) gives did's ATT(g,t), aggregations and pre-test", {
  set.seed(31); n <- 120L; TT <- 8L; g <- sample(c(0, 4:7), n, TRUE)
  d <- data.frame(id = rep(seq_len(n), each = TT), t = rep(seq_len(TT), n))
  d$G <- as.numeric(g[d$id]); d$D <- as.integer(d$G > 0 & d$t >= d$G)
  d$Y <- rnorm(n)[d$id] + 0.2 * d$t + d$D + 0.5 * (d$G > 0 & d$t == d$G - 1) + rnorm(nrow(d))
  Q <- function(e) suppressWarnings(suppressMessages(e))
  expect_error(didgpu_cs(d, "Y", "id", "t", "D", anticipation = -1, verbose = FALSE),
               "non-negative whole number")
  expect_message(didgpu_cs(d, "Y", "id", "t", "D", anticipation = 1, backend = "r", verbose = FALSE),
                 "Note: anticipation = 1")
  skip_if_not_installed("did")
  # did 2.5.1 (CRAN) counts the anticipation periods in its pre-test and gives
  # the cell just before treatment another base period; its GitHub version
  # fixes both, and didgpu follows it.
  skip_if(utils::packageVersion("did") <= "2.5.1", "did's anticipation fixes are on GitHub")
  for (a in 1:2) for (cg in c("never", "notyet")) for (bp in c("varying", "universal")) {
    o <- Q(didgpu_cs(d, "Y", "id", "t", "D", anticipation = a, control_group = cg, base_period = bp,
                     first_treat = "G", est_method = "DR", backend = "r", verbose = FALSE))
    r <- Q(did::att_gt("Y", "t", "id", "G", data = d, anticipation = a, base_period = bp,
                       control_group = c(never = "nevertreated", notyet = "notyettreated")[cg],
                       est_method = "dr", bstrap = FALSE, cband = FALSE))
    i <- match(paste(r$group, r$t), paste(o$att_gt$g, o$att_gt$t))
    info <- paste(a, cg, bp)
    expect_equal(o$att_gt$att[i], r$att, tolerance = 1e-8, info = info)
    expect_equal(o$att_gt$se[i], r$se, tolerance = 1e-8, info = info)
    ag <- Q(did::aggte(r, "dynamic", bstrap = FALSE, cband = FALSE, na.rm = TRUE))
    expect_equal(o$aggregation$estimate, ag$att.egt, tolerance = 1e-8, info = info)
    expect_equal(o$placebo$joint_pval, as.numeric(r$Wpval), tolerance = 1e-8, info = info)
  }
})

test_that("didgpu_cs(weight =) gives did's weighted ATT(g,t), SEs, aggregations and pre-test", {
  set.seed(32); n <- 120L; TT <- 7L; g <- sample(c(0, 3:6), n, TRUE)
  d <- data.frame(id = rep(seq_len(n), each = TT), t = rep(seq_len(TT), n))
  d$G <- as.numeric(g[d$id]); d$D <- as.integer(d$G > 0 & d$t >= d$G); d$x <- rnorm(n)[d$id]
  d$Y <- rnorm(n)[d$id] + 0.2 * d$t + d$D * (1 + d$x) + 0.3 * d$x + rnorm(nrow(d))
  d$w <- runif(n, 0.2, 3)[d$id]; d$wt <- d$w * runif(nrow(d), 0.5, 1.5)
  Q <- function(e) suppressWarnings(suppressMessages(e))
  expect_error(didgpu_cs(transform(d, w = -w), "Y", "id", "t", "D", weight = "w", verbose = FALSE),
               "must be non-negative with a positive mean")
  expect_message(didgpu_cs(d, "Y", "id", "t", "D", weight = "wt", backend = "r", verbose = FALSE),
                 "Time-varying weights detected")
  skip_if_not_installed("did")
  for (wv in c("w", "wt")) for (m in c("OR", "IPW", "DR")) for (cg in c("never", "notyet")) {
    o <- Q(didgpu_cs(d, "Y", "id", "t", "D", weight = wv, est_method = m, control_group = cg,
                     covariates = if (m != "OR") "x", first_treat = "G", backend = "r", verbose = FALSE))
    r <- Q(did::att_gt("Y", "t", "id", "G", data = d, weightsname = wv, xformla = if (m != "OR") ~x,
                       est_method = c(OR = "reg", IPW = "ipw", DR = "dr")[m],
                       control_group = c(never = "nevertreated", notyet = "notyettreated")[cg],
                       bstrap = FALSE, cband = FALSE))
    i <- match(paste(r$group, r$t), paste(o$att_gt$g, o$att_gt$t))
    info <- paste(wv, m, cg)
    expect_equal(o$att_gt$att[i], r$att, tolerance = 1e-8, info = info)
    expect_equal(o$att_gt$se[i], r$se, tolerance = 1e-8, info = info)
    for (ty in c("event", "group", "overall")) {
      ag <- Q(did::aggte(r, c(event = "dynamic", group = "group", overall = "simple")[ty],
                         bstrap = FALSE, cband = FALSE, na.rm = TRUE))
      oa <- didgpu_cs_aggregate(o, ty)$aggregation
      if (ty == "overall") {
        expect_equal(c(oa$estimate, oa$se), c(ag$overall.att, ag$overall.se), tolerance = 1e-8, info = info)
      } else {
        expect_equal(oa$estimate, ag$att.egt, tolerance = 1e-8, info = info)
        expect_equal(oa$se, ag$se.egt, tolerance = 1e-8, info = info)
      }
    }
  }
})

test_that("didgpu_cs weights: zero-weight units, a weight that is also a covariate, Inf weights", {
  skip_if_not_installed("did")
  set.seed(11); n <- 120L; TT <- 7L; g <- sample(c(0, 3:6), n, TRUE)
  d <- data.frame(id = rep(seq_len(n), each = TT), t = rep(seq_len(TT), n))
  d$G <- as.numeric(g[d$id]); d$D <- as.integer(d$G > 0 & d$t >= d$G); d$x <- rnorm(n)[d$id]
  d$Y <- rnorm(n)[d$id] + 0.2 * d$t + d$D * (1 + d$x) + 0.3 * d$x + rnorm(nrow(d))
  d$w <- runif(n, 0.2, 3)[d$id]
  Q <- function(e) suppressWarnings(suppressMessages(e))
  cmp <- function(p, wv, m, cv) {
    o <- Q(didgpu_cs(p, "Y", "id", "t", "D", weight = wv, est_method = m, covariates = cv,
                     first_treat = "G", backend = "r", verbose = FALSE))
    r <- Q(did::att_gt("Y", "t", "id", "G", data = p, weightsname = wv,
                       xformla = stats::as.formula(paste("~", cv)),
                       est_method = c(OR = "reg", IPW = "ipw", DR = "dr")[m], bstrap = FALSE, cband = FALSE))
    i <- match(paste(r$group, r$t), paste(o$att_gt$g, o$att_gt$t))
    expect_equal(o$att_gt$att[i], r$att, tolerance = 1e-8, info = paste(wv, m, cv))
    expect_equal(o$att_gt$se[i], r$se, tolerance = 1e-8, info = paste(wv, m, cv))
  }
  # The weight may also be a covariate.
  p <- d; p$p <- exp(p$x); cmp(p, "p", "DR", "p")
  # A row with an infinite weight is dropped, as in did; so is a row with Inf outcome.
  q <- d; q$w[5] <- Inf; q$Y[40] <- Inf; cmp(q, "w", "OR", "x")
  # Zero-weight units with an extreme covariate do not limit overlap: did's
  # GitHub version checks only positive-weight units (2.5.1 on CRAN sets
  # those cells to NA).
  skip_if(utils::packageVersion("did") <= "2.5.1", "did's weighted overlap check is on GitHub")
  z <- d; k <- head(unique(z$id[z$G == 3]), 4); z$x[z$id %in% k] <- 1000; z$w[z$id %in% k] <- 0
  for (m in c("IPW", "DR")) cmp(z, "w", m, "x")
})

test_that("bootstrap relabelling: factor ids with unused levels, ids near 4e15 and text ids <= 0", {
  Q <- function(e) suppressWarnings(suppressMessages(e))
  d <- .ir_panel(50L)
  dy <- function(p) Q(didgpu(p, "Y", "id", "t", "D", effects = 2, placebo = 1, bootstrap_reps = 6L,
                             seed = 4L, graph_off = TRUE, backend = "r"))$results$Effects
  ref <- dy(d)
  # An unused factor level is not a cluster to draw (DYN draws among observed ids).
  f <- transform(d, id = factor(sprintf("u%03d", id), levels = c("a0", sprintf("u%03d", 1:50), "zz")))
  expect_equal(dy(f), dy(droplevels(f)))
  # Ids whose shifted copies pass 2^53 stay distinct units.
  expect_equal(dy(transform(d, id = id + 4e15)), ref)
  # Numeric ids that span zero, and text ids that read as such, in the CS bootstrap.
  cs <- function(p) Q(didgpu_cs(p, "Y", "id", "t", "D", bootstrap_reps = 6L, seed = 4L,
                                backend = "r", verbose = FALSE))$att_gt$se
  a <- cs(d)
  expect_equal(cs(transform(d, id = id - 25)), a)
  expect_equal(cs(transform(d, id = as.character(id - 25))), a)
  expect_equal(cs(transform(d, id = as.character(-(51 - id)))), a)
})

test_that("trends_nonparam labels beyond 15 digits; TWFE with monthly Dates; duplicates before NA outcomes", {
  Q <- function(e) suppressWarnings(suppressMessages(e))
  d <- .ir_panel(90L); d$reg <- d$id %% 3
  se <- function(p) Q(didgpu(p, "Y", "id", "t", "D", effects = 2, trends_nonparam = "reg",
                             less_conservative_se = TRUE, graph_off = TRUE, backend = "r"))$results$Effects[, "SE"]
  expect_equal(se(transform(d, reg = reg + 1e15)), se(d))
  m <- transform(d, t = seq(as.Date("2020-01-01"), by = "month", length.out = 6)[t])
  expect_error(didgpu_twfe(m, "Y", "id", "t", "D", verbose = FALSE), "Pass the period as a number")
  skip_if_not_installed("splines2")
  c2 <- .ir_cont(); dup <- rbind(c2, transform(c2[7, ], Y = NA))
  expect_error(.ir_cfit(dup), "must be unique \\(by tname\\)")
})
