# Panels that the comparisons with the reference packages used to leave out:
# no never-treated units, units treated too early, values that are missing in
# rows that are there.

.mn_panel <- function(seed, cohorts, n = 60L, np = 8L, effect = 1, noise = 0.3) {
  set.seed(seed)
  g <- cohorts[sample.int(length(cohorts), n, TRUE)]
  d <- expand.grid(t = seq_len(np), id = seq_len(n))
  d$D <- as.integer(g[d$id] > 0 & d$t >= g[d$id])
  level <- rnorm(n, 10, 3)
  d$Y <- level[d$id] + 0.5 * d$t + effect * d$D + rnorm(nrow(d), 0, noise)
  d
}

.mn_fect <- function(d, method = "fe", min_T0 = NULL, ...) {
  suppressWarnings(didgpu_fect(d, "Y", "id", "t", "D", method = method, r = 1L,
                               min_T0 = min_T0, tol = 1e-9, max_iter = 100000L,
                               bootstrap_reps = 0L, verbose = FALSE, ...))
}

test_that("fect: without never-treated units the last periods are left out", {
  d <- .mn_panel(1, 4:7)
  last <- max(d$t[d$D == 0])
  expect_warning(
    didgpu_fect(d, "Y", "id", "t", "D", method = "fe", bootstrap_reps = 0L,
                verbose = FALSE),
    "without an untreated observation")
  o <- .mn_fect(d, effects = 4L)
  expect_equal(o$periods_dropped, (last + 1L):8L)
  # Those periods used to get a period effect of 0: 2.3 for a true effect of 1.
  expect_lt(abs(o$results$ATE[1, 1] - 1), 0.3)
  expect_equal(o$results$ATE[1, 1],
               .mn_fect(d[d$t <= last, ], effects = 4L)$results$ATE[1, 1])
})

test_that("fect: the same numbers as fect on these panels", {
  skip_if_not_installed("fect")
  ref <- function(d, method, min_T0, ...) {
    suppressMessages(fect::fect(
      Y ~ D, data = d, index = c("id", "t"), method = method,
      r = if (method == "ife") 1 else 0, force = "two-way", CV = FALSE,
      se = FALSE, tol = 1e-9, max.iteration = 1e5, min.T0 = min_T0, ...))
  }
  panels <- list(no_never = .mn_panel(1, 4:7), holes = .mn_panel(2, c(0, 3:7)))
  set.seed(9)
  panels$holes$Y[runif(nrow(panels$holes)) < 0.15] <- NA
  set.seed(4)
  panels$on_off <- .mn_panel(3, c(0, 4))
  panels$on_off$D <- as.integer(runif(nrow(panels$on_off)) < 0.4)
  for (nm in names(panels)) for (m in c("fe", "ife")) {
    k <- if (m == "fe") 1L else 3L
    d <- panels[[nm]]
    r <- ref(d, m, k)
    o <- .mn_fect(d, m, k, effects = 2L)
    expect_equal(o$results$ATE[1, 1], r$att.avg, tolerance = 1e-4, info = paste(nm, m))
    expect_equal(unname(o$results$Effects[, 1]), unname(r$att[match(1:2, r$time)]),
                 tolerance = 1e-4, info = paste(nm, m))
  }
  d <- .mn_panel(5, c(0, 3:7))
  r <- ref(d, "fe", 1, placeboTest = TRUE, placebo.period = c(-2, 0))
  p <- didgpu_fect_placebo(d, "Y", "id", "t", "D", method = "fe", n_placebos = 3L,
                           tol = 1e-9, max_iter = 100000L)
  i <- match(0:-2, r$time)
  expect_equal(p$estimate, unname(r$att[i]), tolerance = 1e-6)
  expect_equal(p$n_cells, unname(r$count[i]), ignore_attr = TRUE)
})

test_that("fect: a period without an outcome is not an untreated period", {
  d <- .mn_panel(2, c(0, 3:7))
  first <- d$id[d$D == 1 & d$t <= 4][1]
  d$Y[d$id == first & d$D == 0] <- NA
  o <- .mn_fect(d)
  expect_equal(o$n_units_dropped, 1L)
  expect_equal(o$results$ATE[1, 1], .mn_fect(d[d$id != first, ])$results$ATE[1, 1])
})

test_that("fect: input that fect refuses is refused", {
  d <- .mn_panel(1, c(0, 4:7))
  bad <- d; bad$D[3] <- NA
  expect_error(.mn_fect(bad), "Missing values in variable \"D\"")
  bad <- d; bad$D <- 0L
  expect_error(.mn_fect(bad), "Error values in variable \"D\"")
  expect_error(.mn_fect(d, min_T0 = 7L), "All treated units have been removed")
  # All treated at once, nobody left to compare with.
  expect_error(.mn_fect(.mn_panel(1, 4L)), "No treated observation is left")
})

test_that("fect placebo: early treated units do not add their level", {
  d <- .mn_panel(7, c(0, 3:8), n = 200L, np = 10L)
  p <- didgpu_fect_placebo(d, "Y", "id", "t", "D", method = "fe", n_placebos = 3L)
  expect_true(all(abs(p$estimate) < 0.15))
  expect_error(didgpu_fect_placebo(d, "Y", "id", "t", "D", n_placebos = 9L),
               "smaller n_placebos")
})

test_that("twfe: the treatment of a row without an outcome still counts", {
  skip_if_not_installed("fixest")
  d <- .mn_panel(4, c(0, 3:7))
  d$st <- d$id %% 9
  lag1 <- c(NA, d$D[-nrow(d)]); lag1[d$t == 1] <- 0
  d$l1 <- lag1
  set.seed(1)
  d$Y[sample(nrow(d), 40)] <- NA
  d$st[sample(nrow(d), 20)] <- NA
  r <- fixest::feols(Y ~ D + l1 | id + t, d, cluster = "st", fixef.tol = 1e-10,
                     ssc = fixest::ssc(K.fixef = "full"), notes = FALSE)
  o <- didgpu_twfe(d, "Y", "id", "t", "D", effects = 2L, cluster = "st",
                   tol = 1e-12, max_iter = 20000L, verbose = FALSE)
  expect_equal(unname(o$results$Effects[, 1]), unname(coef(r)), tolerance = 1e-7)
  expect_equal(unname(o$results$Effects[, 2]), as.numeric(fixest::se(r)), tolerance = 1e-7)
})

test_that("did_static: a missing outcome is not bridged, an absent row is", {
  d <- data.frame(id = rep(1:4, each = 3), t = rep(1:3, 4),
                  D = c(0, 0, 1, 0, 0, 1, 0, 0, 0, 0, 0, 0),
                  Y = c(0, 1, 5, 0, NA, 9, 0, 1, 2, 0, 1, 2))
  f <- function(x) didgpu_did_static(x, "Y", "id", "t", "D", bootstrap_reps = 0L,
                                     verbose = FALSE)$did
  expect_equal(f(d), 3)                          # unit 1 only: 4 - 1
  expect_equal(f(d[!is.na(d$Y), ]), (3 + 8) / 2) # unit 2: 9 - 1
})

test_that("cs: without never-treated units the same cells and numbers as did", {
  skip_if_not_installed("did")
  d <- .mn_panel(6, 4:7, n = 120L)
  d$g <- ave(ifelse(d$D == 1, d$t, Inf), d$id, FUN = min)
  for (cg in c("never", "notyet")) {
    r <- suppressWarnings(suppressMessages(did::att_gt(
      "Y", "t", "id", "g", data = d, bstrap = FALSE, cband = FALSE,
      control_group = c(never = "nevertreated", notyet = "notyettreated")[[cg]],
      est_method = "reg")))
    o <- suppressWarnings(didgpu_cs(d, "Y", "id", "t", "D", control_group = cg,
                                    est_method = "OR", verbose = FALSE))$att_gt
    o <- o[order(o$g, o$t), ]
    expect_equal(o$g, as.numeric(r$group), info = cg)
    expect_equal(o$t, as.numeric(r$t), info = cg)
    expect_equal(o$att, as.numeric(r$att), tolerance = 1e-8, info = cg)
  }
})

test_that("cs: leaving out a cohort refits when the last one is the comparison", {
  d <- .mn_panel(6, 4:7, n = 120L)
  fit <- suppressWarnings(didgpu_cs(d, "Y", "id", "t", "D", verbose = FALSE))
  l <- suppressWarnings(didgpu_loo(fit, by = "cohort", df = d, verbose = FALSE))
  last <- ave(ifelse(d$D == 1, d$t, Inf), d$id, FUN = min) == 7
  by_hand <- suppressWarnings(didgpu_cs(d[!last, ], "Y", "id", "t", "D",
                                        aggregation = "overall", verbose = FALSE))
  expect_equal(l$estimate[trimws(l$leave_out) == "7"],
               by_hand$aggregation$estimate[1], tolerance = 1e-10)
})

test_that("did_continuous: every unit is compared over the same periods", {
  set.seed(1)
  n <- 400
  d <- expand.grid(t = 1:4, id = 1:n)
  change <- runif(n, 0.2, 2)
  d$D <- 1 + change[d$id] * (d$t - 1) / 3
  d$Y <- rnorm(n)[d$id] + 2 * d$t + d$D + rnorm(nrow(d), 0, 0.2)
  gone <- which(change > 1)[1:40]
  f <- function(x) didgpu_did_continuous(x, "Y", "D", "id", "t", degree = 1L,
                                         bootstrap_reps = 0L, verbose = FALSE)
  expect_message(o <- f(d[!(d$t == 4 & d$id %in% gone), ]), "left out 40 unit")
  expect_equal(o$effect.d, f(d[!d$id %in% gone, ])$effect.d)
})

test_that("didgpu: a switcher without a weight is counted, not used", {
  d <- .mn_panel(8, c(0, 4:6))
  d$w <- 1
  f <- function(x) didgpu(x, "Y", "id", "t", "D", effects = 1, weight = "w",
                          graph_off = TRUE, backend = "r", verbose = FALSE)$results$Effects
  all_in <- f(d)
  hit <- which(d$D == 1 & c(0, d$D[-nrow(d)]) == 0)[1]
  d$w[hit] <- NA
  one_out <- f(d)
  expect_equal(one_out[1, "Switchers"], all_in[1, "Switchers"])
  expect_equal(one_out[1, "Switchers.w"], all_in[1, "Switchers.w"] - 1)
})

test_that("didgpu: a treatment known only in a dropped period still counts", {
  # Nobody is untreated in period 5, so it leaves the sample. Unit 1 is then
  # never treated, and its missing treatment in period 4 lies between two known
  # ones: it is a comparison in period 4, as in DIDmultiplegtDYN.
  d <- expand.grid(t = 1:5, id = 1:4)
  first <- c(5, 4, 5, 3)
  d$D <- as.integer(d$t >= first[d$id])
  d$D[d$id == 1 & d$t == 4] <- NA
  d$Y <- c(0, 0, 0, 1, 9,  0, 0, 0, 5, 9,  0, 0, 0, 3, 9,  0, 0, 7, 8, 9)
  e <- didgpu(d, "Y", "id", "t", "D", effects = 1, graph_off = TRUE,
              backend = "r", verbose = FALSE)$results$Effects
  # Unit 4 in period 3: 7 - 0. Unit 2 in period 4: 5 - mean(1, 3).
  expect_equal(unname(e[1, "Estimate"]), (7 + 3) / 2)
  expect_equal(unname(e[1, "N"]), 4 + 3)
})

test_that("didgpu: small clusters and last switchers match the reference", {
  skip_if_no_reference()
  ref <- function(...) suppressWarnings(suppressMessages(
    DIDmultiplegtDYN::did_multiplegt_dyn(..., graph_off = TRUE)))$results
  own <- function(...) suppressWarnings(didgpu(..., graph_off = TRUE, backend = "r",
                                               verbose = FALSE))$results
  # A switcher whose only control shares its cluster keeps its contribution.
  d <- .mn_panel(11, c(0, 3:6), n = 24L, np = 6L)
  d$cl <- d$id %/% 2
  d$half <- d$id %/% 6
  a <- list(d, "Y", "id", "t", "D", effects = 1, cluster = "cl",
            trends_nonparam = "half")
  expect_equal(unname(do.call(own, a)$Effects[1, 1:2]),
               unname(do.call(ref, a)$Effects[1, 1:2]), tolerance = 1e-7)
  # Units that start at 1 all switch in the end; those that start at 0 do not,
  # so period 6 stays. Switchers of period 6 that start at 1 have no control,
  # but do have placebos to explain, as the unit without a switch date makes
  # their group last until period 6.
  high <- .mn_panel(12, 3:6, n = 60L, np = 6L)
  low <- .mn_panel(13, c(0, 3:6), n = 60L, np = 6L)
  high$D <- high$D + 1
  unclear <- which(high$D[high$t == 4] == 1 & high$D[high$t == 5] == 2)[1]
  high$D[high$id == unclear & high$t == 4] <- NA   # its switch has no date
  low$id <- low$id + 60
  d <- rbind(high, low)
  d$x <- rnorm(120)[d$id]
  a <- list(d, "Y", "id", "t", "D", effects = 1, placebo = 1,
            predict_het = list("x", -1))
  i <- c("Estimate", "SE", "N")
  expect_equal(as.matrix(do.call(own, a)$predict_het[, i]),
               as.matrix(do.call(ref, a)$predict_het[, i]),
               tolerance = 1e-7, ignore_attr = TRUE)
})

test_that("didgpu: trends_lin with switches up and down matches the reference", {
  skip_if_no_reference()
  both <- function(d, ...) {
    x <- list(d, "Y", "id", "t", "D", ..., trends_lin = TRUE, graph_off = TRUE)
    r <- suppressWarnings(suppressMessages(
      do.call(DIDmultiplegtDYN::did_multiplegt_dyn, x)))$results
    o <- suppressWarnings(do.call(didgpu, c(x, list(backend = "r", verbose = FALSE))))$results
    i <- c("Estimate", "SE", "N", "Switchers.w")   # its Switchers are not reliable
    # Placebo N only where the reference counts both directions (see
    # test-dyn-github-fixes.R).
    j <- if (dyn_placebo_n_fixed()) i else setdiff(i, "N")
    expect_equal(unname(o$Effects[, i]), unname(r$Effects[, i]), tolerance = 1e-9)
    if (!is.null(r$Placebos) || !is.null(o$Placebos))
      expect_equal(unname(o$Placebos[, j, drop = FALSE]),
                   unname(r$Placebos[, j, drop = FALSE]), tolerance = 1e-9)
  }
  # Up-switchers come late and down-switchers from period 4 on, so a control
  # serves both directions, and only the down-switchers have a placebo.
  set.seed(21)
  first <- c(rep(0, 20), sample(4:6, 30, TRUE), rep(8, 10))
  up <- rep(c(0, -1, 1), c(20, 30, 10))
  d <- expand.grid(t = 1:8, id = 1:60)
  d$D <- 1 + up[d$id] * (first[d$id] > 0 & d$t >= first[d$id])
  d$x <- rnorm(nrow(d))
  d$Y <- rnorm(60)[d$id] + rnorm(60, 0, 0.2)[d$id] * d$t + 0.5 * d$D + 0.3 * d$x +
    rnorm(nrow(d), 0, 0.3)
  both(d, effects = 1, placebo = 1)
  # Units 61-63 start at 5: trends_lin leaves only the last one, without a row.
  e <- expand.grid(t = 1:8, id = 61:63)
  e$D <- 5 + (e$t >= c(2, 2, 3)[e$id - 60])
  e$x <- rnorm(nrow(e))
  e$Y <- rnorm(nrow(e))
  e <- e[!(e$id == 63 & e$t == 2), ]
  both(rbind(d, e[, names(d)]), effects = 1, controls = "x")
  # Unit 64 is seen in period 1 only, which trends_lin drops.
  f <- rbind(d, data.frame(t = 1, id = 64, D = 1, x = 0, Y = 1))
  f$cl <- f$id %/% 3
  both(f, effects = 1, cluster = "cl")
})

test_that("didgpu: a unit seen only in period 1 does not stop clustered errors", {
  # trends_lin drops period 1, and with it the only row of unit 61.
  d <- .mn_panel(9, c(0, 4:6))
  d <- rbind(d, data.frame(t = 1, id = 61, D = 0, Y = 1))
  d$cl <- d$id %/% 3
  r <- didgpu(d, "Y", "id", "t", "D", effects = 1, cluster = "cl",
              trends_lin = TRUE, graph_off = TRUE, backend = "r", verbose = FALSE)
  expect_true(is.finite(r$results$Effects[1, "SE"]))
})

test_that("didgpu: continuous with a dropped row at the switch date", {
  skip_if_no_reference()
  # Period 5 of unit 1, its switch date, is alone in its trend group there, so
  # the row has no control and is dropped.
  d <- .mn_panel(14, c(0, 4:6), n = 50L, np = 7L)
  d$D <- d$D + d$id %% 2
  d$tn <- d$id %% 3
  one <- which(d$D[d$t == 5] > d$D[d$t == 4])[1]
  d$tn[d$id == one & d$t == 5] <- 9
  a <- list(d, "Y", "id", "t", "D", effects = 2, continuous = 1,
            trends_nonparam = "tn", graph_off = TRUE)
  r <- suppressWarnings(suppressMessages(
    do.call(DIDmultiplegtDYN::did_multiplegt_dyn, a)))$results$Effects
  o <- suppressWarnings(do.call(didgpu, c(a, list(backend = "r", verbose = FALSE))))$results$Effects
  expect_equal(unname(o[, 1:2]), unname(r[, 1:2]), tolerance = 1e-7)
})

test_that("fect: warns when units and periods are not linked", {
  # Units 1-5 are untreated in periods 1-2 only, units 6-10 in periods 3-4 only.
  d <- expand.grid(t = 1:4, id = 1:10)
  d$D <- as.integer((d$id <= 5) == (d$t >= 3))
  d$Y <- d$id + d$t + d$D
  expect_warning(
    didgpu_fect(d, "Y", "id", "t", "D", bootstrap_reps = 0L, verbose = FALSE),
    "20 of the 20 effects")
  d$D[d$id == 1] <- 0L
  expect_warning(
    didgpu_fect(d, "Y", "id", "t", "D", bootstrap_reps = 0L, verbose = FALSE), NA)
})

test_that("didgpu: Favara and Imbs with controls, as in DIDmultiplegtDYN", {
  skip_if_no_reference()
  # Two counties have no outcome at all; the reference does not count them.
  data("favara_imbs", package = "DIDmultiplegtDYN", envir = environment())
  a <- list(as.data.frame(favara_imbs), "Dl_vloans_b", "county", "year",
            "inter_bra", effects = 5, placebo = 3, controls = "Dl_hpi",
            graph_off = TRUE)
  r <- suppressWarnings(suppressMessages(
    do.call(DIDmultiplegtDYN::did_multiplegt_dyn, a)))$results
  o <- do.call(didgpu, c(a, list(backend = "r", verbose = FALSE)))$results
  f <- function(z) unname(rbind(z$Effects, z$Placebos)[, 1:2])
  expect_equal(f(o), f(r), tolerance = 1e-10)
})

test_that("didgpu: date_first_switch for a switch in a period that is dropped", {
  skip_if_no_reference()
  # Units 1-4 start at 1 and all switch by period 4, so their period-4 row has
  # no control and is dropped; unit 4 switches exactly then. Units 5-8 start at
  # 0 and keep period 4.
  d <- expand.grid(t = 1:5, id = 1:8)
  first <- c(2, 3, 3, 4, 3, 4, 0, 0)
  d$D <- (d$id <= 4) + (first[d$id] > 0 & d$t >= first[d$id])
  set.seed(3)
  d$Y <- rnorm(nrow(d))
  a <- list(d, "Y", "id", "t", "D", effects = 1, graph_off = TRUE,
            date_first_switch = list("", "console"))
  r <- suppressWarnings(suppressMessages(capture.output(
    v <- do.call(DIDmultiplegtDYN::did_multiplegt_dyn, a))))
  o <- suppressWarnings(do.call(didgpu, c(a, list(backend = "r", verbose = FALSE))))
  expect_equal(unclass(o$date_first_switch$dfs_mat),
               unclass(v$date_first_switch$dfs_mat), ignore_attr = TRUE)
})
