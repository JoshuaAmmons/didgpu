# One benchmark job in its own R process: Rscript worker.R <job.rds> <out.rds>
# Loads the packages and runs the call once on a small panel (not timed), then
# times it on the real one. Only the estimation call is inside the timer.
a <- commandArgs(TRUE); job <- readRDS(a[1]); out <- a[2]
# Optional: libraries holding the versions to compare, separated by ";".
.libPaths(c(strsplit(Sys.getenv("DIDGPU_BENCH_LIBS"), ";")[[1]], .libPaths()))
suppressMessages({library(didgpu); library(data.table)})
if (job$exp == "dcdh") suppressMessages(library(polars))

panel <- function(n, np, seed) {
  if (job$exp == "contdid") {
    set.seed(seed); half <- n %/% 2L; G <- rep(c(0, 2), c(n - half, half))
    D <- ifelse(G == 2, runif(n, 0.1, 1), 0); u <- rnorm(n)
    d <- data.frame(unit = rep(seq_len(n), 2L), period = rep(1:2, each = n), G = rep(G, 2L), D = rep(D, 2L))
    d$Y <- u[d$unit] + 0.3 * d$period + (d$period == 2) * (2 * d$D - 1.2 * d$D^2) + rnorm(2 * n, 0, 0.3)
    return(d)
  }
  p <- as.data.frame(didgpu_simulate_panel(n_units = n, n_periods = np, frac_treated = 0.6,
    min_treat_period = max(4L, np %/% 4L), max_treat_period = (3L * np) %/% 4L,
    tau_profile = c(0.5, 1), seed = seed))
  p$D <- as.integer(p$D >= 0.5); p$unit <- as.integer(p$unit)
  dt <- as.data.table(p); dt[, G := if (any(D == 1)) as.numeric(min(period[D == 1])) else 0, by = unit]
  set.seed(seed + 1L); u <- match(dt$unit, unique(dt$unit)); nu <- max(u)
  dt[, `:=`(state = as.integer(unit %% 50L), x1 = rnorm(nu)[u], x2 = rnorm(nu)[u],
            z1 = rnorm(.N), z2 = rnorm(.N))]
  dt[, Y := Y + 0.1 * period * x1 + 0.2 * z1 - 0.1 * z2]
  if (job$exp == "fect") {
    f <- matrix(rnorm(2 * np), np); l <- matrix(rnorm(2 * nu), nu)
    dt[, Y := Y + rowSums(l[u, ] * f[period, ])]
  }
  as.data.frame(dt)
}

run <- function(p) {
  v <- job$variant; B <- job$B; nw <- if (grepl("12$", job$tool)) 12L else 1L
  tool <- sub("12$", "", job$tool)
  if (job$exp == "dcdh") {
    x <- list(df = p, outcome = "Y", group = "unit", time = "period", treatment = "D",
              effects = 5, placebo = 3, graph_off = TRUE)
    if (v == "cluster") x$cluster <- "state"
    if (v == "controls") x$controls <- c("z1", "z2")
    if (grepl("^cont[12]$", v)) {   # a continuous treatment: doses and baselines vary
      x$continuous <- as.integer(substr(v, 5, 5)); x$effects <- 2; x$placebo <- 1
      set.seed(5); b <- runif(max(p$unit), 0, 2); k <- runif(max(p$unit), -1.5, 1.5)
      x$df$D <- b[p$unit] + p$D * k[p$unit]
    }
    if (tool == "ref") { if (B) x$bootstrap <- B; r <- do.call(DIDmultiplegtDYN::did_multiplegt_dyn, x)
    } else r <- do.call(didgpu, c(x, list(backend = tool, bootstrap_reps = B, n_workers = nw)))
    m <- rbind(r$results$Effects[, 1:2, drop = FALSE], r$results$Placebos[, 1:2, drop = FALSE])
    return(data.frame(key = rownames(m), est = m[, 1], se = m[, 2]))
  }
  if (job$exp == "cs") {
    cov <- grepl("cov", v)
    if (tool == "ref") {
      g <- did::att_gt("Y", "period", "unit", "G", xformla = if (cov) ~ x1 + x2 else NULL, data = p,
        control_group = "nevertreated", est_method = "dr", bstrap = B > 0, cband = FALSE,
        biters = max(B, 1), faster_mode = TRUE)
      e <- did::aggte(g, type = "dynamic", bstrap = B > 0, cband = FALSE, biters = max(B, 1))
      return(data.frame(key = e$egt, est = e$att.egt, se = e$se.egt))
    }
    kind <- if (grepl("cluster", tool)) "cluster" else "multiplier"
    r <- didgpu_cs(p, "Y", "unit", "period", "D", control_group = "never", est_method = "DR",
      aggregation = "event", covariates = if (cov) c("x1", "x2"), bootstrap_reps = B,
      bootstrap_kind = kind, backend = sub("_cluster", "", tool), verbose = FALSE)
    return(with(r$aggregation, data.frame(key = event_time, est = estimate, se = se)))
  }
  if (job$exp == "fect") {
    if (tool == "ref") {
      x <- list(Y ~ D, data = p, index = c("unit", "period"), method = v, force = "two-way",
                CV = FALSE, se = B > 0, nboots = max(B, 1), tol = 1e-5, max.iteration = 5000,
                parallel = nw > 1, cores = nw, seed = 1)
      if (v == "ife") x$r <- 2; if (v == "mc") x$lambda <- job$lambda / (job$n * job$np)
      r <- do.call(fect::fect, x)
      return(data.frame(key = "ATT", est = r$att.avg, se = if (B) r$est.avg[1, 2] else NA))
    }
    r <- didgpu_fect(p, "Y", "unit", "period", "D", method = v, r = 2L, tol = 1e-5, max_iter = 5000L,
      lambda = if (v == "mc") job$lambda, bootstrap_reps = B, backend = tool, n_workers = nw, verbose = FALSE)
    return(data.frame(key = "ATT", est = r$results$ATE[1, 1], se = r$results$ATE[1, 2]))
  }
  dv <- seq(0.2, 0.9, length.out = 20)
  if (tool == "ref") {
    r <- contdid::cont_did(yname = "Y", dname = "D", gname = "G", tname = "period", idname = "unit", data = p,
      target_parameter = "level", aggregation = "dose", treatment_type = "continuous",
      control_group = "nevertreated", degree = 3, num_knots = 2, dvals = dv, biters = B, cband = FALSE)
    return(data.frame(key = dv, est = as.numeric(r$att.d), se = as.numeric(r$att.d_se)))
  }
  r <- didgpu_cs_continuous(p, "Y", "D", "G", "period", "unit", dvals = dv, degree = 3, num_knots = 2,
                            bootstrap_reps = B, verbose = FALSE)
  data.frame(key = dv, est = r$att.d, se = r$att.d_se)
}

notes <- character()
quiet <- function(e) withCallingHandlers({ capture.output(v <- e); v },
  warning = function(w) { notes <<- unique(c(notes, conditionMessage(w))); invokeRestart("muffleWarning") },
  message = function(m) invokeRestart("muffleMessage"))
res <- tryCatch({
  quiet(run(panel(if (job$exp == "fect" || grepl("^cont", job$variant)) 80L else 400L, if (grepl("^cont", job$variant)) 6L else job$np, 99L))); notes <- character()
  p <- panel(job$n, job$np, 1L); gc()
  t <- numeric(); est <- NULL; peak1 <- NULL; base <- ps::ps_memory_info()[["pagefile"]]
  while (length(t) < job$reps && sum(t) < job$budget) {
    t <- c(t, system.time(est <- quiet(run(p)))[["elapsed"]]); gc()
    gpu <- tryCatch(any(grepl(paste0("^", Sys.getpid(), "\\b"), system("nvidia-smi --query-compute-apps=pid --format=csv,noheader", intern = TRUE))), error = function(e) NA, warning = function(e) NA)
    m <- ps::ps_memory_info(); if (is.null(peak1)) peak1 <- m[["peak_pagefile"]]
    saveRDS(list(status = "ok", times = t, est = est, gpu = gpu, peak_gb = peak1 / 2^30, base_gb = base / 2^30, ram_gb = m[["peak_wset"]] / 2^30, rows = nrow(p), notes = head(notes, 4)), out)
  }
  NULL
}, error = function(e) saveRDS(list(status = "error", notes = conditionMessage(e)), out))
