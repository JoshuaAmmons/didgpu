skip_if_not_installed("DIDmultiplegtDYN")
skip_on_cran()
skip_if_not_installed("polars")
suppressMessages(library(polars))
.ux_panel <- function(G = 80, T = 9, seed = 11, multi = FALSE) {
  set.seed(seed)
  F <- sample(c(3:7, 99), G, replace = TRUE)
  base <- if (multi) sample(0:1, G, replace = TRUE) else rep(0, G)
  dose <- if (multi) sample(1:2, G, replace = TRUE) else rep(1, G)
  df <- data.frame(g = rep(seq_len(G), each = T), t = rep(seq_len(T), G))
  df$d <- ifelse(df$t >= F[df$g], base[df$g] + dose[df$g], base[df$g])
  df$x1 <- stats::rnorm(nrow(df))
  df$y <- stats::rnorm(nrow(df)) + 0.4 * df$d + 0.3 * df$x1
  df$het <- rep(stats::rnorm(G), each = T)
  df$cl <- (df$g - 1) %/% 4 + 1
  df$reg <- rep(sample(1:2, G, replace = TRUE), each = T)
  df
}
.capture <- function(f) {
  out <- character(0)
  r <- tryCatch(withCallingHandlers(f(),
         message = function(m) {
           out <<- c(out, paste0("M: ", sub("\n$", "", conditionMessage(m))))
           invokeRestart("muffleMessage")
         },
         warning = function(w) invokeRestart("muffleWarning")),
       error = function(e) { out <<- c(out, paste0("E: ", conditionMessage(e))); NULL })
  list(r = r, out = out)
}
.ref <- function(df, ...) .capture(function()
  DIDmultiplegtDYN::did_multiplegt_dyn(df, "y", "g", "t", "d", graph_off = TRUE, ...))
.gpu <- function(df, ..., backend = "r") .capture(function()
  didgpu(df, "y", "g", "t", "d", backend = backend, graph_off = TRUE, ...))
.print_ref <- function(x) utils::head(utils::capture.output(print(x)), -3)
.print_gpu <- function(x) utils::head(utils::capture.output(print(x)), -1)
test_that("a bootstrap with a seed gives the reference's standard errors", {
  set.seed(3); n <- 50; np <- 6
  g <- sample(c(0, 3:5), n, TRUE, prob = c(0.4, 0.2, 0.2, 0.2))
  d <- expand.grid(t = seq_len(np), id = seq_len(n))
  d$D <- as.integer(g[d$id] > 0 & d$t >= g[d$id]); d$st <- d$id %% 12
  d$Y <- rnorm(n)[d$id] + 0.5 * d$D + rnorm(nrow(d))
  for (cl in list(NULL, "st")) {
    a <- list(d, "Y", "id", "t", "D", effects = 2, placebo = 1, graph_off = TRUE,
              cluster = cl, bootstrap = list(reps = 5, seed = 42))
    q <- function(e) suppressWarnings(suppressMessages({ capture.output(v <- e); v }))
    ref <- q(do.call(DIDmultiplegtDYN::did_multiplegt_dyn, a))$results
    our <- q(do.call(didgpu, c(a, list(backend = "r"))))$results
    expect_equal(unname(our$Effects[, 1:4]), unname(ref$Effects[, 1:4]), tolerance = 1e-10)
    expect_equal(as.numeric(our$ATE[1, 1:4]), as.numeric(ref$ATE)[1:4], tolerance = 1e-10)
    expect_equal(as.numeric(our$Placebos[1, 1:4]), as.numeric(ref$Placebos)[1:4],
                 tolerance = 1e-10)
  }
  # and they are not the analytic ones
  an <- q(didgpu(d, "Y", "id", "t", "D", effects = 2, graph_off = TRUE, backend = "r"))
  expect_gt(max(abs(an$results$Effects[, 2] - our$Effects[, 2])), 1e-4)
})
