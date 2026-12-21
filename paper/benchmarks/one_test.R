# one_test.R <test file> <didgpu library> : runs each test_that() block in its own R process.
options(keep.source = TRUE)
me <- sub("--file=", "", grep("--file=", commandArgs(), value = TRUE)); a <- commandArgs(TRUE); rs <- file.path(R.home("bin"), "Rscript.exe")
if (length(a) == 2L) {
  top <- parse(a[1]); d <- unlist(lapply(top, function(e) if (is.call(e) && identical(e[[1]], as.name("test_that"))) as.character(e[[2]])))
  tot <- c(0, 0, 0, 0)
  for (i in seq_along(d)) { o <- suppressWarnings(system2(rs, c(shQuote(me), shQuote(a[1]), shQuote(a[2]), i), stdout = TRUE, stderr = FALSE))
    v <- grep("^R [0-9]", o, value = TRUE); if (length(v)) { n <- as.numeric(strsplit(v, " ")[[1]][2:5]); tot <- tot + n; if (n[2] + n[3] > 0) cat("   problem:", d[i], grep("^MSG", o, value = TRUE), "\n") } else { cat("   CRASHED:", d[i], "\n"); tot[3] <- tot[3] + 1 } }
  cat(sprintf("%s | passed %d failed %d error %d skipped %d\n", basename(a[1]), tot[1], tot[2], tot[3], tot[4]))
} else {
  .libPaths(c(a[2], .libPaths())); Sys.setenv(NOT_CRAN = "true"); suppressMessages({library(testthat); library(polars); library(didgpu, lib.loc = a[2])})
  top <- parse(a[1]); is_t <- vapply(top, function(e) is.call(e) && identical(e[[1]], as.name("test_that")), NA); w <- which(is_t)[as.integer(a[3])]
  src <- attr(top, "srcref"); tmp <- tempfile("one"); dir.create(tmp); file.copy(list.files(dirname(normalizePath(a[1])), "^helper", full.names = TRUE), tmp); fx <- file.path(dirname(normalizePath(a[1])), "fixtures"); if (dir.exists(fx)) file.copy(fx, tmp, recursive = TRUE); f <- file.path(tmp, "test-one.R")
  writeLines(unlist(lapply(src[c(which(!is_t), w)], as.character)), f)
  r <- tryCatch(test_file(f, reporter = "silent", stop_on_failure = FALSE), finally = unlink(f)); x <- as.data.frame(r)
  cat("\nR", sum(x$passed), sum(x$failed), sum(x$error), sum(x$skipped), "\n")
  for (t in r) for (e in t$results) if (inherits(e, c("expectation_error", "expectation_failure"))) cat("MSG", substr(gsub("\\s+", " ", conditionMessage(e)), 1, 200), "\n")
}
