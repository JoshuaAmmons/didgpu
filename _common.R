# Shared setup for the executed chapters of the docs book: printing options,
# figure size, and one plot style for every figure. The styling is applied when
# the book is built; the plots that didgpu returns are not changed.
options(digits = 4, width = 80)
suppressPackageStartupMessages(library(didgpu))
# fect loads GGally, which warns about a clash between two of its own imports
# (S7 and rlang); load it quietly here so that notice does not reach the log.
invisible(suppressWarnings(requireNamespace("GGally", quietly = TRUE)))
knitr::opts_chunk$set(fig.width = 7, fig.height = 4.2, dpi = 150,
                      fig.align = "center", out.width = "100%")
if (requireNamespace("ggplot2", quietly = TRUE)) {
  .didgpu_docs_theme <- ggplot2::theme(
    text = ggplot2::element_text(size = 12, colour = "#1f2328"),
    plot.title = ggplot2::element_blank(),
    axis.text = ggplot2::element_text(colour = "#59636e"),
    panel.grid.minor = ggplot2::element_blank(),
    panel.grid.major = ggplot2::element_line(colour = "#e6e9ec", linewidth = 0.4),
    plot.background = ggplot2::element_rect(fill = "#ffffff", colour = NA),
    panel.background = ggplot2::element_rect(fill = "#ffffff", colour = NA)
  )
  registerS3method("knit_print", "ggplot", function(x, ...) {
    print(x + .didgpu_docs_theme)
    invisible()
  }, envir = asNamespace("knitr"))
}

# Numbers quoted from the benchmarks are read from the committed results file
# when the book is built, so the text cannot drift from the measurements.
.bench <- if (file.exists("paper/benchmarks/results.csv")) {
  utils::read.csv("paper/benchmarks/results.csv", stringsAsFactors = FALSE)
}
bench_value <- function(exp, B, n, tool, variant = "base", T = 12,
                        what = c("s", "gb")) {
  what <- match.arg(what)
  r <- .bench[.bench$exp == exp & .bench$variant == variant & .bench$B == B &
                .bench$T == T & .bench$n == n & .bench$tool == tool, ]
  if (nrow(r) != 1L || r$status != "ok") {
    stop("no single finished benchmark for ",
         paste(exp, variant, B, T, n, tool))
  }
  as.numeric(if (what == "s") r$median_s else r$peak_gb)
}
bench <- function(..., what = c("s", "gb")) {
  what <- match.arg(what)
  x <- bench_value(..., what = what)
  num <- if (x >= 10) format(round(x), big.mark = ",") else
    formatC(round(x, 1), format = "f", digits = 1)
  paste(num, if (what == "s") "s" else "GB")
}
# Time and memory in one table cell.
bench_cell <- function(...) paste0(bench(..., what = "s"), ", ", bench(..., what = "gb"))

# Alt text for an event-study plot, written from the estimates themselves.
event_study_alt <- function(fit) {
  td <- didgpu_tidy(fit)
  f <- function(k) paste(sprintf("%.2f", td$estimate[td$kind == k]), collapse = ", ")
  sprintf(paste("Event-study plot with 95%% confidence intervals.",
                "Placebo estimates, from one period before treatment back: %s.",
                "Effect estimates, from the first treated period on: %s."),
          f("placebo"), f("effect"))
}

# The operating system and processor this build ran on, for the record of
# where the numbers in the book were computed.
docs_machine <- function() {
  cpu <- switch(Sys.info()[["sysname"]],
    Darwin = tryCatch(system("sysctl -n machdep.cpu.brand_string", intern = TRUE),
                      error = function(e) NA_character_),
    Linux  = tryCatch(sub(".*: ", "", grep("^model name", readLines("/proc/cpuinfo"),
                                            value = TRUE)[1]),
                      error = function(e) NA_character_),
    NA_character_)
  os <- utils::osVersion
  if (is.na(cpu[1])) os else sprintf("%s (%s)", os, trimws(cpu[1]))
}

# A p-value written for the text.
fmt_p <- function(p) if (p < 0.001) "below 0.001" else sprintf("%.3f", p)

# A bound written for the text: rounded up, so "within x" stays true.
fmt_up <- function(x, digits = 2) {
  formatC(ceiling(x * 10^digits) / 10^digits, format = "f", digits = digits)
}
pct <- function(x) paste0(round(100 * x), "%")

# Install instructions as they stand when the page is built: what
# install.packages("didgpu") gets from CRAN, if anything, and the r-universe
# command. The site can be published before r-universe has built the version
# it describes, so the text never says which version r-universe serves. The
# build stops if CRAN cannot be reached, rather than guess.
install_md <- function(changelog) {
  # available.packages() does not always fail when CRAN cannot be reached: it
  # can warn and return an empty index, which would read as "not on CRAN".
  # So read the index fresh, turn warnings into errors, and require it to
  # list packages that are certainly on CRAN before trusting what it says.
  ap <- tryCatch(
    withCallingHandlers(
      utils::available.packages(repos = "https://cloud.r-project.org",
                                max_repo_cache_age = 0),
      warning = function(w) stop(conditionMessage(w))),
    error = function(e) stop("could not read the CRAN index: ", conditionMessage(e)))
  if (nrow(ap) < 10000 || !all(c("did", "fect", "DIDmultiplegtDYN") %in% rownames(ap))) {
    stop("the CRAN index looks incomplete (", nrow(ap), " packages); not trusting it")
  }
  # The version this site describes.
  ours  <- unname(read.dcf("DESCRIPTION", fields = "Version")[1, 1])
  built <- trimws(format(Sys.Date(), "%e %B %Y"))
  universe <- paste0(
    "```r\n",
    "install.packages(\"didgpu\", repos = c(\"https://joshuaammons.r-universe.dev\",\n",
    "                                     \"https://cloud.r-project.org\"))\n",
    "```\n")
  if (!"didgpu" %in% rownames(ap)) {
    return(paste0(
      "didgpu is not on CRAN yet: when this page was built, on ", built,
      ", `install.packages(\"didgpu\")` found no such package. Install it from ",
      "r-universe, which builds the latest version on GitHub:\n\n", universe))
  }
  cran <- ap["didgpu", "Version"]
  cran_md <- "```r\ninstall.packages(\"didgpu\")\n```\n"
  if (package_version(cran) < package_version(ours)) {
    return(paste0(
      cran_md, "\n::: {.callout-warning}\n",
      "When this page was built, on ", built, ", CRAN had didgpu ", cran,
      ", older than version ", ours, ", which this site describes. Some results ",
      "differ between the two; the [changelog](", changelog, ") lists the ",
      "changes. r-universe builds the latest version on GitHub; to install ",
      "it:\n\n",
      universe, ":::\n"))
  }
  paste0("When this page was built, on ", built, ", CRAN had didgpu ", cran,
         ".\n\n", cran_md, "\nThe development version, built from GitHub:\n\n",
         universe)
}
pct1 <- function(x) sprintf("%.1f%%", 100 * x)
# A benchmark cell that may not exist in the results file.
bench_cell_or <- function(..., mem = TRUE, missing = "not measured") {
  tryCatch(if (mem) bench_cell(...) else bench(...), error = function(e) missing)
}
