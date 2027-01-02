# Build the function reference of the docs book from the package's Rd files.
#
# Runs as the Quarto pre-render step (see _quarto.yml) and writes
# reference/*.qmd. Do not edit those files by hand: edit the roxygen comments
# in R/, run devtools::document(), and render again. Uses base R only, so it
# also runs in the docs workflow.

if (!dir.exists("man")) stop("run from the package root")

groups <- list(
  estimate = list(
    title = "Estimators",
    intro = "Functions that fit a model. The estimator chapters explain when to use each.",
    rd = c("didgpu", "didgpu_cs", "didgpu_cs_aggregate", "didgpu_fect",
           "didgpu_did_static", "didgpu_cs_continuous", "didgpu_did_continuous",
           "didgpu_twfe", "didgpu_freyaldenhoven", "didgpu_bacon",
           "didgpu_by", "didgpu_by_path", "didgpu_compute_paths")),
  results = list(
    title = "Results and plots",
    intro = "Extract estimates, tables and plots from a fit.",
    rd = c("didgpu_tidy", "tidy.didgpu_result", "didgpu_glance",
           "glance.didgpu_result", "coef.didgpu_result",
           "confint.didgpu_result", "vcov.didgpu_result",
           "summary.didgpu_result", "plot.didgpu_result",
           "plot.didgpu_loo_result", "didgpu_event_study_data",
           grep("^print\\.", sub("\\.Rd$", "", list.files("man", "\\.Rd$")),
                value = TRUE))),
  `diagnostics-and-sensitivity` = list(
    title = "Tests, sensitivity and comparisons",
    intro = "Placebo and equivalence tests, sensitivity analysis, and comparison with the reference packages.",
    rd = c("didgpu_honest_did", "didgpu_equivalence", "didgpu_joint_placebo",
           "didgpu_fect_placebo", "didgpu_fect_equivalence", "didgpu_loo",
           "didgpu_test_sharp_null", "didgpu_compare")),
  checkpoints = list(
    title = "Checkpoints",
    intro = "Save, resume and extend long bootstrap runs.",
    rd = c("didgpu_resume", "didgpu_bootstrap_more", "didgpu_init_checkpoint",
           "didgpu_load_checkpoint", "didgpu_aggregate_cells")),
  data = list(
    title = "Data and planning",
    intro = "Simulate panels with a known effect, and look at a panel before fitting.",
    rd = c("didgpu_simulate_panel", "didgpu_simulate_panel_bidir",
           "didgpu_summarize_panel", "didgpu_estimate_runtime")),
  backends = list(
    title = "Backends and GPU",
    intro = "Which backends this installation has, and smoke tests of the compiled code.",
    rd = c("didgpu_backend_info", "didgpu_has_cuda_support",
           "didgpu_cpu_hello", "didgpu_run_saxpy"))
)

all_rd <- sub("\\.Rd$", "", list.files("man", "\\.Rd$"))
skip <- "didgpu-package"
listed <- unlist(lapply(groups, `[[`, "rd"))
missing <- setdiff(all_rd, c(listed, skip))
if (length(missing)) groups$results$rd <- c(groups$results$rd, missing)
unknown <- setdiff(listed, all_rd)
if (length(unknown)) stop("Rd files not found: ", paste(unknown, collapse = ", "))

dbs <- lapply(setNames(all_rd, all_rd), function(n) tools::parse_Rd(file.path("man", paste0(n, ".Rd"))))
tag <- function(x) { t <- attr(x, "Rd_tag"); if (is.null(t)) "" else t }

# Which page and anchor each topic and alias lives on.
page_of <- character()
for (g in names(groups)) for (n in groups[[g]]$rd) page_of[n] <- g
alias_to <- character()
for (n in setdiff(all_rd, skip)) {
  for (el in dbs[[n]]) if (tag(el) == "\\alias") alias_to[trimws(paste(unlist(el), collapse = ""))] <- n
}
anchor <- function(n) gsub("[^a-z0-9]+", "-", tolower(n))

esc <- function(s) {
  s <- gsub("\\\\", "\\\\\\\\", s)
  s <- gsub("$", "\\$", s, fixed = TRUE)
  s <- gsub("<", "\\<", s, fixed = TRUE)
  s <- gsub("*", "\\*", s, fixed = TRUE)
  s
}
flat <- function(x) paste(unlist(lapply(x, function(e) if (is.list(e)) flat(e) else as.character(e))), collapse = "")

# code = TRUE: inside code, keep text verbatim.
md <- function(x, code = FALSE, here = NULL) {
  if (!is.list(x)) {
    s <- as.character(x)
    return(if (code) s else esc(s))
  }
  t <- tag(x)
  inner <- function(e = x, code. = code) paste(vapply(e, md, "", code = code., here = here), collapse = "")
  switch(t,
    "TEXT" = , "RCODE" = , "VERB" = , "COMMENT" = {
      s <- paste(unlist(x), collapse = "")
      if (t == "COMMENT") "" else if (code || t != "TEXT") s else esc(s)
    },
    "\\code" = , "\\verb" = , "\\samp" = , "\\kbd" = , "\\env" = , "\\option" = ,
    "\\file" = , "\\command" = , "\\var" = {
      s <- gsub("`", "'", flat(x))
      if (code) s else {
        fn <- sub("\\(.*$", "", s)
        if (!is.null(alias_to[fn]) && !is.na(alias_to[fn]) && !is.na(page_of[alias_to[fn]]))
          sprintf("[`%s`](%s.qmd#%s)", s, page_of[alias_to[fn]], anchor(alias_to[fn]))
        else paste0("`", s, "`")
      }
    },
    "\\link" = {
      s <- flat(x)
      if (code) s else if (!is.na(alias_to[s]) && !is.na(page_of[alias_to[s]]))
        sprintf("[`%s`](%s.qmd#%s)", s, page_of[alias_to[s]], anchor(alias_to[s]))
      else paste0("`", s, "`")
    },
    "\\linkS4class" = paste0("`", flat(x), "`"),
    "\\emph" = paste0("*", inner(), "*"),
    "\\strong" = , "\\bold" = paste0("**", inner(), "**"),
    "\\pkg" = paste0("**", flat(x), "**"),
    "\\sQuote" = paste0("'", inner(), "'"),
    "\\dQuote" = paste0('"', inner(), '"'),
    "\\acronym" = , "\\abbr" = , "\\dfn" = , "\\cite" = , "\\special" = inner(),
    "\\R" = "R", "\\dots" = , "\\ldots" = "...", "\\cr" = "\n",
    "\\url" = paste0("<", flat(x), ">"),
    "\\email" = paste0("<", flat(x), ">"),
    "\\href" = paste0("[", md(x[[2]], here = here), "](", flat(x[[1]]), ")"),
    "\\eqn" = paste0("$", flat(x[[1]]), "$"),
    "\\deqn" = paste0("\n\n$$", flat(x[[1]]), "$$\n\n"),
    "\\enc" = md(x[[1]], code, here),
    "\\method" = , "\\S3method" = flat(x[[1]]),
    "\\dontrun" = paste0("## Not run:\n", inner(code. = TRUE), "\n## End(Not run)"),
    "\\donttest" = , "\\dontshow" = , "\\testonly" = inner(code. = TRUE),
    "\\preformatted" = paste0("\n\n```\n", flat(x), "\n```\n\n"),
    "\\itemize" = , "\\enumerate" = {
      bullet <- if (t == "\\enumerate") "1. " else "- "
      out <- ""; cur <- NULL
      for (e in x) {
        if (tag(e) == "\\item") { if (!is.null(cur)) out <- paste0(out, bullet, trimws(cur), "\n"); cur <- "" }
        else if (!is.null(cur)) cur <- paste0(cur, gsub("\\s*\n\\s*", " ", md(e, here = here)))
      }
      if (!is.null(cur)) out <- paste0(out, bullet, trimws(cur), "\n")
      paste0("\n\n", out, "\n")
    },
    "\\describe" = {
      out <- ""
      for (e in x) if (tag(e) == "\\item")
        out <- paste0(out, "- **", trimws(md(e[[1]], here = here)), "**: ",
                      trimws(gsub("\\s*\n\\s*", " ", md(e[[2]], here = here))), "\n")
      paste0("\n\n", out, "\n")
    },
    "\\tabular" = {
      rows <- strsplit(md(x[[2]], here = here), "\n", fixed = TRUE)[[1]]
      rows <- trimws(rows[nzchar(trimws(rows))])
      cells <- lapply(rows, function(r) trimws(strsplit(r, "\t", fixed = TRUE)[[1]]))
      k <- max(lengths(cells))
      fmt <- function(v) paste0("| ", paste(c(v, rep("", k - length(v))), collapse = " | "), " |")
      paste0("\n\n", fmt(cells[[1]]), "\n", fmt(rep("---", k)), "\n",
             paste(vapply(cells[-1], fmt, ""), collapse = "\n"), "\n\n")
    },
    "\\tab" = "\t",
    "\\if" = if (flat(x[[1]]) %in% c("html", "text")) md(x[[2]], code, here) else "",
    "\\ifelse" = if (flat(x[[1]]) %in% c("html", "text")) md(x[[2]], code, here) else md(x[[3]], code, here),
    "\\out" = flat(x),
    "\\Sexpr" = , "\\figure" = , "\\newcommand" = , "\\renewcommand" = "",
    "\\item" = inner(),
    inner()
  )
}
prose <- function(x) {
  s <- md(x)
  lines <- sub("^[ \t]+", "", strsplit(s, "\n", fixed = TRUE)[[1]])
  s <- paste(lines, collapse = "\n")
  gsub("\n{3,}", "\n\n", trimws(s))
}
section <- function(db, name) { for (el in db) if (tag(el) == name) return(el); NULL }

topic_md <- function(n) {
  db <- dbs[[n]]
  title <- trimws(gsub("\\s+", " ", md(section(db, "\\title"))))
  usage <- section(db, "\\usage")
  aliases <- vapply(Filter(function(e) tag(e) == "\\alias", db), function(e) trimws(flat(e)), "")
  head <- if (grepl("^[a-z]+\\.didgpu", n)) n else paste0(n, "()")
  out <- c(sprintf("## `%s` {#%s}", head, anchor(n)), "", paste0("**", title, "**"), "")
  d <- section(db, "\\description"); if (!is.null(d)) out <- c(out, prose(d), "")
  if (!is.null(usage)) {
    u <- trimws(md(usage, code = TRUE))
    u <- gsub("\n{2,}", "\n", u)
    out <- c(out, "### Usage", "", "```r", u, "```", "")
  }
  a <- section(db, "\\arguments")
  if (!is.null(a)) {
    out <- c(out, "### Arguments", "")
    for (e in a) if (tag(e) == "\\item") {
      nm <- trimws(md(e[[1]], code = TRUE))
      out <- c(out, paste0("`", nm, "`"),
               paste0(":   ", gsub("\n\n", "\n\n    ", prose(e[[2]]))), "")
    }
  }
  for (s in c("\\details", "\\value")) {
    v <- section(db, s)
    if (!is.null(v)) out <- c(out, if (s == "\\details") "### Details" else "### Value", "", prose(v), "")
  }
  for (el in db) if (tag(el) == "\\section")
    out <- c(out, paste("###", trimws(md(el[[1]]))), "", prose(el[[2]]), "")
  r <- section(db, "\\references"); if (!is.null(r)) out <- c(out, "### References", "", prose(r), "")
  sa <- section(db, "\\seealso"); if (!is.null(sa)) out <- c(out, "### See also", "", prose(sa), "")
  ex <- section(db, "\\examples")
  if (!is.null(ex)) {
    e <- trimws(md(ex, code = TRUE))
    out <- c(out, "### Examples", "", "```r", e, "```", "")
  }
  list(md = paste(out, collapse = "\n"), title = title, head = head, aliases = aliases)
}

dir.create("reference", showWarnings = FALSE)
hdr <- "<!-- Generated by tools/build-reference.R from man/*.Rd. Do not edit by hand. -->"
idx <- c("---", 'title: "Function reference"', "---", "", hdr, "",
         "Every function exported by didgpu, grouped by task. Each entry is generated from the package's help page, so it matches `?function_name` in R.", "")
for (g in names(groups)) {
  G <- groups[[g]]
  tops <- lapply(G$rd, topic_md)
  page <- c("---", sprintf('title: "%s"', G$title), "---", "", hdr, "", G$intro, "",
            vapply(tops, `[[`, "", "md"))
  writeLines(page, file.path("reference", paste0(g, ".qmd")), useBytes = TRUE)
  idx <- c(idx, sprintf("## [%s](%s.qmd)", G$title, g), "", G$intro, "",
           "| Function | Purpose |", "|---|---|",
           sprintf("| [`%s`](%s.qmd#%s) | %s |", vapply(tops, `[[`, "", "head"), g,
                   anchor(G$rd), gsub("|", "\\|", vapply(tops, `[[`, "", "title"), fixed = TRUE)),
           "")
}
writeLines(idx, "reference/index.qmd", useBytes = TRUE)

ns <- readLines("NAMESPACE")
exports <- sub("^export\\((.*)\\)$", "\\1", grep("^export\\(", ns, value = TRUE))
covered <- unique(unname(alias_to[names(alias_to) %in% exports]))
nocover <- setdiff(exports, names(alias_to))
if (length(nocover)) stop("exported without a help page: ", paste(nocover, collapse = ", "))
message(sprintf("build-reference: %d help pages, %d exports, all covered", length(setdiff(all_rd, skip)), length(exports)))
