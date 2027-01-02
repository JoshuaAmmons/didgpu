# Quarto post-render step (see _quarto.yml): write docs/llms.txt, a plain
# index of the book's pages for AI tools (llmstxt.org). Quarto's own llms-txt
# option covers websites, not books (checked with Quarto 1.10.19). Base R only.
out <- Sys.getenv("QUARTO_PROJECT_OUTPUT_DIR", "docs")
if (file.exists(file.path(out, "index.html"))) {
  y <- readLines("_quarto.yml", warn = FALSE)
  pages <- sub("^\\s*-\\s*", "", grep("^\\s*-\\s*(index|chapters/|reference/).*\\.qmd\\s*$", y, value = TRUE))
  base <- "https://didgpu.joshuadammons.com/"
  title_of <- function(f) {
    l <- readLines(f, warn = FALSE, n = 10)
    t <- sub('^title:\\s*"?(.*?)"?\\s*$', "\\1", grep("^title:", l, value = TRUE)[1])
    if (is.na(t)) sub("\\.qmd$", "", basename(f)) else gsub("`", "", t)
  }
  lines <- c("# didgpu", "",
             "> R package for difference-in-differences: six published estimators behind one interface, checked against their reference packages.",
             "", "## Pages", "",
             sprintf("- [%s](%s%s)", vapply(pages, title_of, ""), base, sub("\\.qmd$", ".html", pages)))
  writeLines(lines, file.path(out, "llms.txt"))
  message("post-render: wrote ", file.path(out, "llms.txt"))
}

# Quarto's code-link step sometimes moves the code out of a chapter title in
# the sidebar, leaving an empty <code> inside the link and a stray linked copy
# after it. Put the name back inside the link.
if (dir.exists(out)) {
  broken <- '<code></code></span></span></a><code><a href="[^"]*"[^>]*>([^<]*)</a></code>'
  for (f in list.files(out, "\\.html$", recursive = TRUE, full.names = TRUE)) {
    h <- readLines(f, warn = FALSE)
    if (any(grepl(broken, h, perl = TRUE))) {
      writeLines(gsub(broken, "<code>\\1</code></span></span></a>", h, perl = TRUE), f)
    }
  }
}

# Short titles for the Learn DiD pages in the sidebar, the breadcrumbs and the
# previous/next links. Quarto books take these from each page's title and
# offer no setting for a shorter one, so replace the title text inside links
# to these pages. The pages themselves keep their full titles.
short_titles <- c(
  "L1-four-numbers"      = "DiD with four numbers",
  "L2-parallel-trends"   = "When trends differ",
  "L3-staggered-timing"  = "Staggered timing",
  "L4-event-study-plots" = "Reading event-study plots",
  "L5-minimum-wage-data" = "A real example")
if (dir.exists(out)) {
  for (f in list.files(out, "\\.html$", recursive = TRUE, full.names = TRUE)) {
    h <- paste(readLines(f, warn = FALSE), collapse = "\n")
    h0 <- h
    for (p in names(short_titles)) {
      link <- paste0('(?s)(<a href="[^"]*', p, '\\.html"[^>]*>(?:(?!</a>).)*?<span class="chapter-title">)[^<]*(</span>)')
      h <- gsub(link, paste0("\\1", short_titles[[p]], "\\2"), h, perl = TRUE)
    }
    if (!identical(h, h0)) writeLines(h, f)
  }
}

# In a Quarto book every citation links to the reference list of one chosen
# chapter (here the quick start), even though each citing page has its own
# list. Point each citation at the entry on its own page when that page has
# one, so a reader who clicks a citation stays on the page.
if (dir.exists(out)) {
  for (f in list.files(out, "\\.html$", recursive = TRUE, full.names = TRUE)) {
    h <- paste(readLines(f, warn = FALSE), collapse = "\n")
    ids <- regmatches(h, gregexpr('id="ref-[^"]+" class="csl-entry"', h))[[1]]
    if (!length(ids)) next
    ids <- sub('^id="(ref-[^"]+)".*$', "\\1", ids)
    h0 <- h
    for (id in ids) {
      esc <- gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", id)
      h <- gsub(paste0('href="[^"#]*#', esc, '" role="doc-biblioref"'),
                paste0('href="#', id, '" role="doc-biblioref"'), h, perl = TRUE)
    }
    if (!identical(h, h0)) writeLines(h, f)
  }
}
