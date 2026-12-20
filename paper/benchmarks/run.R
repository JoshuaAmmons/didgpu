# Runs every job in the grid that has no result yet, one at a time.
# Rscript run.R [pilot]   Safe to stop and start again.
here <- normalizePath(Sys.getenv("DIDGPU_BENCH", "."), "/"); pilot <- "pilot" %in% commandArgs(TRUE)
dir <- file.path(here, if (pilot) "pilot" else "results"); dir.create(dir, FALSE)
g <- function(...) expand.grid(..., stringsAsFactors = FALSE)
big <- c(1000L, 5000L, 20000L, 100000L)
grid <- rbind(
  g(tool = c("ref", "r", "cuda"), exp = "dcdh", variant = c("base", "cluster", "controls"), B = 0, n = big, np = c(12L, 30L)),
  g(tool = "cpu", exp = "dcdh", variant = "base", B = 0, n = big, np = c(12L, 30L)),
  g(tool = c("ref", "r", "r12", "cuda"), exp = "dcdh", variant = "base", B = 100, n = big[1:3], np = 12L),
  g(tool = c("ref", "r", "cuda"), exp = "cs", variant = c("base", "cov"), B = c(0, 1000), n = big, np = c(12L, 30L)),
  g(tool = c("ref", "r"), exp = "fect", variant = c("fe", "ife", "mc"), B = 0, n = c(200L, 1000L, 5000L, 20000L), np = 30L),
  g(tool = "cuda", exp = "fect", variant = "mc", B = 0, n = c(5000L, 20000L), np = 30L),
  g(tool = c("ref", "ref12", "r", "r12"), exp = "fect", variant = c("fe", "ife", "mc"), B = 200, n = c(200L, 1000L), np = 30L),
  g(tool = c("ref", "r"), exp = "dcdh", variant = c("cont1", "cont2"), B = 0, n = c(80L, 400L), np = c(6L, 8L, 10L, 12L)),
  g(tool = c("ref", "r"), exp = "contdid", variant = "base", B = 1000, n = c(1000L, 10000L, 100000L), np = 2L))
grid$lambda <- 8; grid$reps <- 5; grid$budget <- 300; limit <- 1200
if (pilot) { grid <- grid[grid$n %in% c(200L, 1000L) & grid$np != 12L | (grid$np == 12L & grid$n == 1000L), ]; grid$reps <- 1; limit <- 240 }
grid$id <- with(grid, paste(exp, variant, paste0("B", B), paste0("T", np), paste0("n", n), tool, sep = "-"))
# Small sizes first, so a partial run is still useful; tools in random order.
set.seed(42); grid <- grid[order(grid$n * grid$np * ifelse(grid$B > 0, 20, 1), runif(nrow(grid))), ]
say <- function(...) cat(format(Sys.time(), "%a %H:%M:%S"), ..., "\n")
say(nrow(grid), "jobs"); rs <- file.path(R.home("bin"), "Rscript.exe")
for (i in seq_len(nrow(grid))) {
  j <- grid[i, ]; f <- file.path(dir, paste0(j$id, ".rds")); if (file.exists(f)) next
  # Skip sizes above one that already ran out of time or failed for this tool.
  same <- grid$id[grid$tool == j$tool & grid$exp == j$exp & grid$variant == j$variant & grid$B == j$B & (grid$np == j$np & grid$n < j$n | grid$np < j$np & grid$n == j$n)]
  bad <- Filter(function(s) { q <- file.path(dir, paste0(s, ".rds")); file.exists(q) && readRDS(q)$status %in% c("timeout", "memory", "skipped", "crashed") }, same)
  if (length(bad)) { saveRDS(list(status = "skipped", notes = paste("after", bad[1])), f); say(j$id, "skipped"); next }
  # Wait while on battery: timings there are about three times slower.
  repeat { b <- suppressWarnings(system2("powershell", c("-NoProfile", "-Command", "(Get-CimInstance Win32_Battery).BatteryStatus"), stdout = TRUE)); if (!identical(trimws(b[1]), "1")) break; say("on battery, waiting"); Sys.sleep(300) }
  jf <- tempfile(fileext = ".rds"); of <- tempfile(fileext = ".rds"); saveRDS(as.list(j), jf)
  px <- processx::process$new(rs, c(file.path(here, "worker.R"), jf, of), stdout = NULL, stderr = NULL, cleanup_tree = TRUE)
  t0 <- Sys.time(); why <- "crashed"
  while (px$is_alive()) {
    Sys.sleep(0.5); el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    gb <- tryCatch(px$get_memory_info()[["pagefile"]] / 2^30, error = function(e) 0)
    if (el > limit || gb > 36) { why <- if (gb > 36) "memory" else "timeout"; px$kill_tree(); break }
  }
  r <- if (file.exists(of)) tryCatch(readRDS(of), error = function(e) NULL)
  if (is.null(r)) r <- list(status = why, notes = sprintf("no timed run finished in %.0f s", el))
  r$job <- as.list(j); r$when <- Sys.time(); saveRDS(r, f)
  say(sprintf("%d/%d", i, nrow(grid)), j$id, r$status, if (r$status == "ok") sprintf("median %.2fs (%d runs) %.1f GB", median(r$times), length(r$times), r$peak_gb) else substr(paste(r$notes, collapse = " "), 1, 140))
}
writeLines(capture.output(sessionInfo()), file.path(dir, "sessionInfo.txt")); say("ALL DONE")
