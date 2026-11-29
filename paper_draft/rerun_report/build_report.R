# =============================================================================
# build_report.R -- run the reporting layer on one results root.
#
#   Rscript build_report.R <root> [<out_dir>] [options]
#
#   <root>      a folder that mirrors the Sockeye tree (results/, data/,
#               setup_record.txt): the final bring-back set, or a partial snapshot
#   <out_dir>   default <root>/report
#   --route raw|combined     which result files to read. Default: the one that
#                            exists; when both results/raw and results/combined
#                            exist it must be given (never guessed). raw is always
#                            INTERIM.
#   --arc <dir>              the frozen bundle (default: ../../arc_rerun from here);
#                            perf() is loaded from its scripts/05_summarize.R after
#                            an md5 check, and nothing in it is run or changed
#   --n-sim <n>              replicates expected per cell (default 1000)
#   --common-set all|exclude:<methods>   exclude: the PD9 fallback set (INTERIM here)
#   --accept-recorded-failures           accept recorded failed rows and deterministic
#                            failures (collect exits 4 and 5):
#                            the report is then FINAL_RECORDED_FAILURES (suffix
#                            _RECORDED_FAILURES, its own caption clause), never FINAL;
#                            off by default (they are INTERIM)
#
# Writes the tables of README.md to <out_dir>, suffixed by status (none for FINAL,
# _RECORDED_FAILURES, _INTERIM), and report_info<suffix>.txt last; an older
# report_info.txt in the same folder is renamed *_SUPERSEDED so the newest verdict wins.
# When results/summary/performance.csv exists, every shared metric is recomputed and
# compared with it; on the combined route any difference beyond 1e-12 (relative to
# max(1, |value|)) stops the run before anything is written (raw route: an INTERIM reason).
# FINAL also needs --n-sim 1000 (other values: test runs only, via RR_ALLOW_TEST_NSIM=1).
# Exit status: 0 FINAL written; 2 FINAL_RECORDED_FAILURES written; 3 INTERIM written; 1 error.
# =============================================================================

local({
  args_all <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", args_all[grepl("^--file=", args_all)])
  here <- if (length(f)) dirname(normalizePath(f[1], winslash = "/")) else normalizePath(".", winslash = "/")
  assign(".rr_here", here, envir = globalenv())
})

usage <- function(msg = NULL) {
  if (!is.null(msg)) cat("error: ", msg, "\n", sep = "")
  cat("usage: Rscript build_report.R <root> [<out_dir>] [--route raw|combined] [--arc <dir>] [--n-sim <n>]\n",
      "                               [--common-set all|exclude:<methods>] [--accept-recorded-failures]\n", sep = "")
  quit(save = "no", status = 1)
}

args <- commandArgs(trailingOnly = TRUE)
opt <- list(route = NULL, arc = file.path(.rr_here, "..", "..", "arc_rerun"), n_sim = 1000L, common = "all",
            accept = FALSE)
pos <- character(0)
i <- 1L
while (i <= length(args)) {
  a <- args[i]
  val <- function() { if (i + 1L > length(args)) usage(paste(a, "needs a value")); args[i + 1L] }
  if (a == "--route") { opt$route <- val(); i <- i + 2L }
  else if (a == "--arc") { opt$arc <- val(); i <- i + 2L }
  else if (a == "--n-sim") { opt$n_sim <- as.integer(val()); i <- i + 2L }
  else if (a == "--common-set") { opt$common <- val(); i <- i + 2L }
  else if (a == "--accept-recorded-failures") { opt$accept <- TRUE; i <- i + 1L }
  else if (a %in% c("-h", "--help")) usage()
  else if (grepl("^--", a)) usage(paste("unknown option", a))
  else { pos <- c(pos, a); i <- i + 1L }
}
if (!length(pos) || length(pos) > 2) usage()
root <- pos[1]
if (!dir.exists(root)) usage(paste("no such folder:", root))
out_dir <- if (length(pos) == 2) pos[2] else file.path(root, "report")
if (is.na(opt$n_sim) || opt$n_sim < 1) usage("--n-sim must be a positive integer")

has_raw <- dir.exists(file.path(root, "results", "raw"))
has_comb <- dir.exists(file.path(root, "results", "combined"))
route <- opt$route
if (is.null(route)) {
  if (has_raw && has_comb) usage("both results/raw and results/combined exist: give --route raw|combined")
  route <- if (has_comb) "combined" else if (has_raw) "raw" else usage("no results/raw or results/combined under the root")
}
if (!route %in% c("raw", "combined")) usage("--route must be raw or combined")

source(file.path(.rr_here, "report_lib.R"))
rr_init(opt$arc)
t0 <- proc.time()[["elapsed"]]
inp <- rr_read_inputs(root, route, n_sim = opt$n_sim)
res <- rr_build(inp, accept_recorded_failures = opt$accept, common_rule = opt$common)
files <- rr_write_outputs(res, inp, out_dir, lib_dir = .rr_here)

# ---- short completeness summary ----------------------------------------------------
ct <- res$cells
cat(sprintf("Reporting layer: %s   (route %s, root %s)\n", res$status, inp$route, inp$root))
cat(sprintf("Cells, done/expected (* = nothing left to run):\n"))
cat(sprintf("  %-8s %s\n", "", paste(sprintf("%-12s", inp$scenarios), collapse = "")))
for (m in inp$methods) {
  v <- vapply(inp$scenarios, function(s) {
    r <- ct[ct$Method_Family == m & ct$Scenario == s, ]
    sprintf("%-12s", sprintf("%d/%d%s", r$Done, r$Expected, if (r$Nothing_Left_To_Run) "*" else ""))
  }, "")
  cat(sprintf("  %-8s %s\n", m, paste(v, collapse = "")))
}
fl <- ct[(ct$Row_Error_Reps > 0 | ct$Error > 0 | ct$Warn_Markers > 0) %in% TRUE, ]
cat(sprintf("Failed rows / error markers / warn markers: %s\n",
            if (nrow(fl)) paste(sprintf("%s/%s %d/%d/%d", fl$Method_Family, fl$Scenario, fl$Row_Error_Reps, fl$Error,
                                        fl$Warn_Markers), collapse = ", ") else "none"))
cat("Common set C per scenario (methods with nothing left to run):\n")
for (x in res$scenarios) {
  cat(sprintf("  %-9s n = %d  [%s]\n", x$scenario, length(x$C), paste(x$included_methods, collapse = ", ")))
}
sp <- res$tables$spread
sg <- sp[sp$n_sign_change %in% seq_len(1e4), , drop = FALSE]
cat(sprintf("Bias sign changes (PCBR > 100; see ABR; resolved = |Bias| > 2 MCSE): %s\n",
            if (nrow(sg)) paste(sprintf("%s: %s (resolved %d of %d)", sg$Scenario, sg$Sign_Change_Pipelines,
                                        as.integer(sg$n_sign_change_resolved), as.integer(sg$n_sign_change)),
                                collapse = "; ") else "none"))
s7 <- res$tables$sa7_hal2025
s7 <- s7[!duplicated(s7$Scenario), , drop = FALSE]
cat(sprintf("SA7 (2025 HAL specification) sets: %s\n",
            paste(sprintf("%s %s n = %d of %d%s", s7$Scenario, s7$Set, s7$n, s7$n_base,
                          ifelse(s7$Inputs_Complete, "", " (inputs incomplete: provisional)")), collapse = "; ")))
cat(sprintf("Q1-flagged bootstrap rows: %s\n", if (nzchar(res$q1_flagged)) res$q1_flagged else "none"))
cat(sprintf("Reproduction of performance.csv: %s (%s)\n", res$repro$status, res$repro$detail))
cat(sprintf("Empirical: %s (%s)\n", res$empirical$status, res$empirical$source))
if (nzchar(res$zero_draw_rows)) cat(sprintf("Bootstrap rows with < 2 draws (failed rows; replicate leaves C): %s\n", res$zero_draw_rows))
if (length(res$pairs_undetermined)) cat(sprintf("Paired verdicts undetermined (NA): %d\n", length(res$pairs_undetermined)))
if (length(res$recorded_failures)) {
  cat("Recorded failures accepted (--accept-recorded-failures):\n")
  for (r in res$recorded_failures) cat("  - ", r, "\n", sep = "")
}
if (length(res$reasons)) {
  cat("Why not FINAL:\n")
  for (r in res$reasons) cat("  - ", r, "\n", sep = "")
}
cat(sprintf("Wrote %d files to %s in %.1f s:\n  %s\n", length(files), normalizePath(out_dir, winslash = "/"),
            proc.time()[["elapsed"]] - t0, paste(files, collapse = ", ")))
quit(save = "no", status = switch(res$status, FINAL = 0L, FINAL_RECORDED_FAILURES = 2L, 3L))
