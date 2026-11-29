# =============================================================================
# 06_time_records.R -- assemble the empirical (NHANES) results for the paper:
#   results/empirical/time_records.rds   runtime table input (manuscript Table 4)
#   results/empirical/combined_df.rds    estimates for the motivating-example figure
#   results/empirical/empirical_summary.csv
#
#   Rscript scripts/06_time_records.R
#   OALR_ALLOW_MISSING=1   go on without the methods that have no valid result;
#                          the three outputs are then named *_PARTIAL
#
# Refuses results computed with reduced (smoke-test) settings, always. Then
# requires a valid result for every method in config/config.R: each must pass
# `Rscript scripts/run_empirical.R <method> --check` with exit 0 (readable,
# computed by this code, driver and settings; 3 = no result, 4 = invalid).
# Otherwise it stops (exit 1) and names them; with OALR_ALLOW_MISSING=1 it
# prints a PARTIAL banner and writes time_records_PARTIAL.rds,
# combined_df_PARTIAL.rds and empirical_summary_PARTIAL.csv, leaving the final
# outputs as they were. A complete run removes the *_PARTIAL files. Runtimes
# from a bootstrap that was resumed after an interruption are flagged, because
# their wall-clock time was measured across two jobs.
# Columns of time_records.rds:
#   Method                  2025 label
#   Computation_Time_sec    the 2025 definition (for LASSO and C-TMLE: the
#                           estimator step alone; others: the whole pipeline)
#   Pipeline_Time_sec       the whole pipeline including shared selection fits
#   Resumed                 TRUE if the bootstrap was resumed from a checkpoint
# =============================================================================

source("R/setup.R")
cfg <- CFG
allow_missing <- nzchar(Sys.getenv("OALR_ALLOW_MISSING"))
emp_dir <- file.path(cfg$results_dir, "empirical")
files <- file.path(emp_dir, paste0(cfg$methods, ".rds"))
files <- files[file.exists(files)]
if (!length(files)) stop("no empirical results in ", emp_dir)
red <- vapply(files, function(f) isTRUE(tryCatch(readRDS(f)$meta$reduced, error = function(e) FALSE)), logical(1))
if (any(red)) stop("reduced (smoke-test) empirical results present: ", paste(basename(files[red]), collapse = ", "))

# every method needs a valid result; run_empirical.R --check decides
rscript <- file.path(R.home("bin"), "Rscript")
rc <- vapply(cfg$methods, function(m) {
  out <- suppressWarnings(system2(rscript, c("scripts/run_empirical.R", m, "--check"), stdout = TRUE, stderr = TRUE))
  cat(paste0("  | ", out), sep = "\n")
  st <- attr(out, "status")
  if (is.null(st)) 0L else as.integer(st)
}, integer(1))
bad <- cfg$methods[rc != 0L]
if (length(bad)) {
  what <- sprintf("%s (--check exit %d%s)", bad, rc[bad],
                  ifelse(rc[bad] == 3L, ": no result", ifelse(rc[bad] == 4L, ": invalid", "")))
  if (!allow_missing) {
    stop("no valid empirical result for ", paste(what, collapse = ", "), ". Resubmit with ",
         "bash slurm/submit_empirical.sh once no oalr_emp_* job is queued, or set OALR_ALLOW_MISSING=1 ",
         "for *_PARTIAL outputs.", call. = FALSE)
  }
  if (length(bad) == length(cfg$methods)) stop("no valid empirical result for any method", call. = FALSE)
  log_msg(strrep("=", 72))
  log_msg("PARTIAL: OALR_ALLOW_MISSING is set; going on WITHOUT ", paste(what, collapse = ", "))
  log_msg("PARTIAL: outputs are written as *_PARTIAL and are NOT the paper's tables")
  log_msg(strrep("=", 72))
}
partial <- length(bad) > 0
sfx <- if (partial) "_PARTIAL" else ""
files <- sort(file.path(emp_dir, paste0(setdiff(cfg$methods, bad), ".rds")))
objs <- lapply(files, readRDS)

rows <- bind_rows_fill(lapply(objs, function(x) {
  r <- x$rows
  r$Resumed <- isTRUE(x$meta$resumed)
  r$cpus <- x$meta$cpus
  r
}))
est_time <- if ("Estimator_Time_sec" %in% names(rows)) rows$Estimator_Time_sec else NA
pipe_time <- if ("Pipeline_Time_sec" %in% names(rows)) rows$Pipeline_Time_sec else NA
tr <- data.frame(
  Method = rows$Method,
  Computation_Time_sec = ifelse(is.na(est_time), rows$Computation_Time_sec, est_time),
  Pipeline_Time_sec = ifelse(is.na(pipe_time), rows$Computation_Time_sec, pipe_time),
  Resumed = rows$Resumed, cpus = rows$cpus, stringsAsFactors = FALSE)
if (any(tr$Resumed)) log_msg("WARNING: resumed runs (time spans two jobs): ", paste(tr$Method[tr$Resumed], collapse = ", "))
if (any(tr$cpus != "1")) log_msg("WARNING: runs not on exactly 1 CPU: ", paste(unique(tr$Method[tr$cpus != "1"]), collapse = ", "))
saveRDS(tr, file.path(emp_dir, paste0("time_records", sfx, ".rds")))
cd <- rows[, intersect(c("Method", "Method_ID", "Estimate", "SE", "CI.Lower", "CI.Upper", "CI.Type",
                         "Wald.Lower", "Wald.Upper"), names(rows))]
saveRDS(cd, file.path(emp_dir, paste0("combined_df", sfx, ".rds")))
write.csv(merge(cd, tr, by = "Method", sort = FALSE), file.path(emp_dir, paste0("empirical_summary", sfx, ".csv")),
          row.names = FALSE)
print(merge(cd[, c("Method", "Estimate", "SE", "CI.Lower", "CI.Upper")], tr[, c("Method", "Computation_Time_sec", "Pipeline_Time_sec")],
            by = "Method", sort = FALSE), digits = 4)
if (partial) {
  if (file.exists(file.path(emp_dir, "time_records.rds"))) {
    log_msg("time_records.rds, combined_df.rds and empirical_summary.csv (an earlier complete run) left unchanged")
  }
  log_msg("PARTIAL: wrote time_records_PARTIAL.rds, combined_df_PARTIAL.rds, empirical_summary_PARTIAL.csv in ", emp_dir)
} else {
  unlink(file.path(emp_dir, c("time_records_PARTIAL.rds", "combined_df_PARTIAL.rds", "empirical_summary_PARTIAL.csv")))
  log_msg("wrote time_records.rds, combined_df.rds, empirical_summary.csv in ", emp_dir)
}
