# =============================================================================
# 04_collect.R -- gather per-replicate files into one file per method x scenario,
# report completeness and provenance, and write drop-in copies for the manuscript.
#
#   Rscript scripts/04_collect.R [methods|all] [scenarios|all]
#
# Writes
#   results/combined/<method>_<scenario>.rds          all rows (one per pipeline x replicate)
#   results/combined/<method>_<scenario>_psdiag.rds   propensity-score diagnostics (if any)
#   results/combined/<method>_<scenario>_boot.rds     bootstrap draws (OAL, GLiDeR, HAL)
#   results/combined/collect_status.csv               one row per expected cell
#   results/combined/collect_result.txt               exit status and scope of this collect, read by
#                                                     05_summarize.R; removed at the start, so a
#                                                     collect that dies leaves none
#   results/legacy/simulations/<method>/results/...   same names the manuscript reads
#                                                     (e.g. lasso_nhanes_scenarioER.rds): FINAL cells only
#   results/legacy_interim/simulations/<method>/...   the same copies for every other cell
# A cell is FINAL when replicates 1..n_sim are all saved, none is recorded as
# failed, no pipeline row failed, and it has no warning other than reduced
# (smoke-test) settings; a copy of reduced results gets <file>.REDUCED.txt next
# to it. A final copy replaces the cell's interim one. A non-final cell never
# writes or deletes a results/legacy copy: one from an earlier final collect
# stays (logged) until the next one. Column legacy_copy says where this collect
# put the cell (final, interim, none).
# A cell is EXPECTED when it was named on the command line or its scenario has
# passed the gate; an expected cell with no results is reported, not skipped.
# It also verifies every replicate input file of every gated scenario against
# the manifest checksums (and the anchor), reporting any that are missing or
# changed -- e.g. deleted by the /scratch purge before a late task needs them.
# Exit status (slurm/job_collect.sbatch passes it on, so the final e-mail reads
# COMPLETED only when the campaign is); precedence 1 > 5 > 4 > 0:
#   0  every expected cell complete and consistent, with no failed rows
#   1  something is left to run or is wrong: an expected cell has missing or
#      unreadable replicates or a recorded failure that a resubmission retries,
#      mixes code/data/settings versions or holds reduced (smoke-test) results;
#      an input file is missing or changed; no cell is expected; or collect
#      itself failed. Interim collects normally exit 1.
#   5  nothing is left to run, but some expected replicates are recorded
#      DETERMINISTIC failures (same code, data and truth files; column
#      error_known), which a resubmission skips (scripts/run_method.R). Read
#      their rep_NNNN.error.rds; OALR_RETRY_FAILED=1 or `bash slurm/retry_reps.sh
#      <method> <scenario> errors` retries them. Rows may have failed too.
#   4  every expected replicate present and consistent, but some pipeline rows
#      failed (non-finite Estimate/SE or an Error; columns done_row_errors and
#      row_error_reps). Failed rows are kept and not retried, since a rerun
#      repeats the same seed. After fixing an environment cause (memory, file
#      system), retry them with `bash slurm/retry_reps.sh <method> <scenario>
#      failed-rows` (README.md, "Resubmitting and failed rows").
# boot_reps_below_90pct is information only and never changes the exit status:
# replicates whose percentile-bootstrap row has N_Successful_Boots below
# ceiling(0.9 * n_boot); scripts/check_boot_quality.R lists them.
# =============================================================================

source("R/setup.R")
cfg <- CFG
args <- commandArgs(trailingOnly = TRUE)
explicit_m <- length(args) >= 1 && args[1] != "all"
explicit_s <- length(args) >= 2 && args[2] != "all"
methods <- if (explicit_m) strsplit(args[1], ",")[[1]] else cfg$methods
scen_names <- if (explicit_s) strsplit(args[2], ",")[[1]] else cfg$scenario_names

comb_dir <- file.path(cfg$results_dir, "combined")
dir.create(comb_dir, recursive = TRUE, showWarnings = FALSE)
result_file <- file.path(comb_dir, "collect_result.txt")
unlink(result_file)    # written last, so a collect that dies leaves no verdict
status <- list()
problem <- FALSE       # left to run, inconsistent or input problem: exit 1
det_problem <- FALSE   # nothing left to run, some replicates failed deterministically: exit 5
row_problem <- FALSE   # complete, but some pipeline rows failed: exit 4
n_expected <- 0L
exp_scen <- character(0)
n_boot_low <- 0L
kept_final <- character(0)
REDUCED_WARN <- "reduced (smoke-test) settings present"

# file_md5() once per file: every method's cell checks the same data files
md5_seen <- new.env(hash = TRUE)
fmd5 <- function(f) {
  v <- md5_seen[[f]]
  if (is.null(v)) { v <- file_md5(f); assign(f, v, envir = md5_seen) }
  v
}
copy_path <- function(final, m, name) {
  file.path(cfg$results_dir, if (final) "legacy" else "legacy_interim", "simulations", m, "results", name)
}
put_copy <- function(obj, m, name, final, reduced) {
  f <- copy_path(final, m, name)
  save_atomic(obj, f)
  mark <- paste0(f, ".REDUCED.txt")
  if (reduced) writeLines("reduced (smoke-test) settings: not for the paper", mark) else unlink(mark)
  if (final) unlink(paste0(copy_path(FALSE, m, name), c("", ".REDUCED.txt")))
}

for (s in scen_names) {
  scen <- get_scenario(cfg, s)
  gated <- file.exists(file.path(cfg$dgp_dir, paste0("GATE_PASSED_", s)))
  for (m in methods) {
    d <- raw_dir(cfg, m, s)
    expected <- explicit_s || gated
    if (expected) { n_expected <- n_expected + 1L; exp_scen <- union(exp_scen, s) }
    if (!dir.exists(d)) {
      if (expected) {
        status[[paste(m, s)]] <- data.frame(method = m, scenario = s, expected = cfg$n_sim, done = 0L,
                                            done_row_errors = 0L, error = 0L, missing = cfg$n_sim,
                                            first_missing = "1-...", nonfinite_rows = "", error_messages = "",
                                            warnings = "never started", row_error_reps = "",
                                            boot_reps_below_90pct = NA_integer_, error_known = 0L,
                                            legacy_copy = "none", stringsAsFactors = FALSE)
        problem <- TRUE
        log_msg(sprintf("%-8s %-9s NOT STARTED (no results folder)", m, s))
      }
      next
    }
    files <- sort(list.files(d, pattern = "^rep_[0-9]+[.]rds$", full.names = TRUE))
    efiles <- sort(list.files(d, pattern = "^rep_[0-9]+[.]error[.]rds$", full.names = TRUE))
    # an unreadable result file is reported (and left in place), not fatal for the other cells
    objs <- lapply(files, function(f) tryCatch(readRDS(f), error = function(e) NULL))
    readable <- vapply(objs, function(x) is.list(x) && is.data.frame(x$rows) && is.list(x$meta) &&
                         length(x$meta$rep) == 1, logical(1))
    unreadable <- basename(files[!readable])
    files <- files[readable]; objs <- objs[readable]
    done_ids <- as.integer(sub("^rep_([0-9]+)[.]rds$", "\\1", basename(files)))
    err_all <- as.integer(sub("^rep_([0-9]+)[.]error[.]rds$", "\\1", basename(efiles)))
    err_ids <- setdiff(err_all, done_ids)
    missing <- setdiff(seq_len(cfg$n_sim), c(done_ids, err_ids))

    rows <- bind_rows_fill(lapply(objs, function(x) x$rows))
    psd <- bind_rows_fill(lapply(objs, function(x) {
      p <- x$extras$ps_diag
      if (is.data.frame(p) && nrow(p)) cbind(Data_ID = x$meta$rep, p) else NULL
    }))
    boot <- lapply(objs, function(x) x$extras$boot_draws)
    names(boot) <- done_ids
    boot <- Filter(Negate(is.null), boot)

    # ---- provenance and settings consistency ------------------------------------
    meta_vals <- function(f) unique(vapply(objs, function(x) paste(format(x$meta[[f]]), collapse = ""), character(1)))
    warn <- character(0)
    if (length(unreadable)) {
      warn <- c(warn, sprintf("%d unreadable result file(s), move aside to recompute: %s", length(unreadable),
                              paste(head(unreadable, 5), collapse = ",")))
    }
    if (length(objs)) {
      if (any(meta_vals("reduced") == "TRUE")) warn <- c(warn, REDUCED_WARN)
      for (f in c("n_boot", "hal_unpenalize_A", "tmle_target_gwt", "dgp_md5")) {
        if (length(meta_vals(f)) > 1) warn <- c(warn, paste("mixed", f))
      }
      cm <- meta_vals("code_md5")
      if (length(cm) > 1) warn <- c(warn, sprintf("results from %d different code versions", length(cm)))
      pk <- unique(vapply(objs, function(x) paste(x$meta$session$packages, collapse = ";"), character(1)))
      if (length(pk) > 1) warn <- c(warn, sprintf("%d different package-version sets", length(pk)))
      stale <- vapply(objs, function(x) {
        cur <- fmd5(data_file(cfg, s, x$meta$rep))
        !is.null(x$meta$data_md5) && !is.na(cur) && !identical(cur, x$meta$data_md5)
      }, logical(1))
      if (any(stale)) warn <- c(warn, sprintf("%d replicate(s) analysed data that has since changed", sum(stale)))
    }
    if (length(warn)) problem <- TRUE

    nonfinite <- ""
    n_rowerr <- 0L
    rowerr_ids <- ""
    if (!is.null(rows)) {
      nonfin <- !is.finite(rows$Estimate) | !is.finite(rows$SE)
      if (any(nonfin)) {
        tb <- table(rows$Method[nonfin])
        nonfinite <- paste(sprintf("%s: %d", names(tb), as.integer(tb)), collapse = "; ")
      }
      # a failed row: non-finite Estimate/SE or a recorded Error (the rule in R/worker.R)
      bad <- nonfin
      if ("Error" %in% names(rows)) bad <- bad | !is.na(rows$Error)
      bad_ids <- sort(unique(rows$Data_ID[bad]))
      n_rowerr <- length(bad_ids)
      rowerr_ids <- paste(head(bad_ids, 10), collapse = ",")
    }
    # recorded failures that a resubmission skips (is_known_failure, R/worker.R)
    n_known <- 0L
    if (length(err_ids)) {
      cmd5 <- code_md5(cfg, m)
      n_known <- sum(vapply(err_ids, function(r) {
        is_known_failure(file.path(d, paste0(rep_tag(r), ".error.rds")), cmd5,
                         fmd5(data_file(cfg, s, r)), fmd5(truth_file(cfg, s, r)))
      }, logical(1)))
    }
    final <- !length(missing) && !length(err_ids) && n_rowerr == 0L && !length(setdiff(warn, REDUCED_WARN))
    reduced <- REDUCED_WARN %in% warn
    if (!is.null(rows)) {
      save_atomic(rows, file.path(comb_dir, sprintf("%s_%s.rds", m, s)))
      put_copy(rows, m, legacy_file_name(m, scen), final, reduced)
      if (!final && file.exists(copy_path(TRUE, m, legacy_file_name(m, scen)))) kept_final <- c(kept_final, paste(m, s))
    }
    if (!is.null(psd)) {
      save_atomic(psd, file.path(comb_dir, sprintf("%s_%s_psdiag.rds", m, s)))
      if (m == "cclasso") put_copy(psd, m, sprintf("cclasso_nhanes_%s_psdiag.rds", scen$legacy), final, reduced)
    }
    if (length(boot)) save_atomic(boot, file.path(comb_dir, sprintf("%s_%s_boot.rds", m, s)))
    # information only: replicates below the 90% bootstrap rule (NA: no bootstrap pipeline)
    below <- vapply(objs, function(x) {
      r <- x$rows[x$rows$CI.Type %in% "percentile-bootstrap", , drop = FALSE]
      if (!nrow(r)) return(NA)
      nb <- if (length(x$meta$n_boot) == 1) x$meta$n_boot else cfg$n_boot
      ns <- if ("N_Successful_Boots" %in% names(r)) r$N_Successful_Boots else NA
      any(is.na(ns) | ns < ceiling(round(0.9 * nb, 6)))
    }, logical(1))
    boot_low <- if (all(is.na(below))) NA_integer_ else sum(below, na.rm = TRUE)
    if (isTRUE(boot_low > 0)) n_boot_low <- n_boot_low + boot_low

    open_errs <- efiles[err_all %in% err_ids]
    errs <- if (length(open_errs)) {
      msgs <- vapply(open_errs, function(f) tryCatch(readRDS(f)$message, error = function(e) "?"), character(1))
      paste(head(unique(gsub("[0-9]+", "#", msgs)), 3), collapse = " | ")
    } else ""
    status[[paste(m, s)]] <- data.frame(method = m, scenario = s, expected = cfg$n_sim,
                                        done = length(done_ids), done_row_errors = n_rowerr,
                                        error = length(err_ids), missing = length(missing),
                                        first_missing = if (length(missing)) paste(head(missing, 10), collapse = ",") else "",
                                        nonfinite_rows = nonfinite, error_messages = errs,
                                        warnings = paste(warn, collapse = "; "), row_error_reps = rowerr_ids,
                                        boot_reps_below_90pct = boot_low, error_known = n_known,
                                        legacy_copy = if (is.null(rows)) "none" else if (final) "final" else "interim",
                                        stringsAsFactors = FALSE)
    if (expected && (length(missing) || length(err_ids))) {
      if (!length(missing) && n_known == length(err_ids)) det_problem <- TRUE else problem <- TRUE
    }
    if (n_rowerr > 0 && expected) row_problem <- TRUE
    log_msg(sprintf("%-8s %-9s done %4d (row errors %d)  error %3d%s  missing %4d%s%s", m, s, length(done_ids), n_rowerr,
                    length(err_ids), if (n_known) sprintf(" (known %d)", n_known) else "", length(missing),
                    if (isTRUE(boot_low > 0)) sprintf("  bootstrap <90%%: %d rep(s)", boot_low) else "",
                    if (length(warn)) paste0("  WARN: ", paste(warn, collapse = "; ")) else ""))
  }
}
# ---- inputs of every gated scenario: verify each file against the manifest ----
# (also reveals files deleted by the /scratch purge before a late task needs them)
if (!identical(unname(tools::md5sum(cfg$anchor_file)), cfg$anchor_md5)) {
  log_msg("INPUT PROBLEM: anchor file missing or changed: ", cfg$anchor_file); problem <- TRUE
}
for (s in scen_names) {
  if (!file.exists(file.path(cfg$dgp_dir, paste0("GATE_PASSED_", s)))) next
  mf <- tryCatch(readRDS(file.path(sim_dir(cfg, s), "manifest.rds")), error = function(e) NULL)
  if (is.null(mf) || !"data_md5" %in% names(mf)) { log_msg("INPUT PROBLEM: manifest missing for ", s); problem <- TRUE; next }
  bad <- mf$rep[vapply(seq_len(nrow(mf)), function(i) {
    !identical(fmd5(data_file(cfg, s, mf$rep[i])), mf$data_md5[i]) ||
      !identical(fmd5(truth_file(cfg, s, mf$rep[i])), mf$truth_md5[i])
  }, logical(1))]
  if (length(bad)) {
    log_msg(sprintf("INPUT PROBLEM: %s: %d replicate input file(s) missing or changed (first: %s). Regenerate them ",
                    s, length(bad), paste(head(bad, 10), collapse = ",")),
            "as a job (identical regeneration keeps the gate valid): ",
            "sbatch --account=<allocation> --job-name=oalr_regen --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=8G ",
            "--time=01:00:00 --output=results/logs/slurm/%x_%j.out --error=results/logs/slurm/%x_%j.err ",
            "--mail-user=<your-email> --mail-type=END,FAIL --wrap=\"cd $PWD && source slurm/config.sh && ",
            sprintf("source slurm/env.sh && Rscript scripts/02_generate.R %s <reps>\"", s))
    problem <- TRUE
  } else {
    log_msg(s, ": all ", nrow(mf), " replicate input files present and unchanged")
  }
}

if (n_expected == 0) {
  log_msg("no expected cell: no scenario has passed the gate and none was named"); problem <- TRUE
}

st <- bind_rows_fill(status)
if (!is.null(st)) {
  sf <- file.path(comb_dir, "collect_status.csv")
  if ((explicit_m || explicit_s) && file.exists(sf)) {
    old <- read.csv(sf, stringsAsFactors = FALSE)
    old <- old[!paste(old$method, old$scenario) %in% paste(st$method, st$scenario), , drop = FALSE]
    st <- bind_rows_fill(list(old, st))
  }
  write.csv(st, sf, row.names = FALSE)
  log_msg("status: ", sf)
}
if (n_boot_low > 0) {
  log_msg(n_boot_low, " replicate(s) below the 90% bootstrap rule (information only; ",
          "details: scripts/check_boot_quality.R, as a job after the final collect, see its header)")
}
lc <- vapply(status, function(x) x$legacy_copy, character(1))
log_msg("manuscript copies: ", sum(lc == "final"), " final cell(s) in results/legacy, ",
        sum(lc == "interim"), " in results/legacy_interim")
if (length(kept_final)) {
  log_msg("not final now, results/legacy copy from an earlier final collect left in place: ",
          paste(kept_final, collapse = ", "))
}

# the verdict for 05_summarize.R, then the exit status
finish <- function(code, verdict) {
  tmp <- tempfile(".collect_result.txt.", tmpdir = comb_dir)   # unique: two collects never share it
  writeLines(c(paste0("exit=", code), paste0("verdict=", verdict),
               paste0("methods=", paste(methods, collapse = ",")),
               paste0("scenarios=", paste(exp_scen, collapse = ",")),
               paste0("n_sim=", cfg$n_sim), paste0("time=", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"))), tmp)
  if (!file.rename(tmp, result_file)) stop("could not move ", tmp, " to ", result_file)
  quit(status = code)
}
if (problem) {
  log_msg("some expected cells are incomplete or carry warnings; see collect_status.csv")
  finish(1L, "INCOMPLETE")
}
if (det_problem) {
  log_msg("nothing left to run: every expected replicate is saved or a recorded deterministic failure that a ",
          "resubmission skips (error_known in collect_status.csv; read the rep_NNNN.error.rds files). ",
          "OALR_RETRY_FAILED=1 or retry_reps.sh <method> <scenario> errors retries them")
  finish(5L, "DETERMINISTIC_FAILURES")
}
if (row_problem) {
  log_msg("all expected replicates present, but some pipeline rows failed (kept, not retried); ",
          "see done_row_errors and row_error_reps in collect_status.csv")
  finish(4L, "FAILED_ROWS")
}
log_msg("COMPLETE: every expected cell has all its replicates, consistent provenance and no failed rows")
finish(0L, "COMPLETE")
