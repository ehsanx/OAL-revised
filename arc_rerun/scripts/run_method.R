# =============================================================================
# run_method.R -- run one pipeline family on a set of replicates of one scenario.
#
#   Rscript scripts/run_method.R <method> <scenario> <reps> [workers]
#
#   method    crude | lasso | cclasso | oal | glider | hal
#   scenario  higher | lowerExp | lowerOut | nonnull
#   reps      "1-31", "5,9,12", "all", or "array:<chunk>" to take chunk number
#             $SLURM_ARRAY_TASK_ID of size <chunk> (task 1 -> reps 1..chunk)
#   workers   parallel R workers (default: SLURM_CPUS_PER_TASK - 1, at least 1)
#
# Each replicate is run by worker_run() (R/worker.R) and written to
# results/raw/<method>/<scenario>/rep_NNNN.rds as soon as it finishes, with the
# code and data checksums it was computed from. Skipped when a task starts:
#   - replicates with a result file (finished);
#   - replicates claimed by another task that is still queued or running
#     (rep_NNNN.lock, see R/runner.R). This is not a full guard: overlapping
#     submissions can still compute a replicate twice (R/runner.R), so recovery
#     submissions must not overlap (README.md, "Resubmitting");
#   - replicates that already failed DETERMINISTICALLY with the same code, data
#     and truth files (rep_NNNN.error.rds); set OALR_RETRY_FAILED=1 to retry.
#     Environment failures (missing packages or files, out of memory), crashed
#     workers and failures in an aborted first wave are always retried.
# Exit status: 0 all done; 1 some replicate failed or was skipped as a known
# failure; 2 aborted early because the failures look systematic; 3 stopped
# early because the file system is failing (3 replicates in a row could not
# save their result or checkpoints). Both 2 and 3 are retried by a
# resubmission once the cause is fixed.
# =============================================================================

source("R/setup.R")
cfg <- CFG
oalr_guard_reduced(cfg)
`%||%` <- function(a, b) if (is.null(a)) b else a

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("usage: Rscript scripts/run_method.R <method> <scenario> <reps> [workers]", call. = FALSE)
}
method <- args[1]; scen_name <- args[2]; reps_arg <- args[3]
if (!method %in% cfg$methods) stop("unknown method '", method, "'")
scen <- get_scenario(cfg, scen_name)

if (reps_arg == "all") {
  reps <- seq_len(cfg$n_sim)
} else if (startsWith(reps_arg, "array:")) {
  chunk <- as.integer(sub("array:", "", reps_arg))
  task <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", NA))
  if (is.na(chunk) || chunk < 1 || is.na(task) || task < 1) stop("array:<chunk> needs SLURM_ARRAY_TASK_ID >= 1")
  first <- (task - 1L) * chunk + 1L
  if (first > cfg$n_sim) { log_msg("array task ", task, " is beyond n_sim; nothing to do"); quit(status = 0) }
  reps <- seq.int(first, min(task * chunk, cfg$n_sim))
} else {
  reps <- parse_reps(reps_arg)
}
if (any(reps < 1 | reps > cfg$n_sim)) stop("replicates must lie in 1..", cfg$n_sim)

workers <- if (length(args) >= 4) as.integer(args[4]) else {
  cpus <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "2"))
  max(1L, cpus - 1L)
}

# ---- the data gate --------------------------------------------------------------
# The flag holds the content checksum of the DGP and the checksum of the
# replicate manifest that passed.
gate_flag <- file.path(cfg$dgp_dir, paste0("GATE_PASSED_", scen_name))
gate <- if (file.exists(gate_flag)) tryCatch(readLines(gate_flag, warn = FALSE), error = function(e) character(0)) else character(0)
gate_kv <- setNames(sub("^[^=]*=", "", gate), sub("=.*$", "", gate))
if (!length(gate)) {
  stop("The data gate has not passed for scenario '", scen_name, "'. Run scripts/03_check_dgp.R ",
       "and read data/dgp/dgp_check_report.txt.", call. = FALSE)
}
dgp <- read_dgp(cfg, scen_name)
if (!identical(unname(gate_kv["dgp_md5"]), dgp_content_md5(dgp)) ||
    !identical(unname(gate_kv["manifest_md5"]), file_md5(file.path(sim_dir(cfg, scen_name), "manifest.rds")))) {
  stop("The DGP or the replicate data for '", scen_name, "' changed after the gate passed. ",
       "Re-run scripts/03_check_dgp.R ", scen_name, ".", call. = FALSE)
}
if (dgp$replicate_size != cfg$replicate_size) {
  stop("DGP was built for n = ", dgp$replicate_size, " but config says ", cfg$replicate_size)
}

out_dir <- raw_dir(cfg, method, scen_name)
dir.create(file.path(out_dir, "checkpoints"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(cfg$results_dir, "logs"), recursive = TRUE, showWarnings = FALSE)
progress_log <- file.path(cfg$results_dir, "logs", paste0("progress_", method, "_", scen_name, ".log"))
cmd5 <- code_md5(cfg, method)

done_file <- function(r) file.path(out_dir, paste0(rep_tag(r), ".rds"))
err_file <- function(r) file.path(out_dir, paste0(rep_tag(r), ".error.rds"))
known_failure <- function(r) {
  is_known_failure(err_file(r), cmd5, file_md5(data_file(cfg, scen_name, r)), file_md5(truth_file(cfg, scen_name, r)))
}

pending <- reps[!file.exists(vapply(reps, done_file, character(1)))]
failed_before <- pending[vapply(pending, known_failure, logical(1))]
todo <- setdiff(pending, failed_before)
log_msg("method=", method, " scenario=", scen_name, " reps=", min(reps), "-", max(reps),
        " (", length(reps), "), already done=", length(reps) - length(pending),
        ", known failures skipped=", length(failed_before),
        ", to run=", length(todo), ", workers=", workers, ", code ", substr(cmd5, 1, 8),
        if (oalr_is_reduced()) "  [REDUCED SMOKE-TEST SETTINGS]" else "")
if (length(failed_before)) {
  log_msg("skipping replicates that failed before with this code and data: ",
          paste(failed_before, collapse = ","), " (set OALR_RETRY_FAILED=1 to retry)")
}
if (!length(todo)) quit(status = if (length(failed_before)) 1 else 0)

# ---------------------------------------------------------------------------
suppressPackageStartupMessages({ library(future) })
n_slots <- if (workers > 1L) min(workers, length(todo)) else 1L
if (n_slots > 1L) plan(multisession, workers = n_slots) else plan(sequential)

root <- cfg$root
true_rd <- dgp$truth$RD
task_t0 <- proc.time()
queue <- todo
running <- list()
results <- list()
n_locked <- 0L
# Abort only on a clearly SYSTEMATIC failure: nothing has succeeded, at least
# half of the first wave (and at least 3) failed, all with one message once
# digits are removed, all within the first hour. The recorded failures are
# then marked systematic, so a resubmission after the fix retries them.
abort_threshold <- max(3L, as.integer(ceiling(n_slots / 2)))
# File-system failures stop the task: once 3 replicates in a row (in finishing
# order) fail to save their result or checkpoints, no new replicate starts; the
# running ones end on their own, and the task exits 3. These are environment
# failures, so a resubmission after the fix retries them and runs the rest.
FS_FAILURE <- "could not write|could not move|checkpoint write failed|No space left on device|Disk quota exceeded"
fs_run <- 0L
fs_stop <- FALSE
n_not_started <- 0L

launch <- function(r) {
  future(worker_run(r, method, scen_name, root, true_rd, cmd5),
         globals = list(worker_run = worker_run, r = r, method = method,
                        scen_name = scen_name, root = root, true_rd = true_rd, cmd5 = cmd5),
         packages = character(0), seed = TRUE, stdout = TRUE, conditions = character(0))
}
finish <- function(k, v) {
  release_replicate(out_dir, as.integer(k))
  results[[k]] <<- v
  if (identical(v$status, "error") && grepl(FS_FAILURE, v$message %||% "", ignore.case = TRUE)) {
    fs_run <<- fs_run + 1L
  } else if (v$status %in% c("done", "done-row-errors")) fs_run <<- 0L
  log_msg(rep_tag(v$rep), " ", v$status,
          if (!is.null(v$sec)) paste0(" (", round(v$sec), "s)") else "",
          if (!is.null(v$message)) paste0(": ", v$message) else "")
}

while (length(queue) || length(running)) {
  while (length(running) < n_slots && length(queue)) {
    r <- queue[1]; queue <- queue[-1]
    if (file.exists(done_file(r))) next
    claim <- tryCatch(claim_replicate(out_dir, r), error = function(e) paste("lock check failed:", conditionMessage(e)))
    if (!isTRUE(claim)) {
      n_locked <- n_locked + 1L
      log_msg(rep_tag(r), " skipped: ", claim)
      next
    }
    running[[as.character(r)]] <- launch(r)
  }
  finished <- names(running)[vapply(running, resolved, logical(1))]
  for (k in finished) {
    v <- tryCatch(value(running[[k]]), error = function(e) {
      # The worker process itself died (killed, out of memory, ...): record it
      # so collect reports an error, and let a resubmission retry it.
      msg <- paste("worker failure:", conditionMessage(e))
      try(save_atomic(list(rep = as.integer(k), method = method, scenario = scen_name, message = msg,
                           code_md5 = cmd5, worker_failure = TRUE, session = session_stamp()),
                      err_file(as.integer(k))), silent = TRUE)
      try(cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " ", method, "/", scen_name, " ", rep_tag(as.integer(k)),
              " WORKER-FAILURE ", msg, "\n", sep = "", file = progress_log, append = TRUE), silent = TRUE)
      list(rep = as.integer(k), status = "error", message = msg)
    })
    running[[k]] <- NULL
    finish(k, v)
  }
  st <- vapply(results, function(x) x$status, character(1))
  if (length(st) >= abort_threshold && all(st == "error") && elapsed_since(task_t0) < 3600) {
    norm <- function(m) gsub("[0-9]+", "#", m %||% "")
    msgs <- unique(vapply(results, function(x) norm(x$message), character(1)))
    if (length(msgs) == 1L) {
      # mark every recorded failure with this message as systematic (retry later)
      for (f in list.files(out_dir, pattern = "[.]error[.]rds$", full.names = TRUE)) {
        e <- tryCatch(readRDS(f), error = function(e) NULL)
        if (!is.null(e) && identical(norm(e$message), msgs)) { e$systematic <- TRUE; try(save_atomic(e, f), silent = TRUE) }
      }
      log_msg("ABORT: the first ", length(st), " replicates all failed with the same error within ",
              "minutes; this looks systematic: ", msgs, ". Fix the cause, then resubmit with ",
              "STAGES=\"methods collect\" bash slurm/submit_all.sh (these replicates will be retried).")
      for (k in names(running)) release_replicate(out_dir, as.integer(k))
      quit(status = 2)
    }
  }
  if (fs_run >= 3L && !fs_stop) {
    fs_stop <- TRUE
    n_not_started <- length(queue)
    queue <- integer(0)
    msg <- paste0("FILE-SYSTEM-STOP ", fs_run, " replicates in a row could not save their result or checkpoints; ",
                  n_not_started, " replicate(s) not started, ", length(running), " still running end on their own. ",
                  "Fix the quota or disk, then resubmit with STAGES=\"methods collect\" (all of them are retried).")
    log_msg(msg)
    try(cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " ", method, "/", scen_name, " ", msg, "\n", sep = "",
            file = progress_log, append = TRUE), silent = TRUE)
  }
  if (!length(finished)) Sys.sleep(if (n_slots > 1L) 10 else 0)
}

st <- vapply(results, function(x) x$status, character(1))
log_msg("finished: done=", sum(st == "done"), " done-with-row-errors=", sum(st == "done-row-errors"),
        " error=", sum(st == "error"), " skipped=", sum(st == "skipped"),
        " locked-or-claimed-elsewhere=", n_locked, " known-failures-skipped=", length(failed_before),
        if (fs_stop) paste0(" not-started (file system failing)=", n_not_started) else "")
quit(status = if (fs_stop) 3 else if (any(st == "error") || length(failed_before)) 1 else 0)
