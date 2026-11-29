# =============================================================================
# runner.R -- job-control helpers used only by scripts/run_method.R: replicate
# claims (locks). Nothing here can change an estimate, so this file is NOT part
# of code_md5: fixing it mid-campaign does not invalidate bootstrap checkpoints.
#
# A replicate is claimed (an atomic mkdir of rep_NNNN.lock, with the owner's
# Slurm task, host and pid inside) before it starts, and released when it ends.
# A task that finds a live claim skips the replicate. A claim is stale, and is
# taken over, when:
#   - its Slurm job has left the queue (squeue), or it carries THIS task's own
#     job id (a requeued task finding the locks of its previous incarnation);
#   - outside Slurm: its process is gone (same host), or it is older than
#     5 days (another host, which cannot be checked);
#   - its owner file is missing or incomplete and the lock is over 10 minutes old.
# A takeover renames the stale lock first, but does not recheck the owner it
# judged dead, so two tasks starting within about one squeue call of each other
# can both take over the same stale claim. Overlapping submissions can then
# compute a replicate twice: the later copy overwrites the saved file (written
# atomically, estimates seed-identical, but with its own runtime and resume
# fields) and the two share its bootstrap checkpoint. Hence the operating rule
# (README.md, "Resubmitting"): recovery submissions must not overlap.
# =============================================================================

lock_path <- function(out_dir, r) file.path(out_dir, paste0(rep_tag(r), ".lock"))

lock_owner_me <- function() {
  a <- Sys.getenv("SLURM_ARRAY_JOB_ID"); t <- Sys.getenv("SLURM_ARRAY_TASK_ID")
  job <- if (nzchar(a) && nzchar(t)) paste0(a, "_", t) else Sys.getenv("SLURM_JOB_ID")
  c(job = job, host = Sys.info()[["nodename"]], pid = as.character(Sys.getpid()),
    time = format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
}

read_lock_owner <- function(ld) {
  f <- file.path(ld, "owner")
  if (!file.exists(f)) return(NULL)
  x <- tryCatch(readLines(f, warn = FALSE), error = function(e) character(0))
  kv <- strsplit(x, "=", fixed = TRUE)
  v <- vapply(kv, function(p) if (length(p) >= 2) paste(p[-1], collapse = "=") else "", "")
  names(v) <- vapply(kv, function(p) if (length(p)) p[1] else "", "")
  if (!all(c("job", "host", "pid") %in% names(v))) return(NULL)   # incomplete
  v
}

pid_alive <- function(pid) {
  pid <- suppressWarnings(as.integer(pid))
  if (is.na(pid)) return(FALSE)
  if (.Platform$OS.type == "unix") return(isTRUE(tools::pskill(pid, 0L)))
  out <- suppressWarnings(tryCatch(system2("tasklist", c("/FI", shQuote(paste("PID eq", pid)), "/NH"),
                                           stdout = TRUE, stderr = FALSE), error = function(e) character(0)))
  any(grepl(paste0("\\s", pid, "\\s"), out))
}

# "alive", "dead" or "unknown-host" (job-less claim made on another machine)
lock_owner_state <- function(owner, ld) {
  if (nzchar(owner[["job"]])) {
    if (!nzchar(Sys.which("squeue"))) return("alive")      # cannot tell: assume alive
    out <- suppressWarnings(tryCatch(system2("squeue", c("-h", "-j", owner[["job"]], "-o", "%T"),
                                             stdout = TRUE, stderr = TRUE), error = function(e) NULL))
    if (is.null(out)) return("alive")
    st <- attr(out, "status")
    if (!is.null(st) && st != 0) return(if (any(grepl("Invalid job id", out, ignore.case = TRUE))) "dead" else "alive")
    live <- c("RUNNING", "PENDING", "CONFIGURING", "COMPLETING", "SUSPENDED", "REQUEUED",
              "RESIZING", "REQUEUE_HOLD", "REQUEUE_FED", "STAGE_OUT", "SIGNALING")
    return(if (any(trimws(out) %in% live)) "alive" else "dead")
  }
  if (identical(owner[["host"]], Sys.info()[["nodename"]])) return(if (pid_alive(owner[["pid"]])) "alive" else "dead")
  age_days <- as.numeric(difftime(Sys.time(), file.info(file.path(ld, "owner"))$mtime, units = "days"))
  if (!is.na(age_days) && age_days > 5) "dead" else "unknown-host"
}

# TRUE if this process now owns the claim; otherwise a character reason.
claim_replicate <- function(out_dir, r) {
  ld <- lock_path(out_dir, r)
  me <- lock_owner_me()
  write_owner <- function() {
    tmp <- file.path(ld, paste0("owner.tmp.", Sys.getpid()))
    writeLines(paste0(names(me), "=", me), tmp)
    file.rename(tmp, file.path(ld, "owner"))
  }
  if (dir.create(ld, showWarnings = FALSE)) { write_owner(); return(TRUE) }
  owner <- read_lock_owner(ld)
  if (is.null(owner)) {
    age <- as.numeric(difftime(Sys.time(), file.info(ld)$mtime, units = "mins"))
    if (is.na(age) || age < 10) return("being claimed by another task right now")
  } else if (nzchar(me[["job"]]) && identical(unname(owner[["job"]]), unname(me[["job"]]))) {
    log_msg("  ", rep_tag(r), ": taking over a lock left by a previous run of this same task (requeue)")
  } else {
    state <- lock_owner_state(owner, ld)
    if (state == "alive") return("claimed by another task that is still queued or running")
    if (state == "unknown-host") {
      return(sprintf("locked by a non-Slurm process on %s (pid %s); delete %s if it is not running",
                     owner[["host"]], owner[["pid"]], ld))
    }
  }
  # take over: rename first (narrows the race described in the header; does not close it)
  stale <- paste0(ld, ".stale.", Sys.getpid(), ".", gsub("[^0-9]", "", format(Sys.time(), "%H%M%OS3")))
  if (!isTRUE(file.rename(ld, stale))) return("being taken over by another task")
  unlink(stale, recursive = TRUE)
  if (dir.create(ld, showWarnings = FALSE)) { write_owner(); return(TRUE) }
  "being taken over by another task"
}

# Remove the claim only if this process still owns it.
release_replicate <- function(out_dir, r) {
  ld <- lock_path(out_dir, r)
  owner <- read_lock_owner(ld)
  me <- lock_owner_me()
  if (is.null(owner) || (identical(unname(owner[["pid"]]), unname(me[["pid"]])) &&
                         identical(unname(owner[["host"]]), unname(me[["host"]])))) {
    unlink(ld, recursive = TRUE)
  }
}
