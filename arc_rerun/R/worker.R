# =============================================================================
# worker.R -- run ONE replicate of one method and save it. Called by
# scripts/run_method.R inside a parallel R session. This file decides what
# goes into each result (seed placement, truth columns, row-problem flags), so
# it is part of code_md5.
# =============================================================================

# Errors that come from the environment (packages, files, disk, memory), not
# from the data and code: they are never treated as deterministic "known
# failures". "could not write", "could not move" and "checkpoint write failed"
# are the save errors of save_atomic and boot_loop (R/utils.R). The memory
# messages cover R ("cannot allocate vector", "cannot allocate memory block",
# "vector memory exhausted", "vector memory limit of ... reached", R_Calloc),
# C++ (std::bad_alloc, e.g. glmnet, hal9001) and CHOLMOD ("out of memory").
ENV_FAILURE_PATTERN <- paste(c("there is no package called", "package or namespace load failed",
                               "lazy-load database", "cannot open compressed file", "cannot open the connection",
                               "unable to load shared object", "cannot allocate vector", "error reading from connection",
                               "No such file or directory", "unable to open file",
                               "could not write", "could not move", "checkpoint write failed",
                               "error writing to connection", "No space left on device", "Disk quota exceeded",
                               "cannot allocate memory", "could not allocate memory", "memory exhausted",
                               "memory limit of", "bad_alloc", "out of memory",
                               "DGP not built"), collapse = "|")

worker_run <- function(r, method, scen_name, root, true_rd, cmd5) {
  if (!exists(".oalr_loaded", envir = globalenv(), inherits = FALSE)) {
    setwd(root)
    sys.source(file.path("R", "setup.R"), envir = globalenv())
    assign(".oalr_loaded", TRUE, envir = globalenv())
  }
  cfg <- get("CFG", envir = globalenv())
  cfg$code_md5 <- cmd5
  scen <- get_scenario(cfg, scen_name)
  out_dir <- raw_dir(cfg, method, scen_name)
  out_file <- file.path(out_dir, paste0(rep_tag(r), ".rds"))
  err_file <- file.path(out_dir, paste0(rep_tag(r), ".error.rds"))
  warn_file <- file.path(out_dir, paste0(rep_tag(r), ".warn.rds"))
  ckpt_prefix <- file.path(out_dir, "checkpoints", rep_tag(r))
  progress <- file.path(cfg$results_dir, "logs", paste0("progress_", method, "_", scen_name, ".log"))
  note <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " ", method, "/", scen_name, " ",
                            Sys.info()[["nodename"]], " pid=", Sys.getpid(), " ", rep_tag(r), " ", ..., "\n",
                            sep = "", file = progress, append = TRUE)
  options(oalr.note = function(msg) note(msg))
  if (file.exists(out_file)) return(list(rep = r, status = "skipped"))
  note("start")
  t0 <- proc.time()
  dmd5 <- file_md5(data_file(cfg, scen_name, r))
  tmd5 <- file_md5(truth_file(cfg, scen_name, r))
  saving <- FALSE; saved <- FALSE; row_msgs <- ""
  tryCatch({
    sim_data <- readRDS(data_file(cfg, scen_name, r))
    if (nrow(sim_data) != cfg$replicate_size) stop("replicate has ", nrow(sim_data), " rows")
    truth <- readRDS(truth_file(cfg, scen_name, r))
    prep <- prepare_replicate(sim_data, cfg)
    seed <- rep_seed(cfg$analysis_seed, scen$id, r)
    set_rep_seed(seed)
    fun <- get(paste0("method_", method), envir = globalenv())
    out <- fun(sim_data, prep, cfg, ckpt_prefix = ckpt_prefix)
    rows <- out$rows
    rows$Data_ID <- as.integer(r)
    rows$Scenario <- scen_name
    rows$True_RD <- true_rd
    rows$SATE_RD <- mean(truth$pY1 - truth$pY0)
    rows <- rows[, c("Data_ID", "Scenario", setdiff(names(rows), c("Data_ID", "Scenario")))]
    # Row-level problems (a pipeline returned NA, or recorded an error) are kept
    # but flagged, so they cannot pass unnoticed into the summary.
    bad <- !is.finite(rows$Estimate) | !is.finite(rows$SE)
    if ("Error" %in% names(rows)) bad <- bad | !is.na(rows$Error)
    row_msgs <- if (any(bad)) {
      paste0(rows$Method[bad], ": ",
             if ("Error" %in% names(rows)) ifelse(is.na(rows$Error[bad]), "non-finite estimate/SE", rows$Error[bad])
             else "non-finite estimate/SE", collapse = " | ")
    } else ""
    obj <- list(rows = rows, extras = out$extras,
                meta = list(method = method, scenario = scen_name, rep = as.integer(r),
                            analysis_seed = seed, elapsed_sec = elapsed_since(t0),
                            reduced = oalr_is_reduced(), n_boot = cfg$n_boot,
                            hal_unpenalize_A = cfg$hal_unpenalize_A,
                            tmle_target_gwt = cfg$tmle_target_gwt,
                            code_md5 = cmd5, data_md5 = dmd5, truth_md5 = tmd5,
                            dgp_md5 = dgp_content_md5(read_dgp(cfg, scen_name)),
                            row_problems = row_msgs,
                            session = session_stamp()))
    # Done means out_file exists, and save_atomic puts it there only once a
    # readable copy is written. A failed save is an environment failure, so a
    # resubmission retries it from the checkpoints (deleted only after the save).
    saving <- TRUE
    save_atomic(obj, out_file)
    saving <- FALSE; saved <- TRUE
    # checkpoints, and temporary ".rep_NNNN..." files left by a save that was killed midway
    unlink(c(list.files(dirname(ckpt_prefix), pattern = paste0("^[.]?", rep_tag(r), "_"), all.files = TRUE, full.names = TRUE),
             list.files(out_dir, pattern = paste0("^[.]", rep_tag(r), "[.]"), all.files = TRUE, full.names = TRUE)))
    if (file.exists(err_file)) unlink(err_file)
    if (nzchar(row_msgs)) {
      save_atomic(list(rep = r, message = row_msgs, code_md5 = cmd5), warn_file)
      note("ROW-ERROR ", row_msgs)
    } else if (file.exists(warn_file)) unlink(warn_file)
    note("done ", round(elapsed_since(t0)), "s")
    list(rep = r, status = if (nzchar(row_msgs)) "done-row-errors" else "done", sec = elapsed_since(t0),
         message = if (nzchar(row_msgs)) row_msgs else NULL)
  }, error = function(e) {
    msg <- conditionMessage(e)
    if (saved) {
      # The result file is saved, so the replicate is done: only a step after the
      # save failed (the .warn.rds marker or a progress note). No error is recorded.
      try(note("WARNING result saved, but a step after the save failed: ", msg,
               if (nzchar(row_msgs)) paste0(" (rows with problems: ", row_msgs, ")")), silent = TRUE)
      return(list(rep = r, status = if (nzchar(row_msgs)) "done-row-errors" else "done", sec = elapsed_since(t0),
                  message = paste0(if (nzchar(row_msgs)) paste0(row_msgs, "; ") else "", "after the save: ", msg)))
    }
    env_failure <- saving || grepl(ENV_FAILURE_PATTERN, msg, ignore.case = TRUE)
    try(save_atomic(list(rep = r, method = method, scenario = scen_name, message = msg,
                         call = paste(deparse(conditionCall(e)), collapse = " "),
                         elapsed_sec = elapsed_since(t0), code_md5 = cmd5, data_md5 = dmd5, truth_md5 = tmd5,
                         env_failure = env_failure, worker_failure = FALSE, session = session_stamp()),
                    err_file), silent = TRUE)
    try(note("ERROR ", msg, if (saving) " [result NOT saved; a resubmission retries it from its checkpoints]"), silent = TRUE)
    list(rep = r, status = "error", message = msg, sec = elapsed_since(t0))
  })
}

# A recorded failure is "known" (skipped on resubmission) only when it came
# from the data and code -- same code, same data and truth files, not an
# environment or worker failure, and not marked systematic by an abort.
is_known_failure <- function(err_file, cmd5, dmd5, tmd5) {
  if (nzchar(Sys.getenv("OALR_RETRY_FAILED")) || !file.exists(err_file)) return(FALSE)
  e <- tryCatch(readRDS(err_file), error = function(e) NULL)
  if (is.null(e) || isTRUE(e$worker_failure) || isTRUE(e$env_failure) || isTRUE(e$systematic)) return(FALSE)
  if (is.null(e$data_md5) || is.null(e$truth_md5) || is.na(e$data_md5) || is.na(e$truth_md5)) return(FALSE)
  identical(e$code_md5, cmd5) && identical(e$data_md5, dmd5) && identical(e$truth_md5, tmd5)
}
