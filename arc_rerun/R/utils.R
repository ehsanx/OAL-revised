# =============================================================================
# utils.R -- small helpers shared by all scripts.
# =============================================================================

log_msg <- function(...) {
  cat(format(Sys.time(), "[%Y-%m-%d %H:%M:%S] "), ..., "\n", sep = "")
  flush.console()
}

# Write an object so that a reader never sees a half-written file: write to a
# temporary file in the same directory, check that it reads back, then rename
# it over the target. On failure the target is left as it was, the temporary
# file is removed, and the error starts "could not write" or "could not move"
# (both in ENV_FAILURE_PATTERN, R/worker.R, so a failed save is retried).
save_atomic <- function(object, file) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(pattern = paste0(".", basename(file), "."), tmpdir = dirname(file))
  on.exit(unlink(tmp))
  # the OS reason (e.g. 'Disk quota exceeded') arrives as a warning; the random
  # temp name is masked so equal failures give equal messages (run_method.R abort)
  why <- character(0)
  keep_why <- function(w) why <<- c(why, gsub(basename(tmp), "<temp>", conditionMessage(w), fixed = TRUE))
  err <- withCallingHandlers(tryCatch({
    saveRDS(object, tmp)
    readRDS(tmp)          # a short write that saveRDS did not report fails here
    NULL
  }, error = conditionMessage), warning = keep_why)
  if (!is.null(err)) stop("could not write ", file, ": ", paste(c(err, why), collapse = "; "))
  if (!withCallingHandlers(file.rename(tmp, file), warning = keep_why)) {
    stop("could not move the written copy to ", file, if (length(why)) paste0(": ", paste(why, collapse = "; ")))
  }
  invisible(file)
}

# "1-5,9,12-13" -> c(1,2,3,4,5,9,12,13)
parse_reps <- function(x) {
  if (is.numeric(x)) return(as.integer(x))
  parts <- strsplit(gsub("\\s", "", x), ",")[[1]]
  out <- unlist(lapply(parts, function(p) {
    if (grepl("-", p)) {
      ab <- as.integer(strsplit(p, "-")[[1]])
      if (length(ab) != 2 || anyNA(ab) || ab[1] > ab[2]) stop("bad replicate range: ", p)
      seq.int(ab[1], ab[2])
    } else {
      v <- as.integer(p)
      if (is.na(v)) stop("bad replicate id: ", p)
      v
    }
  }))
  sort(unique(out))
}

rep_tag <- function(r) sprintf("rep_%04d", as.integer(r))

# Deterministic per-scenario, per-replicate seeds. The same replicate always
# gets the same seed, whatever the chunking, worker count or resubmission.
rep_seed <- function(base, scenario_id, r) {
  as.integer(base) + 100000L * as.integer(scenario_id) + as.integer(r)
}

set_rep_seed <- function(seed) {
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
}

get_scenario <- function(cfg, name) {
  s <- cfg$scenarios[[name]]
  if (is.null(s)) stop("unknown scenario '", name, "'. Valid: ",
                       paste(names(cfg$scenarios), collapse = ", "))
  s$name <- name
  s
}

# --- propensity-score helpers (verbatim from the 2025 scripts) ---------------

ps_trunc <- function(score) {
  n <- length(score)
  lower_limit <- 5 / (sqrt(n) * log(n))
  upper_limit <- 1 - lower_limit
  score[score < lower_limit] <- lower_limit
  score[score > upper_limit] <- upper_limit
  return(score)
}

# Overlap diagnostics, as written by the 2025 cclasso runners (*_psdiag.rds),
# now recorded for every pipeline that forms a propensity score.
ps_summary <- function(score, A) {
  score <- as.numeric(score)
  n <- length(score)
  lower_limit <- 5 / (sqrt(n) * log(n))
  upper_limit <- 1 - lower_limit
  qs <- as.numeric(quantile(score, c(0, .01, .05, .50, .95, .99, 1)))
  data.frame(
    min = qs[1], p01 = qs[2], p05 = qs[3], median = qs[4],
    p95 = qs[5], p99 = qs[6], max = qs[7],
    min_among_treated = min(score[A == 1]),
    max_among_control = max(score[A == 0]),
    frac_at_lower = mean(score <= lower_limit + 1e-12),
    frac_at_upper = mean(score >= upper_limit - 1e-12),
    max_weight = max(ifelse(A == 1, 1 / score, 1 / (1 - score))),
    ess_treated = ess(1 / score[A == 1]),
    ess_control = ess(1 / (1 - score[A == 0]))
  )
}

# Kish effective sample size of a set of weights.
ess <- function(w) if (length(w)) sum(w)^2 / sum(w^2) else NA_real_

# Compact storage of a probability vector for later re-analysis.
store_prob <- function(p) round(as.numeric(p), 8)

# --- result rows --------------------------------------------------------------
#
# Every pipeline returns rows with the same core columns:
#   Method, Method_ID       legacy label (as in the 2025 result files) and a stable id
#   Estimate, SE            point estimate and its standard error
#   CI.Lower, CI.Upper      the pipeline's OWN interval (the one its method intends):
#                           percentile bootstrap for OAL, GLiDeR and HAL G-comp;
#                           influence-curve Wald for the TMLE pipelines; sandwich
#                           Wald for the IPTW pipelines; unpooled Wald for crude
#   CI.Type                 which of the above
#   Wald.Lower, Wald.Upper  Estimate -/+ qnorm(0.975) * SE for every pipeline
#   Computation_Time_sec    elapsed seconds for the pipeline (see each method)
# Coverage can come from each method's intended interval or from the Wald one;
# both are stored so either can be reported without re-running anything.

result_row <- function(method, method_id, estimate, se, ci_lower, ci_upper, ci_type,
                       time_sec, ...) {
  z <- stats::qnorm(0.975)
  estimate <- as.numeric(estimate)
  se <- as.numeric(se)
  base <- data.frame(
    Method = method, Method_ID = method_id,
    Estimate = estimate, SE = se,
    CI.Lower = as.numeric(ci_lower), CI.Upper = as.numeric(ci_upper), CI.Type = ci_type,
    Wald.Lower = estimate - z * se, Wald.Upper = estimate + z * se,
    Computation_Time_sec = as.numeric(time_sec),
    stringsAsFactors = FALSE
  )
  extra <- list(...)
  if (length(extra)) {
    extra <- lapply(extra, function(v) if (length(v) == 0 || is.null(v)) NA else v[1])
    base <- cbind(base, as.data.frame(extra, stringsAsFactors = FALSE))
  }
  rownames(base) <- NULL
  base
}

# rbind data frames whose columns differ, filling missing columns with NA.
bind_rows_fill <- function(dfs) {
  dfs <- Filter(function(d) is.data.frame(d) && nrow(d) > 0, dfs)
  if (!length(dfs)) return(NULL)
  cols <- unique(unlist(lapply(dfs, names)))
  dfs <- lapply(dfs, function(d) {
    miss <- setdiff(cols, names(d))
    for (m in miss) d[[m]] <- NA
    d[, cols, drop = FALSE]
  })
  out <- do.call(rbind, dfs)
  rownames(out) <- NULL
  out
}

pct_ci <- function(draws) {
  draws <- draws[!is.na(draws)]
  if (length(draws) < 2) return(c(NA_real_, NA_real_))
  unname(stats::quantile(draws, c(0.025, 0.975)))
}

# --- bootstrap loop with checkpointing ------------------------------------------
#
# Equivalent to replicate(n_boot, stat_fun()) -- the 2025 scripts used
# replicate() -- and consumes the random-number stream in the same order. In
# addition it saves (draws so far, RNG state) every `every` draws, so a
# replicate interrupted by a wall-time limit or node failure resumes where it
# stopped and produces exactly the draws an uninterrupted run would have.
# `fingerprint` (which includes the code checksum) guards against resuming
# from a checkpoint of a different fit or of older code.
# The returned vector carries two attributes:
#   elapsed_total  bootstrap seconds INCLUDING time spent before a resume
#   resumed_from   the draw it resumed at (NA if it ran uninterrupted)
# `state`, if given, is an environment (e.g. error counters) that is saved in
# each checkpoint and restored on resume, so diagnostics survive interruption.
# A failed checkpoint write does not stop the draws: the last good checkpoint
# stays as it was, and a warning goes to the log and the progress note. After
# 3 failed writes in a row it stops with "checkpoint write failed 3 times in a
# row", an environment failure (R/worker.R) that a resubmission retries from
# the last good checkpoint. The final draw never stops it: the draws are then
# complete, and the caller's save of the result decides.
boot_loop <- function(n_boot, stat_fun, ckpt_file = NULL, every = 10L, fingerprint = NULL, state = NULL) {
  draws <- rep(NA_real_, n_boot)
  start <- 1L
  prior_elapsed <- 0
  resumed_from <- NA_integer_
  if (!is.null(ckpt_file) && file.exists(ckpt_file)) {
    ck <- tryCatch(readRDS(ckpt_file), error = function(e) NULL)
    if (!is.null(ck) && identical(ck$fingerprint, fingerprint) &&
        length(ck$draws) == n_boot && !is.null(ck$seed)) {
      draws <- ck$draws
      start <- as.integer(ck$next_b)
      prior_elapsed <- if (is.null(ck$elapsed)) 0 else ck$elapsed
      resumed_from <- start
      if (is.environment(state) && is.list(ck$state)) list2env(ck$state, envir = state)
      assign(".Random.seed", ck$seed, envir = globalenv())
      log_msg("  resumed bootstrap at draw ", start, " of ", n_boot, " from ", basename(ckpt_file))
    } else {
      log_msg("  ignoring stale bootstrap checkpoint ", basename(ckpt_file))
    }
  }
  t0 <- proc.time()
  n_fail <- 0L                                                   # failed writes in a row
  last_ok <- if (is.na(resumed_from)) NA_integer_ else start - 1L  # draws in the last good checkpoint
  if (start <= n_boot) {
    for (b in seq.int(start, n_boot)) {
      draws[b] <- stat_fun()
      if (!is.null(ckpt_file) && (b %% every == 0L || b == n_boot)) {
        ck <- list(fingerprint = fingerprint, draws = draws, next_b = b + 1L,
                   seed = get(".Random.seed", envir = globalenv()),
                   elapsed = prior_elapsed + elapsed_since(t0),
                   state = if (is.environment(state)) as.list(state) else NULL)
        err <- tryCatch({ save_atomic(ck, ckpt_file); NULL }, error = conditionMessage)
        if (is.null(err)) {
          n_fail <- 0L; last_ok <- b
        } else {
          n_fail <- n_fail + 1L
          kept <- if (is.na(last_ok)) "no checkpoint saved yet" else paste0("last good checkpoint: draw ", last_ok)
          msg <- paste0("checkpoint write failed at draw ", b, " of ", n_boot, " (", n_fail, " in a row; ",
                        kept, "): ", err)
          log_msg("  WARNING ", msg)
          oalr_note(msg)
          if (n_fail >= 3L && b < n_boot) {
            stop("checkpoint write failed 3 times in a row (draw ", b, " of ", n_boot, "; ", kept, "): ", err,
                 call. = FALSE)
          }
        }
      }
    }
  }
  attr(draws, "elapsed_total") <- prior_elapsed + elapsed_since(t0)
  attr(draws, "resumed_from") <- resumed_from
  draws
}

# A bootstrap statistic that never throws: errors become NA, and the first
# error message and the error count are kept for the result row.
safe_stat <- function(f) {
  n_err <- 0L; first <- NA_character_
  wrapped <- function() {
    tryCatch(f(), error = function(e) {
      n_err <<- n_err + 1L
      if (is.na(first)) first <<- conditionMessage(e)
      NA_real_
    })
  }
  list(fun = wrapped, n_errors = function() n_err, first_error = function() first)
}

# Evaluate expr without disturbing the random-number stream (used for extra,
# diagnostic computations so the main estimators stay reproducible).
with_preserved_rng <- function(expr) {
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = globalenv()) else NULL
  on.exit({
    if (had) assign(".Random.seed", old, envir = globalenv())
    else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv())
  })
  expr
}

# --- TMLE ---------------------------------------------------------------------------
#
# The 2025 runs used tmle 2.0.1.1, whose default targeting step is the weighted
# regression (target.gwt = TRUE). tmle 2.1.1 changed that default to FALSE. On
# 12 identical full-size input sets, tmle 2.1.1 with target.gwt = TRUE
# reproduced tmle 2.0.1.1 to 6e-17 (tests/test_tmle_version.R), so every TMLE
# pipeline passes cfg$tmle_target_gwt (TRUE = the 2025 estimator) explicitly.
# evalATT = FALSE skips the ATT/ATC side estimates, which are never used and
# leave the ATE untouched. The other targeting variant is computed as well,
# without disturbing the random-number stream, and stored in extra columns.
run_tmle <- function(Y, A, W, Q, g1W, family, cfg) {
  gwt <- isTRUE(cfg$tmle_target_gwt)
  fit <- tmle::tmle(Y = Y, A = A, W = W, Q = Q, g1W = g1W, family = family,
                    target.gwt = gwt, evalATT = FALSE)
  t_alt <- proc.time()
  alt <- with_preserved_rng(tryCatch(
    tmle::tmle(Y = Y, A = A, W = W, Q = Q, g1W = g1W, family = family,
               target.gwt = !gwt, evalATT = FALSE)$estimates$ATE,
    error = function(e) NULL))
  # alt_sec lets callers exclude this diagnostic call from their timings
  list(fit = fit, ate = fit$estimates$ATE, alt = alt, target_gwt = gwt, alt_sec = elapsed_since(t_alt))
}

# Extra columns: which targeting the main estimate used, and the other variant.
tmle_alt_cols <- function(t) {
  list(TMLE_Target_GWT = t$target_gwt,
       TMLE_AltTarget_Estimate = if (is.null(t$alt)) NA_real_ else t$alt$psi,
       TMLE_AltTarget_SE = if (is.null(t$alt)) NA_real_ else sqrt(t$alt$var.psi))
}

# --- checksums ------------------------------------------------------------------------

# md5 of a text file with carriage returns removed, so a CRLF checkout of the
# same file gives the same checksum.
md5_text <- function(f) {
  x <- readBin(f, "raw", file.info(f)$size)
  x <- x[x != as.raw(13)]
  tf <- tempfile(); on.exit(unlink(tf))
  writeBin(x, tf)
  unname(tools::md5sum(tf))
}

md5_string <- function(s) {
  tf <- tempfile(); on.exit(unlink(tf))
  writeLines(s, tf, useBytes = TRUE)
  unname(tools::md5sum(tf))
}

# Checksum of the code a method's results depend on. Stored with every result
# and in every bootstrap checkpoint; 04_collect warns if a cell mixes versions.
code_md5 <- function(cfg, method) {
  files <- c(file.path(cfg$root, "R", c("setup.R", "utils.R", "data_prep.R", "worker.R")),
             file.path(cfg$root, "config", "config.R"),
             file.path(cfg$root, "R", "methods", paste0("m_", method, ".R")))
  if (method == "glider") files <- c(files, cfg$glider_source)
  md5_string(paste(vapply(files, md5_text, character(1)), collapse = ""))
}

file_md5 <- function(f) if (file.exists(f)) unname(tools::md5sum(f)) else NA_character_

# Progress notes from inside a method (for example "HAL-TMLE failed"), written
# straight to the task's progress log so problems show up within minutes.
oalr_note <- function(...) {
  f <- getOption("oalr.note")
  if (is.function(f)) try(f(paste0(...)), silent = TRUE)
  invisible(NULL)
}


# --- provenance -------------------------------------------------------------------

KEY_PACKAGES <- c("glmnet", "tmle", "ctmle", "hal9001", "lqa", "WeightIt", "sandwich",
                  "pROC", "SuperLearner", "boot", "Matrix", "future", "future.apply")

session_stamp <- function() {
  v <- vapply(KEY_PACKAGES, function(p) {
    tryCatch(as.character(utils::packageVersion(p)), error = function(e) NA_character_)
  }, character(1))
  list(R = R.version.string, platform = R.version$platform, packages = v,
       host = Sys.info()[["nodename"]], time = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
       slurm_job = Sys.getenv("SLURM_JOB_ID", ""),
       slurm_array_task = Sys.getenv("SLURM_ARRAY_TASK_ID", ""))
}

elapsed_since <- function(t0) as.numeric((proc.time() - t0)["elapsed"])

# Reduced (smoke-test) settings must never write into the production folders.
oalr_guard_reduced <- function(cfg) {
  if (!oalr_is_reduced()) return(invisible(TRUE))
  prod <- oalr_default_dirs(cfg$root)
  if (!nzchar(Sys.getenv("OALR_DGP_DIR")) || !nzchar(Sys.getenv("OALR_DATA_DIR")) ||
      !nzchar(Sys.getenv("OALR_RESULTS_DIR"))) {
    stop("Smoke-test overrides (OALR_SIZE/OALR_NSIM/OALR_NBOOT) are set, so OALR_DGP_DIR, ",
         "OALR_DATA_DIR and OALR_RESULTS_DIR must all be set too.", call. = FALSE)
  }
  for (k in names(prod)) {
    a <- normalizePath(cfg[[k]], winslash = "/", mustWork = FALSE)
    b <- normalizePath(prod[[k]], winslash = "/", mustWork = FALSE)
    if (identical(tolower(a), tolower(b))) {
      stop("Smoke-test settings point ", k, " at the production folder: ", a, call. = FALSE)
    }
  }
  invisible(TRUE)
}

# Legacy file names read by paper_draft/manuscript_pds.Rmd (simulations/<m>/results/...).
legacy_file_name <- function(method, scen) {
  if (scen$legacy == "scenario") {
    if (method == "oal") "oal_nhanes_scenario.rds" else paste0(method, "_nhanes_scenario_df.rds")
  } else {
    paste0(method, "_nhanes_", scen$legacy, ".rds")
  }
}

raw_dir <- function(cfg, method, scenario_name) file.path(cfg$results_dir, "raw", method, scenario_name)

require_pkgs <- function(pkgs) {
  miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss)) stop("missing R package(s): ", paste(miss, collapse = ", "),
                         ". Run scripts/00_install_deps.R first.", call. = FALSE)
  invisible(TRUE)
}
