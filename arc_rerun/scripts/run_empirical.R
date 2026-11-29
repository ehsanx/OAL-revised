# =============================================================================
# run_empirical.R -- the motivating NHANES analysis (obesity -> type 2 diabetes,
# risk difference) with exactly the same pipeline code as the simulation.
#
#   Rscript scripts/run_empirical.R <method>            (one of cfg$methods)
#   Rscript scripts/run_empirical.R <method> --check    is there a valid result?
#
# Run each method as its own SINGLE-CORE job (slurm/job_empirical.sbatch): the
# recorded times feed the manuscript's runtime table, so they must not share a
# node's cores. scripts/06_time_records.R assembles time_records.rds. For the
# LASSO and C-TMLE families, Estimator_Time_sec is the 2025 table's definition
# (the estimator step alone) and Pipeline_Time_sec adds the shared selection
# fits; OAL, GLiDeR and HAL report their full pipeline time.
#
# The empirical analysis uses the same pipelines as the simulation: (i) the crude estimate is
# added here too; (ii) the 2025 empirical C-TMLE and
# CV-LASSO TMLE scripts used family = "gaussian" in the final targeting step
# while the simulation used "binomial"; (iii) the HAL outcome model changed
# (unpenalized treatment); (iv) one code base for both analyses.
# The data are the observed anchor cohort; nothing simulated is involved.
#
# Resubmission. results/empirical/<method>.rds counts as done only if it is
# readable, was computed by this code (meta$code_md5) and this driver
# (meta$driver_md5, the checksum of this file, which code_md5 does not cover)
# with these settings (n_boot, seed, HAL/TMLE options; reduced only in a
# reduced run) and has at least one finite Estimate. At job start, before the
# data are loaded or the seed is set: a valid result is kept and the job exits
# 0; an invalid one is moved to results/empirical/archived/<method>.<time>.rds
# (reason logged) and the method is recomputed. Failed rows in an otherwise valid result are kept and reported,
# as in the simulation: the seed is fixed, so a rerun repeats them unless they
# came from the environment. To recompute anyway (e.g. after fixing the
# environment), move the file into results/empirical/archived/ and resubmit
# METHODS=<method> bash slurm/submit_empirical.sh. The saved file is read back
# and validated before the bootstrap checkpoints are removed, so a failed save
# never counts as done. --check loads no data and runs no method; exit status
# 0 valid result, 3 none, 4 invalid (reason printed). slurm/submit_empirical.sh
# runs it before submitting.
# =============================================================================

source("R/setup.R")
cfg <- CFG
oalr_guard_reduced(cfg)
args <- commandArgs(trailingOnly = TRUE)
check_only <- length(args) == 2 && identical(args[2], "--check")
if (!length(args) %in% 1:2 || (length(args) == 2 && !check_only) || !args[1] %in% cfg$methods) {
  stop("usage: Rscript scripts/run_empirical.R <", paste(cfg$methods, collapse = "|"), "> [--check]", call. = FALSE)
}
method <- args[1]
empirical_seed <- 12345L   # [ORIGINAL] set.seed(12345) in motivating_example/{oal,glider,hal}.R

out_dir <- file.path(cfg$results_dir, "empirical")
out_file <- file.path(out_dir, paste0(method, ".rds"))
cmd5 <- code_md5(cfg, method)
drv5 <- md5_text(file.path(cfg$root, "scripts", "run_empirical.R"))

# "" if f is a complete result of this code and these settings, otherwise why
# not. Failed rows (kept; same rule as R/worker.R) go in attr "row_problems".
emp_result_problem <- function(f) {
  x <- tryCatch(readRDS(f), error = function(e) e)
  if (inherits(x, "error")) return(paste("unreadable:", conditionMessage(x)))
  m <- if (is.list(x)) x$meta
  r <- if (is.list(x)) x$rows
  if (!is.list(m) || !is.data.frame(r)) return("not a run_empirical.R result")
  v <- function(z) if (is.null(z)) "none" else paste(format(z), collapse = ",")
  why <- c(
    if (!identical(m$method, method)) paste("method", v(m$method)),
    if (!identical(m$code_md5, cmd5)) {
      paste0("computed by other code (code_md5 ", substr(v(m$code_md5), 1, 8), ", current ", substr(cmd5, 1, 8), ")")
    },
    if (!identical(m$driver_md5, drv5)) {
      paste0("computed by another scripts/run_empirical.R (driver_md5 ", substr(v(m$driver_md5), 1, 8),
             ", current ", substr(drv5, 1, 8), ")")
    },
    if (!identical(as.integer(m$n_boot), as.integer(cfg$n_boot))) {
      paste0("n_boot ", v(m$n_boot), " (config ", cfg$n_boot, ")")
    },
    if (isTRUE(m$reduced) && !oalr_is_reduced()) "reduced (smoke-test) settings",
    if (!isTRUE(m$reduced) && oalr_is_reduced()) "full settings, but this run uses reduced ones",
    if (!identical(as.integer(m$seed), empirical_seed)) paste("seed", v(m$seed)),
    if (!identical(m$hal_unpenalize_A, cfg$hal_unpenalize_A)) paste("hal_unpenalize_A", v(m$hal_unpenalize_A)),
    if (!identical(m$tmle_target_gwt, cfg$tmle_target_gwt)) paste("tmle_target_gwt", v(m$tmle_target_gwt)),
    if (!nrow(r) || !"Estimate" %in% names(r)) "no result rows" else if (!any(is.finite(r$Estimate))) "no finite Estimate")
  if (length(why)) return(paste(why, collapse = "; "))
  se <- if ("SE" %in% names(r)) r$SE else NA_real_
  bad <- !is.finite(r$Estimate) | !is.finite(se)
  if ("Error" %in% names(r)) bad <- bad | !is.na(r$Error)
  structure("", row_problems = paste(r$Method[bad], collapse = ", "))
}
row_note <- function(p) {
  rp <- attr(p, "row_problems")
  if (is.null(rp) || !nzchar(rp)) return("")
  paste0("; WARNING: failed rows kept: ", rp, " (to recompute, move ", out_file, " into ",
         file.path(out_dir, "archived"), " and resubmit)")
}

if (check_only) {
  if (!file.exists(out_file)) {
    cat(method, ": no result yet (", out_file, ")\n", sep = "")
    quit(save = "no", status = 3)
  }
  p <- emp_result_problem(out_file)
  if (nzchar(p)) {
    cat(method, ": INVALID result ", out_file, ": ", p, "\n", sep = "")
    quit(save = "no", status = 4)
  }
  cat(method, ": valid result (code ", substr(cmd5, 1, 8), ", driver ", substr(drv5, 1, 8), ", n_boot ", cfg$n_boot, ")",
      row_note(p), "\n", sep = "")
  quit(save = "no", status = 0)
}
if (file.exists(out_file)) {
  p <- emp_result_problem(out_file)
  if (!nzchar(p)) {
    log_msg("empirical ", method, ": ", out_file, " is already complete for this code and these settings; ",
            "nothing to do", row_note(p))
    quit(save = "no", status = 0)
  }
  arch0 <- file.path(out_dir, "archived", paste0(method, ".", format(Sys.time(), "%Y%m%d-%H%M%S")))
  arch <- paste0(arch0, ".rds"); k <- 1L
  while (file.exists(arch)) { k <- k + 1L; arch <- paste0(arch0, "_", k, ".rds") }
  dir.create(dirname(arch), recursive = TRUE, showWarnings = FALSE)
  if (!file.rename(out_file, arch)) stop("could not move the invalid result ", out_file, " to ", arch, call. = FALSE)
  log_msg("empirical ", method, ": the existing result is not valid (", p, "); moved it to ", arch, "; recomputing")
}

anchor <- load_anchor(cfg)
dat <- anchor$full[, anchor$analysis_cols]   # observed exposure (obesity) and outcome (diabetes)
prep <- prepare_replicate(dat, cfg)
log_msg("empirical analysis: method=", method, ", n=", nrow(dat), ", covariates after screening=",
        length(prep$cov_names), " (", length(prep$proxy_names), " proxies), n_boot=", cfg$n_boot,
        if (oalr_is_reduced()) "  [REDUCED SETTINGS - NOT FOR THE PAPER]" else "")

ckpt_prefix <- file.path(out_dir, "checkpoints", method)
dir.create(dirname(ckpt_prefix), recursive = TRUE, showWarnings = FALSE)
cfg$code_md5 <- cmd5
options(oalr.note = function(msg) log_msg("NOTE ", msg))
set_rep_seed(empirical_seed)
t0 <- proc.time()
res <- get(paste0("method_", method))(dat, prep, cfg, ckpt_prefix = ckpt_prefix)
elapsed <- elapsed_since(t0)
obj <- list(rows = res$rows, extras = res$extras,
            meta = list(method = method, n = nrow(dat), seed = empirical_seed, elapsed_sec = elapsed,
                        reduced = oalr_is_reduced(), n_boot = cfg$n_boot,
                        cpus = Sys.getenv("SLURM_CPUS_PER_TASK", "unknown"),
                        resumed = "Boot_Resumed_From" %in% names(res$rows) &&
                          any(!is.na(res$rows$Boot_Resumed_From)),
                        hal_unpenalize_A = cfg$hal_unpenalize_A, tmle_target_gwt = cfg$tmle_target_gwt,
                        code_md5 = cfg$code_md5, driver_md5 = drv5, session = session_stamp()))
save_atomic(obj, out_file)
p <- emp_result_problem(out_file)   # read back: a failed or garbled save must not count as done
if (nzchar(p)) stop("the saved result ", out_file, " does not validate (", p, "); bootstrap checkpoints kept", call. = FALSE)
# checkpoints, and temporary ".<method>..." files left by a save that was killed midway
unlink(c(list.files(dirname(ckpt_prefix), pattern = paste0("^[.]?", method, "_"), all.files = TRUE, full.names = TRUE),
         list.files(out_dir, pattern = paste0("^[.]", method, "[.]rds[.]"), all.files = TRUE, full.names = TRUE)))
print(res$rows[, intersect(c("Method", "Estimate", "SE", "CI.Lower", "CI.Upper", "CI.Type",
                             "Computation_Time_sec", "Estimator_Time_sec", "Pipeline_Time_sec"),
                           names(res$rows))], digits = 4)
log_msg("saved ", out_file, " (", round(elapsed), "s)", row_note(p))
