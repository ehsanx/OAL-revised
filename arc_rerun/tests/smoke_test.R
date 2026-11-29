# =============================================================================
# smoke_test.R -- run the WHOLE pipeline end to end at toy size, through the
# same scripts the cluster jobs call, and check every output.
#
#   Rscript tests/smoke_test.R
#
# Settings: n = 800 per replicate, 3 replicates, 3 bootstrap resamples, 2
# workers (so the parallel path is exercised). Everything is written under
# OALR_SMOKE_DIR (default: a temporary folder), never into data/ or results/.
# Takes about 1 hour on 4 cores, mostly HAL. Exit status 0 = PASS.
# What it covers:
#   DGP build, generation and the gate; every method on every scenario;
#   resume (re-running skips finished replicates); error capture; fail-fast
#   abort; bootstrap checkpoint resume reproducing an uninterrupted run (OAL/HAL
#   boot_loop and GLiDeR's boot.array path); failed checkpoint writes; collect
#   (verdict file, exit 1, manuscript copies where legacy_copy says; reduced
#   results never reach exits 0/4/5), summarize
#   (performance_INTERIM.csv after that collect) and the bootstrap-quality
#   check; the empirical runner and its resubmission guard; output schema and
#   sanity; the setup-record guard (scripts/check_setup.R and, in a Slurm job,
#   slurm/env.sh) on a copy of setup_record.txt (skipped outside Slurm without
#   a record).
# =============================================================================

source("R/setup.R")
`%||%` <- function(a, b) if (is.null(a)) b else a
root <- getwd()
smoke <- Sys.getenv("OALR_SMOKE_DIR", file.path(tempdir(), "oalr_smoke"))
unlink(smoke, recursive = TRUE)
dir.create(smoke, recursive = TRUE)
Sys.setenv(OALR_SIZE = "800", OALR_NSIM = "3", OALR_NBOOT = "3",
           OALR_DGP_DIR = file.path(smoke, "dgp"), OALR_DATA_DIR = file.path(smoke, "sim"),
           OALR_RESULTS_DIR = file.path(smoke, "results"))
cfg <- oalr_config(root)
rscript <- file.path(R.home("bin"), "Rscript")

n_fail <- 0L
check <- function(cond, what) {
  cat(if (isTRUE(cond)) "  PASS  " else "  FAIL  ", what, "\n", sep = "")
  if (!isTRUE(cond)) n_fail <<- n_fail + 1L
  invisible(isTRUE(cond))
}
run <- function(args, expect = 0L, show = FALSE) {
  t0 <- proc.time()
  out <- suppressWarnings(system2(rscript, args, stdout = TRUE, stderr = TRUE))
  st <- attr(out, "status") %||% 0L
  ok <- st %in% expect
  if (!ok || show) cat(paste0("      | ", tail(out, 25)), sep = "\n")
  check(ok, sprintf("Rscript %s -> exit %d (expected %s) [%ds]", paste(args, collapse = " "), st,
                    paste(expect, collapse = "/"), round(elapsed_since(t0))))
}

cat("smoke-test folder:", smoke, "\n")

cat("\n== R packages: the setup-record guard, on a copy of the record ==\n")
# slurm/env.sh passed this job only because the packages match setup_record.txt.
# Repeat that check, then show on a copy (the real record is never touched) that
# a changed version, a moved library and a missing record are refused: by
# scripts/check_setup.R, and inside a Slurm job by slurm/env.sh itself.
sr_job <- nzchar(Sys.getenv("SLURM_JOB_ID"))
if (!sr_job && !file.exists(file.path(root, "setup_record.txt"))) {
  cat("  SKIP  no setup_record.txt outside Slurm (the Sockeye smoke job requires one)\n")
} else {
  sr_dir <- file.path(smoke, "setup_check")
  dir.create(file.path(sr_dir, "scripts"), recursive = TRUE); dir.create(file.path(sr_dir, "slurm"))
  sr_src <- c(file.path("scripts", "check_setup.R"), file.path("slurm", "env.sh"))
  invisible(file.copy(file.path(root, sr_src), file.path(sr_dir, sr_src)))
  sr_rec <- if (file.exists(file.path(root, "setup_record.txt"))) readLines(file.path(root, "setup_record.txt")) else character(0)
  sr_put <- function(x) {   # the copy's record, LF only; character(0) removes it
    f <- file.path(sr_dir, "setup_record.txt"); unlink(f)
    if (length(x)) { con <- file(f, "wb"); writeLines(x, con); close(con) }
  }
  sr_edit <- function(p, to) { x <- sr_rec; i <- grep(paste0("^", p, " "), x)[1]; if (!is.na(i)) x[i] <- to(x[i]); x }
  sr_run <- function(dir, cmd = rscript, args = file.path("scripts", "check_setup.R")) {   # run in dir
    owd <- setwd(dir); on.exit(setwd(owd))
    o <- suppressWarnings(system2(cmd, args, stdout = TRUE, stderr = TRUE))
    list(st = attr(o, "status") %||% 0L, out = o, last = tail(c("", o), 1))
  }
  r <- sr_run(root)
  check(r$st == 0 && startsWith(r$last, "R packages match setup_record.txt"), "the R packages match setup_record.txt")
  sr_put(sr_rec); r <- sr_run(sr_dir)
  check(r$st == 0 && startsWith(r$last, "R packages match setup_record.txt"), "... and an unchanged copy of the record")
  sr_put(sr_edit("tmle", function(l) sub("^tmle +[^ ]+", "tmle 0.0.0", l))); r <- sr_run(sr_dir)
  check(r$st == 1 && startsWith(r$last, "R packages changed since setup: tmle;") && any(grepl("^ *tmle: 0.0.0 at setup, now ", r$out)),
        "setup check refuses a changed version (tmle)")
  if (sr_job && .Platform$OS.type == "unix" && nzchar(Sys.which("bash"))) {   # slurm/env.sh's job-start guard
    r <- sr_run(sr_dir, "bash", c("-c", shQuote("module() { return 0; }; R_MODULES=none; . slurm/env.sh")))
    check(r$st == 1 && any(grepl("^slurm/env.sh: R packages do not match setup_record.txt", r$out)),
          "slurm/env.sh ends a job whose packages changed since setup (exit 1)")
  }
  sr_put(sr_edit("glmnet", function(l) sub("^(\\S+\\s+\\S+\\s+\\S+\\s+).*$", "\\1/moved/library", l))); r <- sr_run(sr_dir)
  check(r$st == 1 && startsWith(r$last, "R packages changed since setup: glmnet;") &&
          any(grepl("^ *glmnet \\S+: in /moved/library at setup, now loads from ", r$out)),
        "setup check refuses a package that loads from another library (glmnet)")
  sr_put(character(0)); r <- sr_run(sr_dir)
  check(r$st == 1 && identical(r$last, "R packages not set up: run bash setup_login.sh first"), "setup check refuses without a setup record")
  if (sr_job && .Platform$OS.type == "unix" && nzchar(Sys.which("bash"))) {
    sr_put(sr_rec)
    r <- sr_run(sr_dir, "bash", c("-c", shQuote("module() { return 0; }; R_MODULES=none; . slurm/env.sh")))
    check(r$st == 0 && any(grepl("^setup check: R packages match setup_record.txt", r$out)), "... and lets a job with unchanged packages run")
  }
  unlink(sr_dir, recursive = TRUE)
}

cat("\n== data-generating process ==\n")
run(c("scripts/01_build_dgp.R"))
run(c("scripts/02_generate.R"))
run(c("scripts/03_check_dgp.R"))
for (s in cfg$scenario_names) check(file.exists(file.path(cfg$dgp_dir, paste0("GATE_PASSED_", s))), paste("gate flag for", s))
d1 <- readRDS(data_file(cfg, "higher", 1))
check(nrow(d1) == 800 && all(c("exposure", "outcome", cfg$inv_covs) %in% names(d1)) &&
        !any(c(paste0("l", 1:6), "simple.count", "obese", "diabetes") %in% names(d1)),
      "replicate has the analysis columns and none of the generating-only columns")
# negative control: a Plasmode-0.1.0-style misalignment inside the DGP (each
# subject gets the exposure probability of another row, the bug in PlasmodeBin)
# must be caught by the gate's independent recomputation (check H0)
anchor_t <- load_anchor(cfg)
dgp_t <- readRDS(dgp_file(cfg, "higher"))
mis <- dgp_t
o_exp <- order(anchor_t$full$exposure)
mis$lp_a[o_exp] <- dgp_t$lp_a; mis$pA[o_exp] <- dgp_t$pA
ind_t <- dgp_recompute(mis, anchor_t)
check(max(abs(ind_t$pA - mis$pA)) > 1e-3, "the gate's independent check (H0) detects a Plasmode-style misalignment")
ind_ok <- dgp_recompute(dgp_t, anchor_t)
check(max(abs(ind_ok$pA - dgp_t$pA)) < 1e-8, "... and passes the correct DGP")
# regenerate one replicate: must be byte-for-byte reproducible
before <- unname(tools::md5sum(data_file(cfg, "lowerExp", 2)))
run(c("scripts/02_generate.R", "lowerExp", "2"))
check(identical(before, unname(tools::md5sum(data_file(cfg, "lowerExp", 2)))), "regenerating a replicate reproduces it exactly")
fl <- readLines(file.path(cfg$dgp_dir, "GATE_PASSED_lowerExp"))
check(any(grepl("^dgp_md5=", fl)) && any(grepl("^manifest_md5=", fl)), "the gate flag records the checksums it approved")
run(c("scripts/run_method.R", "crude", "lowerExp", "1", "1"))   # identical regeneration keeps the gate valid
mfp <- file.path(sim_dir(cfg, "lowerExp"), "manifest.rds"); mf0 <- readRDS(mfp)
mf1 <- mf0; mf1$prev_A[2] <- mf1$prev_A[2] + 0.01; save_atomic(mf1, mfp)          # simulate changed data
o <- suppressWarnings(system2(rscript, c("scripts/run_method.R", "crude", "lowerExp", "2", "1"), stdout = TRUE, stderr = TRUE))
check(!is.null(attr(o, "status")) && any(grepl("changed after the gate passed", o)), "method jobs refuse data that changed after the gate")
run(c("scripts/02_generate.R", "lowerExp", "2"))                                      # restores the true manifest row
run(c("scripts/run_method.R", "crude", "lowerExp", "2", "1"))
run(c("scripts/01_build_dgp.R", "lowerExp"))                                          # identical rebuild
check(file.exists(file.path(cfg$dgp_dir, "GATE_PASSED_lowerExp")), "an identical DGP rebuild keeps the gate")

cat("\n== every method, scenario 'higher', 3 replicates, 2 workers ==\n")
for (m in cfg$methods) run(c("scripts/run_method.R", m, "higher", "1-3", "2"))
check(length(list.files(raw_dir(cfg, "hal", "higher"), pattern = "[.]lock$", include.dirs = TRUE)) == 0,
      "replicate locks are released when replicates finish")
cat("\n== other scenarios (1 replicate, cheap methods; HAL and OAL on non-null) ==\n")
for (s in c("lowerExp", "lowerOut", "nonnull")) for (m in c("crude", "lasso", "cclasso")) run(c("scripts/run_method.R", m, s, "1", "1"))
run(c("scripts/run_method.R", "hal", "nonnull", "1", "1"))
run(c("scripts/run_method.R", "oal", "lowerExp", "1", "1"))
run(c("scripts/run_method.R", "glider", "lowerOut", "1", "1"))

cat("\n== resume, error capture, fail-fast ==\n")
o <- suppressWarnings(system2(rscript, c("scripts/run_method.R", "lasso", "higher", "1-3", "2"), stdout = TRUE, stderr = TRUE))
check(any(grepl("already done=3,", o) & grepl("to run=0", o)), "re-running finished replicates skips them")
f3 <- data_file(cfg, "lowerOut", 3); invisible(file.rename(f3, paste0(f3, ".hidden")))
run(c("scripts/run_method.R", "crude", "lowerOut", "2-3", "1"), expect = 1L)
check(file.exists(file.path(raw_dir(cfg, "crude", "lowerOut"), "rep_0003.error.rds")), "a failed replicate leaves rep_NNNN.error.rds")
invisible(file.rename(paste0(f3, ".hidden"), f3))
run(c("scripts/run_method.R", "crude", "lowerOut", "3", "1"))
check(!file.exists(file.path(raw_dir(cfg, "crude", "lowerOut"), "rep_0003.error.rds")), "a later success clears the error file")
hidden <- vapply(1:3, function(r) { f <- data_file(cfg, "lowerExp", r); file.rename(f, paste0(f, ".hidden")); f }, "")
unlink(list.files(raw_dir(cfg, "lasso", "lowerExp"), full.names = TRUE))
run(c("scripts/run_method.R", "lasso", "lowerExp", "1-3", "1"), expect = 2L)
for (f in hidden) invisible(file.rename(paste0(f, ".hidden"), f))
run(c("scripts/run_method.R", "lasso", "lowerExp", "1-3", "1"))   # after the fix, the aborted replicates run
# determinism: the same replicate re-run with a different worker count gives the same numbers
for (m in c("cclasso", "oal")) {
  f <- file.path(raw_dir(cfg, m, "higher"), "rep_0002.rds")
  keep <- readRDS(f)$rows; file.rename(f, paste0(f, ".bak"))
  run(c("scripts/run_method.R", m, "higher", "2", "1"))
  again <- readRDS(f)$rows
  num <- c("Estimate", "SE", "CI.Lower", "CI.Upper")
  check(isTRUE(all.equal(keep[, num], again[, num], tolerance = 0)), sprintf("%s: rerun with 1 worker reproduces the 2-worker result exactly", m))
  file.remove(paste0(f, ".bak"))
}
o <- suppressWarnings(system2(rscript, c("scripts/run_method.R", "nosuchmethod", "higher", "1"), stdout = TRUE, stderr = TRUE))
check(!is.null(attr(o, "status")) && attr(o, "status") != 0, "an unknown method is rejected")

cat("\n== known failures are not retried; claims by live tasks are respected ==\n")
# a deterministic failure recorded with the current code and data is skipped
od <- raw_dir(cfg, "crude", "lowerExp"); dir.create(od, recursive = TRUE, showWarnings = FALSE)
unlink(file.path(od, c("rep_0002.rds", "rep_0003.rds")))
save_atomic(list(rep = 3L, message = "simulated deterministic failure", code_md5 = code_md5(cfg, "crude"),
                 data_md5 = file_md5(data_file(cfg, "lowerExp", 3)), truth_md5 = file_md5(truth_file(cfg, "lowerExp", 3)),
                 env_failure = FALSE, worker_failure = FALSE),
            file.path(od, "rep_0003.error.rds"))
o <- suppressWarnings(system2(rscript, c("scripts/run_method.R", "crude", "lowerExp", "2-3", "1"), stdout = TRUE, stderr = TRUE))
check(identical(attr(o, "status"), 1L) && any(grepl("known failures skipped=1", o)) &&
        file.exists(file.path(od, "rep_0002.rds")) && !file.exists(file.path(od, "rep_0003.rds")),
      "a replicate that failed with the same code and data is skipped (exit 1)")
Sys.setenv(OALR_RETRY_FAILED = "1")
run(c("scripts/run_method.R", "crude", "lowerExp", "3", "1"))
Sys.unsetenv("OALR_RETRY_FAILED")
check(file.exists(file.path(od, "rep_0003.rds")) && !file.exists(file.path(od, "rep_0003.error.rds")),
      "OALR_RETRY_FAILED=1 retries it")
# an environment failure (e.g. a missing package) is always retried
unlink(file.path(od, "rep_0003.rds"))
save_atomic(list(rep = 3L, message = "there is no package called 'glmnet'", code_md5 = code_md5(cfg, "crude"),
                 data_md5 = file_md5(data_file(cfg, "lowerExp", 3)), truth_md5 = file_md5(truth_file(cfg, "lowerExp", 3)),
                 env_failure = TRUE, worker_failure = FALSE),
            file.path(od, "rep_0003.error.rds"))
run(c("scripts/run_method.R", "crude", "lowerExp", "3", "1"))
check(file.exists(file.path(od, "rep_0003.rds")), "an environment failure is retried without OALR_RETRY_FAILED")
# a replicate claimed by a live process is skipped; a dead claim is taken over
od <- raw_dir(cfg, "crude", "nonnull"); ld <- file.path(od, "rep_0002.lock")
dir.create(ld, recursive = TRUE, showWarnings = FALSE)
writeLines(c("job=", paste0("host=", Sys.info()[["nodename"]]), paste0("pid=", Sys.getpid()), "time=now"), file.path(ld, "owner"))
o <- suppressWarnings(system2(rscript, c("scripts/run_method.R", "crude", "nonnull", "2", "1"), stdout = TRUE, stderr = TRUE))
check(any(grepl("claimed by another task", o)) && !file.exists(file.path(od, "rep_0002.rds")),
      "a replicate claimed by a live task is skipped")
writeLines(c("job=", paste0("host=", Sys.info()[["nodename"]]), "pid=999999", "time=then"), file.path(ld, "owner"))
run(c("scripts/run_method.R", "crude", "nonnull", "2", "1"))
check(file.exists(file.path(od, "rep_0002.rds")) && !dir.exists(ld), "a stale claim is taken over and released")

cat("\n== bootstrap checkpoint: interrupted + resumed == uninterrupted ==\n")
stat <- function() mean(rnorm(5))
set_rep_seed(42); full <- boot_loop(12, stat)
ck <- file.path(smoke, "ck_test.rds"); unlink(ck)
k <- 0; stat_dies <- function() { k <<- k + 1; if (k == 8) stop("simulated wall-time kill"); mean(rnorm(5)) }
set_rep_seed(42); try(boot_loop(12, stat_dies, ckpt_file = ck, every = 3, fingerprint = "fp"), silent = TRUE)
check(file.exists(ck) && readRDS(ck)$next_b == 7, "checkpoint written at draw 6 before the interruption at draw 8")
set_rep_seed(999)   # resume must not depend on the current RNG state
resumed <- boot_loop(12, stat, ckpt_file = ck, every = 3, fingerprint = "fp")
check(identical(as.numeric(full), as.numeric(resumed)), "resumed bootstrap draws are identical to an uninterrupted run")
set_rep_seed(42); fresh <- boot_loop(12, stat, ckpt_file = ck, every = 3, fingerprint = "other")
check(identical(as.numeric(full), as.numeric(fresh)) && is.na(attr(fresh, "resumed_from")),
      "a checkpoint with a different fingerprint is ignored")
check(is.finite(attr(resumed, "elapsed_total")) && identical(attr(resumed, "resumed_from"), 7L),
      "a resumed bootstrap reports where it resumed and its cumulative time")

cat("\n== a failed checkpoint write is logged and retried, never fatal on its own ==\n")
ck2 <- file.path(smoke, "ck_fail.rds"); unlink(ck2); n_w <- 0L; fail_w <- 2:3
saveRDS <- function(object, file = "", ...) {   # stub: checkpoint writes number fail_w fail mid-file
  if (startsWith(basename(file), ".ck_fail.rds.")) {
    n_w <<- n_w + 1L
    if (n_w %in% fail_w) { writeBin(as.raw(1:7), file); stop("error writing to connection") }
  }
  base::saveRDS(object, file, ...)
}
set_rep_seed(42)
r2 <- tryCatch(boot_loop(12, stat, ckpt_file = ck2, every = 3, fingerprint = "fp"), error = function(e) NULL)
no_tmp <- function() !length(list.files(smoke, pattern = "^[.]ck_fail", all.files = TRUE))
check(identical(as.numeric(full), as.numeric(r2)) && file.exists(ck2) && readRDS(ck2)$next_b == 13 && no_tmp(),
      "two failed checkpoint writes: identical draws, later checkpoint saved, no temp file left")
unlink(ck2); n_w <- 0L; fail_w <- 2:100   # every checkpoint write after the first fails
set_rep_seed(42)
e2 <- tryCatch({ boot_loop(12, stat, ckpt_file = ck2, every = 2, fingerprint = "fp"); "" }, error = conditionMessage)
rm(saveRDS)
check(startsWith(e2, "checkpoint write failed 3 times in a row") && grepl(ENV_FAILURE_PATTERN, e2, ignore.case = TRUE) &&
        file.exists(ck2) && readRDS(ck2)$next_b == 3 && no_tmp(),
      "three failed writes in a row stop it as a retryable environment failure; the last good checkpoint is kept")
check(!grepl(ENV_FAILURE_PATTERN, "simulated deterministic failure", ignore.case = TRUE) &&
        all(grepl(ENV_FAILURE_PATTERN, c("could not write x: error writing to connection", "could not move y",
                                         "DGP not built for scenario 'z'", "Disk quota exceeded",
                                         "No space left on device"), ignore.case = TRUE)),
      "save, disk and DGP errors are environment failures; the deterministic fixture is not")
unlink(ck2)

cat("\n== GLiDeR bootstrap: boot::boot's draws, failed draws NA, checkpoint resume ==\n")
suppressPackageStartupMessages(library(boot))
set.seed(3); gdat <- cbind(matrix(rnorm(200), ncol = 2), 0.5)
g_stat <- function(X, d) {
  if (d[1] %% 7 == 0) stop("singular resample at d1=", d[1])
  mean(X[d, 1]) - mean(X[d, 2])
}
g_old <- function(s) {   # the pre-checkpoint m_glider path: boot::boot, error-tolerant statistic
  e <- new.env(); e$n <- 0L; e$first <- NA_character_
  w <- function(X, d) {
    if (identical(as.integer(d), seq_len(nrow(X)))) return(NA_real_)
    tryCatch(g_stat(X, d), error = function(err) {
      e$n <- e$n + 1L
      if (is.na(e$first)) e$first <- conditionMessage(err)
      NA_real_
    })
  }
  set_rep_seed(s); t <- drop(boot::boot(gdat, w, R = 50)$t)
  list(draws = as.numeric(t), n_errors = e$n, first_error = e$first, seed = .Random.seed)
}
g_new <- function(s, stat = g_stat, ...) {
  set_rep_seed(s)
  r <- glider_boot_draws(gdat, stat, 50, every = 10L, fingerprint = list(method = "glider", code = "fp"), ...)
  r$seed <- .Random.seed
  r
}
g_same <- function(a, b) identical(a$draws, b$draws) && identical(a$n_errors, b$n_errors) &&
  identical(a$first_error, b$first_error) && identical(a$seed, b$seed)
g_ref <- g_old(11)
check(any(is.na(g_ref$draws)) && g_same(g_ref, g_new(11)),
      "same draws, failed-draw count, first error and final RNG state as boot::boot")
gck <- file.path(smoke, "ck_glider.rds"); unlink(gck)
kg <- 0L
g_dies <- function(X, d) {   # not an error, so it is not turned into an NA draw
  kg <<- kg + 1L
  if (kg == 23L) stop(structure(class = c("simKill", "condition"), list(message = "simulated kill", call = NULL)))
  g_stat(X, d)
}
invisible(tryCatch(g_new(11, g_dies, ckpt_file = gck), simKill = function(e) NULL))
check(file.exists(gck) && readRDS(gck)$next_b == 21, "GLiDeR checkpoint written at draw 20 before the interruption at draw 23")
g_res <- g_new(11, ckpt_file = gck)
check(g_same(g_ref, g_res) && identical(g_res$resumed_from, 21L),
      "GLiDeR resumed at draw 21: identical to the uninterrupted boot::boot run")
g_res <- g_new(11, ckpt_file = gck)
check(g_same(g_ref, g_res) && identical(g_res$resumed_from, 51L), "a complete GLiDeR checkpoint resumes to the same result")
g_res <- g_new(12, ckpt_file = gck)
check(g_same(g_old(12), g_res) && is.na(g_res$resumed_from), "a GLiDeR checkpoint made under another seed is ignored")
set_rep_seed(11); g_pre <- .Random.seed
invisible(boot::boot.array(boot::boot(gdat, function(x, d) 0, R = 50), indices = TRUE))
check(identical(.Random.seed, g_pre) && !identical(g_pre, g_ref$seed),
      "guard: nested boot.array(boot(...)) leaves the RNG unadvanced (glider_boot_draws assigns b0 first)")
unlink(gck)

cat("\n== outputs ==\n")
expected_rows <- c(crude = 1, lasso = 4, cclasso = 2, oal = 1, glider = 1, hal = 2)
core <- c("Data_ID", "Scenario", "Method", "Method_ID", "Estimate", "SE", "CI.Lower", "CI.Upper",
          "CI.Type", "Wald.Lower", "Wald.Upper", "Computation_Time_sec", "True_RD", "SATE_RD")
for (m in cfg$methods) {
  x <- readRDS(file.path(raw_dir(cfg, m, "higher"), "rep_0002.rds"))
  r <- x$rows
  check(nrow(r) == expected_rows[[m]] && all(core %in% names(r)), sprintf("%-8s rows and core columns", m))
  check(all(is.finite(r$Estimate)) && all(is.finite(r$SE)) && all(r$SE > 0), sprintf("%-8s finite estimates and positive SEs", m))
  check(all(r$CI.Lower <= r$Estimate + 1e-12 | r$CI.Type == "percentile-bootstrap") &&
          all(r$Wald.Lower < r$Estimate & r$Estimate < r$Wald.Upper), sprintf("%-8s intervals well formed", m))
  check(all(r$True_RD == 0), sprintf("%-8s truth recorded (0 under the null)", m))
  if (m %in% c("oal", "glider", "hal")) check(length(x$extras$boot_draws) == 3, sprintf("%-8s bootstrap draws saved", m))
}
hx <- readRDS(file.path(raw_dir(cfg, "hal", "higher"), "rep_0001.rds"))
h <- hx$rows
check(all(c("GCOMP_PenalizedA_Estimate", "A_Coef_LogOdds", "TMLE_PenalizedQ_Estimate") %in% names(h)) &&
        is.finite(h$A_Coef_LogOdds[h$Method == "HAL_GCOMP"]) &&
        is.finite(h$GCOMP_PenalizedA_Estimate[h$Method == "HAL_GCOMP"]) &&
        is.finite(h$TMLE_PenalizedQ_Estimate[h$Method == "HAL_TMLE"]),
      "HAL records the treatment coefficient and the 2025-specification diagnostics")
check(h$N_Successful_Boots[h$Method == "HAL_GCOMP"] == 3 && length(hx$extras$Q0W) == 800 && length(hx$extras$g1W) == 800,
      "HAL keeps all bootstrap draws and saves Q0W, Q1W and g1W")
for (m in c("lasso", "cclasso", "hal")) {
  r <- readRDS(file.path(raw_dir(cfg, m, "higher"), "rep_0002.rds"))$rows
  tm <- r[grepl("TMLE", r$Method), ]
  check(all(tm$TMLE_Target_GWT) && all(is.finite(tm$TMLE_AltTarget_Estimate)),
        sprintf("%-8s TMLE uses the 2025 targeting and stores the alternative", m))
}
for (m in c("lasso", "cclasso", "oal", "glider", "hal")) {
  x <- readRDS(file.path(raw_dir(cfg, m, "higher"), "rep_0002.rds"))
  check(is.data.frame(x$extras$ps_diag) && "ess_treated" %in% names(x$extras$ps_diag) && !is.null(x$extras$selected),
        sprintf("%-8s PS diagnostics (with ESS) and selected variables saved", m))
  check(nzchar(x$meta$code_md5) && nzchar(x$meta$data_md5), sprintf("%-8s code and data checksums recorded", m))
}
lr <- readRDS(file.path(raw_dir(cfg, "lasso", "higher"), "rep_0002.rds"))$rows
check(all(c("Shared_Time_sec", "Estimator_Time_sec", "Pipeline_Time_sec") %in% names(lr)), "per-pipeline timings recorded")
nn <- readRDS(file.path(raw_dir(cfg, "hal", "nonnull"), "rep_0001.rds"))$rows
check(all(nn$True_RD > 0.03), "non-null scenario carries its positive true RD")
gr <- readRDS(file.path(raw_dir(cfg, "glider", "higher"), "rep_0002.rds"))$rows
check("Boot_Resumed_From" %in% names(gr) && is.na(gr$Boot_Resumed_From) && isTRUE(gr$N_Boot_Errors >= 0),
      "GLiDeR records Boot_Resumed_From (NA: uninterrupted) and its failed-draw count")
check(!length(unlist(lapply(c("oal", "glider", "hal"), function(m) list.files(file.path(raw_dir(cfg, m, "higher"), "checkpoints"))))),
      "bootstrap checkpoints (written at the last draw) are removed once the result is saved")

run(c("scripts/04_collect.R"), expect = c(0L, 1L))   # reduced results always give 1 (exits 4 and 5 are never reached)
vf <- file.path(cfg$results_dir, "combined", "collect_result.txt")   # absent if collect crashed
check(file.exists(vf) && identical(readLines(vf)[1], "exit=1"), "collect: verdict file records exit 1")
st <- read.csv(file.path(cfg$results_dir, "combined", "collect_status.csv"), stringsAsFactors = FALSE)
check(all(st$done[st$scenario == "higher"] == 3), "collect: every method complete for 'higher'")
hi <- st[st$scenario == "higher", ]
hi_final <- hi$done == 3 & hi$error == 0 & hi$done_row_errors == 0 &
  (is.na(hi$warnings) | hi$warnings %in% c("", "reduced (smoke-test) settings present"))
check(identical(hi$legacy_copy, ifelse(hi_final, "final", "interim")),
      "collect: a complete 'higher' cell is final, any other interim (legacy_copy)")
lf <- c(lasso = "lasso_nhanes_scenario_df.rds", oal = "oal_nhanes_scenario.rds")
leg <- vapply(names(lf), function(m) {   # final cells in results/legacy, others in results/legacy_interim
  file.path(cfg$results_dir, if (identical(hi$legacy_copy[hi$method == m], "final")) "legacy" else "legacy_interim",
            "simulations", m, "results", lf[[m]])
}, "")
check(all(file.exists(leg)) && all(file.exists(paste0(leg, ".REDUCED.txt"))),
      "collect: legacy file names written for the manuscript, marked REDUCED")
run(c("scripts/05_summarize.R", "higher"))   # collect was not final: an INTERIM summary
pf <- read.csv(file.path(cfg$results_dir, "summary", "performance_INTERIM.csv"))
check(!file.exists(file.path(cfg$results_dir, "summary", "performance.csv")) &&
        identical(names(pf)[1], "Campaign_Complete") && !any(pf$Campaign_Complete),
      "summary: interim after an incomplete collect, never written as performance.csv")
check(nrow(pf) == 11 && all(pf$n_rep == 3), "summary: 11 pipelines, 3 common replicates")
check("Crude (unadjusted)" %in% pf$Method, "summary includes the crude reference")
run(c("scripts/check_boot_quality.R", "all", "higher"), expect = c(0L, 5L))   # n_boot 3: one failed draw flags a row
bq <- read.csv(file.path(cfg$results_dir, "summary", "boot_quality.csv"))
check(nrow(bq) == 3 && setequal(bq$pipeline, c("OAL_IPTW", "GLiDeR", "HAL_GCOMP")) && all(bq$reduced) &&
        all(bq$min_required == 3) && all(bq$n_reps == 3), "bootstrap-quality check: three bootstrap pipelines, reduced settings marked")

cat("\n== empirical runner (crude, lasso) ==\n")
run(c("scripts/run_empirical.R", "crude"))
run(c("scripts/run_empirical.R", "lasso"))
e <- readRDS(file.path(cfg$results_dir, "empirical", "crude.rds"))$rows
check(abs(e$Estimate - 0.1325) < 0.0005, sprintf("empirical crude RD = %.4f (published check value 0.1325)", e$Estimate))
# resubmission: a valid result is kept and nothing is recomputed; an invalid one is archived, then recomputed
ef <- file.path(cfg$results_dir, "empirical", "crude.rds"); m0 <- file.info(ef)$mtime; h0 <- file_md5(ef)
run(c("scripts/run_empirical.R", "crude", "--check"))
o <- suppressWarnings(system2(rscript, c("scripts/run_empirical.R", "crude"), stdout = TRUE, stderr = TRUE))
check(is.null(attr(o, "status")) && any(grepl("already complete", o)) && !any(grepl("empirical analysis:", o)) &&
        identical(file.info(ef)$mtime, m0) && identical(file_md5(ef), h0),
      "empirical: a second job finds the valid result, recomputes nothing and leaves crude.rds untouched")
writeBin(as.raw(1:9), ef); hg <- file_md5(ef)
run(c("scripts/run_empirical.R", "crude", "--check"), expect = 4L)
run(c("scripts/run_empirical.R", "crude"))
arch <- list.files(file.path(cfg$results_dir, "empirical", "archived"), pattern = "^crude[.]", full.names = TRUE)
check(length(arch) == 1 && identical(file_md5(arch), hg) && identical(readRDS(ef)$rows$Estimate, e$Estimate),
      "empirical: an unreadable result is moved to archived/ (not overwritten) and recomputed identically")
run(c("scripts/06_time_records.R"), expect = 1L)   # must refuse reduced (smoke-test) results

cat("\n", if (n_fail == 0) "SMOKE TEST PASSED" else sprintf("SMOKE TEST FAILED (%d check(s))", n_fail), "\n", sep = "")
quit(status = if (n_fail == 0) 0 else 1)
