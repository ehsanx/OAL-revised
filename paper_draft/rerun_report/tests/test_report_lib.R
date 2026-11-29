# =============================================================================
# test_report_lib.R -- toy-data tests of the reporting layer.
#
#   Rscript paper_draft/rerun_report/tests/test_report_lib.R
#
# Synthetic data only: it never reads the snapshot or any production file. It
# reads the frozen arc_rerun/ files (md5-checked) and runs TEMPORARY COPIES of
# 05_summarize.R and check_boot_quality.R on a toy tree in tempdir(); nothing
# under arc_rerun/ is run in place or changed. Prints a pass count; exits 1 on
# any failure.
# =============================================================================

local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grepl("^--file=", a)])
  here <- if (length(f)) dirname(normalizePath(f[1], winslash = "/")) else normalizePath(".", winslash = "/")
  assign("TEST_DIR", here, envir = globalenv())
})
LIB_DIR <- dirname(TEST_DIR)
ARC <- normalizePath(file.path(LIB_DIR, "..", "..", "arc_rerun"), winslash = "/", mustWork = TRUE)
source(file.path(LIB_DIR, "report_lib.R"))
rr_init(ARC)
# The toy trees use n_sim = 12; FINAL otherwise needs the production 1000 (section 17 tests that).
options(rr.allow_test_nsim = TRUE)
perf <- load_reference_fun(file.path(ARC, "scripts", "05_summarize.R"), "perf")
TMP <- file.path(tempdir(), "rr_tests")
unlink(TMP, recursive = TRUE)
dir.create(TMP, recursive = TRUE)

PASS <- 0L; FAILED <- character(0)
check <- function(name, expr) {
  ok <- tryCatch(isTRUE(expr), error = function(e) { cat("  error in [", name, "]: ", conditionMessage(e), "\n", sep = ""); FALSE })
  if (ok) PASS <<- PASS + 1L else { FAILED <<- c(FAILED, name); cat("FAIL:", name, "\n") }
  invisible(ok)
}
near <- function(a, b, tol = 1e-12) isTRUE(all.equal(as.numeric(a), as.numeric(b), tolerance = tol, check.attributes = FALSE))
errors_with <- function(expr, pattern) {
  m <- tryCatch({ force(expr); "" }, error = function(e) conditionMessage(e))
  nzchar(m) && grepl(pattern, m)
}
section <- function(x) cat("--", x, "\n")

SCEN <- RR$scenarios; METH <- RR$methods
DESIGN <- list(higher = c(crude_bias = 0.08101, gcomp = 0.00243, iptw = 0.00224, aipw = 0.00216),
               lowerExp = c(crude_bias = 0.09750, gcomp = 0.00257, iptw = 0.00357, aipw = 0.00224),
               lowerOut = c(crude_bias = 0.05439, gcomp = 0.00143, iptw = 0.00163, aipw = 0.00136))
Z <- qnorm(0.975)

# ---- toy data -------------------------------------------------------------------------

# One cell: rows (as 04_collect.R binds them), boot draws by Data_ID, ps_diag rows.
# ok_override: named list rep -> number of successful draws for the bootstrap row.
toy_cell <- function(m, s, n_sim, n_boot = 200L, ok_override = NULL) {
  pp <- RR_PIPELINES[RR_PIPELINES$Method_Family == m, ]
  sid <- match(s, SCEN); mid <- match(m, METH)
  bias0 <- c(crude = 0.08, lasso = 0.01, cclasso = 0.006, oal = 0.003, glider = 0.004, hal = 0.002)[[m]]
  rows <- list(); boot <- list(); psd <- list()
  for (r in seq_len(n_sim)) {
    set.seed(100000L * mid + 1000L * sid + r)
    for (k in seq_len(nrow(pp))) {
      est <- bias0 * (1 + 0.2 * k) + rnorm(1, 0, 0.015)
      se <- 0.015 * runif(1, 0.8, 1.25)
      row <- list(Data_ID = r, Scenario = s, Method = pp$Pipeline[k], Method_ID = pp$Method_ID[k], Estimate = est,
                  SE = se, CI.Lower = est - Z * se, CI.Upper = est + Z * se, CI.Type = pp$CI_Type[k],
                  Wald.Lower = 0, Wald.Upper = 0, Computation_Time_sec = round(runif(1, 1, 500), 3))
      if (pp$CI_Type[k] == "wald-sandwich") { row$CI.Lower <- est - 1.96 * se; row$CI.Upper <- est + 1.96 * se }
      if (pp$CI_Type[k] == "percentile-bootstrap") {
        d <- rnorm(n_boot, est, se * runif(1, 0.9, 1.1))
        nok <- if (!is.null(ok_override[[as.character(r)]])) ok_override[[as.character(r)]] else n_boot - rbinom(1, 2, 0.3)
        if (nok < n_boot) d[seq_len(n_boot - nok)] <- NA
        okd <- d[!is.na(d)]
        row$SE <- sd(okd)
        q <- quantile(okd, c(0.025, 0.975), names = FALSE)
        row$CI.Lower <- q[1]; row$CI.Upper <- q[2]
        row$N_Successful_Boots <- length(okd); row$N_Boot_Errors <- n_boot - length(okd)
        row$Boot_First_Error <- if (nok < n_boot) "toy error" else NA_character_
        row$Boot_Resumed_From <- if (r == 2) 41L else NA_integer_
        boot[[as.character(r)]] <- d
      }
      row$Wald.Lower <- row$Estimate - Z * row$SE
      row$Wald.Upper <- row$Estimate + Z * row$SE
      row$True_RD <- 0; row$SATE_RD <- 0
      rows[[length(rows) + 1]] <- as.data.frame(row, stringsAsFactors = FALSE)
    }
    for (pm in RR_PS_MODELS$PS_model[RR_PS_MODELS$Method_Family == m]) {
      p <- data.frame(Data_ID = r, PS_model = pm, min = runif(1, 0.005, 0.02), p01 = 0.03, p05 = 0.06, median = 0.27,
                      p95 = 0.65, p99 = 0.8, max = runif(1, 0.9, 0.99), min_among_treated = 0.04,
                      max_among_control = 0.9, frac_at_lower = if (r %% 3 == 0) 0.001 else 0, frac_at_upper = 0,
                      max_weight = runif(1, 5, 150), ess_treated = runif(1, 500, 1500),
                      ess_control = runif(1, 2000, 3000), stringsAsFactors = FALSE)
      if (m == "lasso") { p$frac_raw_below_bound <- p$frac_at_lower; p$frac_raw_above_bound <- 0 }
      psd[[length(psd) + 1]] <- p
    }
    # SA7 columns (the earlier HAL specification), drawn after every other draw of the replicate so no other toy
    # value changes: the 2025 G-computation is exactly 0 in every third replicate; in replicate 5
    # the penalized fit "failed" (both 2025 values NA, an error message on the HAL_GCOMP row).
    if (m == "hal") {
      g <- length(rows) - 1L; t <- length(rows)
      fail <- r == 5
      rows[[g]]$GCOMP_PenalizedA_Estimate <- if (fail) NA_real_ else if (r %% 3 == 0) 0 else
        0.5 * rows[[g]]$Estimate + rnorm(1, 0, 0.003)
      rows[[g]]$GCOMP_PenalizedA_Error <- if (fail) "toy penalized fit error" else NA_character_
      rows[[t]]$TMLE_PenalizedQ_Estimate <- if (fail) NA_real_ else rows[[t]]$Estimate + rnorm(1, 0, 0.002)
      rows[[t]]$TMLE_PenalizedQ_SE <- if (fail) NA_real_ else rows[[t]]$SE * runif(1, 0.95, 1.05)
    }
  }
  list(rows = rr_bind(rows), boot = if (length(boot)) boot else NULL, psdiag = rr_bind(psd))
}

meta_for <- function(m, s, r) {
  list(method = m, scenario = s, rep = as.integer(r), analysis_seed = 1L, elapsed_sec = 1, reduced = FALSE,
       n_boot = 200L, hal_unpenalize_A = TRUE, tmle_target_gwt = TRUE, code_md5 = paste0("code_", m),
       data_md5 = sprintf("data_%s_%04d", s, r), truth_md5 = sprintf("truth_%s_%04d", s, r),
       dgp_md5 = paste0("dgp_", s), row_problems = "",
       session = list(R = "4.4.0", packages = c(tmle = "2.1.1", glmnet = "5.0"), host = "toy", slurm_job = "1"))
}

write_combined <- function(dir, cells) {
  d <- file.path(dir, "results", "combined")
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  for (s in names(cells)) for (m in names(cells[[s]])) {
    x <- cells[[s]][[m]]
    if (is.null(x$rows)) next
    saveRDS(x$rows, file.path(d, sprintf("%s_%s.rds", m, s)))
    if (!is.null(x$boot)) saveRDS(x$boot, file.path(d, sprintf("%s_%s_boot.rds", m, s)))
    if (!is.null(x$psdiag)) saveRDS(x$psdiag, file.path(d, sprintf("%s_%s_psdiag.rds", m, s)))
  }
}

write_raw <- function(dir, cells) {
  for (s in names(cells)) for (m in names(cells[[s]])) {
    x <- cells[[s]][[m]]
    d <- file.path(dir, "results", "raw", m, s)
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
    for (r in sort(unique(x$rows$Data_ID))) {
      rows <- x$rows[x$rows$Data_ID == r, , drop = FALSE]
      rows <- rows[, colSums(!is.na(rows)) > 0 | names(rows) %in% c("Estimate", "SE"), drop = FALSE]
      p <- x$psdiag[x$psdiag$Data_ID == r, setdiff(names(x$psdiag), "Data_ID"), drop = FALSE]
      ex <- list(ps_diag = p)
      if (!is.null(x$boot)) ex$boot_draws <- x$boot[[as.character(r)]]
      saveRDS(list(rows = rows, extras = ex, meta = meta_for(m, s, r)), file.path(d, sprintf("rep_%04d.rds", r)))
    }
  }
}

write_design <- function(dir, cells, n_sim) {
  dd <- file.path(dir, "data", "dgp")
  dir.create(dd, recursive = TRUE, showWarnings = FALSE)
  rep_lines <- c("DGP report  (toy)", "anchor n = 7585", "")
  chk <- c("DGP gate report (toy)", "Current gate status (authoritative; the sections below are the latest check of each scenario):")
  for (s in SCEN) {
    D <- DESIGN[[s]]
    crude <- cells[[s]]$crude$rows
    set.seed(match(s, SCEN))
    orc <- data.frame(rep = seq_len(n_sim), oracle_gcomp = rnorm(n_sim, 0, 0.01), oracle_iptw = rnorm(n_sim, 0.001, 0.012),
                      crude = crude$Estimate[match(seq_len(n_sim), crude$Data_ID)], true_RD = 0)
    saveRDS(orc, file.path(dd, paste0("oracle_", s, ".rds")))
    mf <- data.frame(scenario = s, rep = seq_len(n_sim), seed = seq_len(n_sim), n = 4500L, prev_A = 0.3, prev_Y = 0.3,
                     SATE_RD = 0, crude_RD = orc$crude, auc_true_ps = 0.75,
                     data_md5 = sprintf("data_%s_%04d", s, seq_len(n_sim)),
                     truth_md5 = sprintf("truth_%s_%04d", s, seq_len(n_sim)), stringsAsFactors = FALSE)
    md <- file.path(dir, "data", "sim", s)
    dir.create(md, recursive = TRUE, showWarnings = FALSE)
    saveRDS(mf, file.path(md, "manifest.rds"))
    saveRDS(list(truth = list(RD = 0), scenario = list(label = s),
                 floor = list(bias_gcomp = D[["gcomp"]], bias_iptw = D[["iptw"]], bias_aipw = D[["aipw"]],
                              labs_bias_gcomp = 0, labs_bias_iptw = 0, labs_bias_aipw = 0),
                 expected = list(crude_bias = D[["crude_bias"]], crude_RD = D[["crude_bias"]])),
            file.path(dd, paste0("dgp_", s, ".rds")))
    writeLines(c(paste0("dgp_md5=dgp_", s), paste0("manifest_md5=", unname(tools::md5sum(file.path(md, "manifest.rds")))),
                 paste0("replicates=", n_sim), "time=2026-10-07 16:53:46"), file.path(dd, paste0("GATE_PASSED_", s)))
    rep_lines <- c(rep_lines, sprintf("== %s (%s) ==", s, s),
                   sprintf("  expected crude RD = %.5f  => expected crude (confounding) bias = +%.5f", D[["crude_bias"]], D[["crude_bias"]]),
                   sprintf("  bias floor after screening (63 of 94 count proxies survive in a typical replicate): g-comp +%.5f, IPTW +%.5f, AIPW +%.5f",
                           D[["gcomp"]], D[["iptw"]], D[["aipw"]]),
                   "  same floor if the working models also had the six lab transforms l1-l6: g-comp +0.00001, IPTW +0.00001, AIPW +0.00001", "")
    chk <- c(chk, sprintf("  %-9s gated", s))
  }
  chk <- c(chk, "  nonnull   no DGP", "", "== higher (Higher prevalence): toy ==", "  H0   toy   PASS")
  writeLines(rep_lines, file.path(dd, "dgp_report.txt"))
  writeLines(chk, file.path(dd, "dgp_check_report.txt"))
}

status_rows <- function(cells, n_sim) {
  out <- list()
  for (s in SCEN) for (m in METH) {
    x <- cells[[s]][[m]]
    rows <- x$rows
    done <- if (is.null(rows)) integer(0) else sort(unique(rows$Data_ID))
    bad <- if (is.null(rows)) logical(0) else !is.finite(rows$Estimate) | !is.finite(rows$SE)
    miss <- setdiff(seq_len(n_sim), done)
    br <- if (is.null(rows)) NULL else rows[rows$CI.Type == "percentile-bootstrap", , drop = FALSE]
    out[[length(out) + 1]] <- data.frame(
      method = m, scenario = s, expected = n_sim, done = length(done), done_row_errors = length(unique(rows$Data_ID[bad])),
      error = 0L, missing = length(miss), first_missing = if (is.null(rows)) "1-..." else paste(head(miss, 10), collapse = ","),
      nonfinite_rows = if (any(bad)) paste(sprintf("%s: %d", names(table(rows$Method[bad])), as.integer(table(rows$Method[bad]))), collapse = "; ") else "",
      error_messages = "", warnings = if (is.null(rows)) "never started" else "",
      row_error_reps = paste(head(sort(unique(rows$Data_ID[bad])), 10), collapse = ","),
      boot_reps_below_90pct = if (is.null(br) || !nrow(br)) NA_integer_ else length(unique(br$Data_ID[is.na(br$N_Successful_Boots) | br$N_Successful_Boots < 180])),
      error_known = 0L, legacy_copy = if (is.null(rows)) "none" else if (!length(miss) && !any(bad)) "final" else "interim",
      stringsAsFactors = FALSE)
  }
  do.call(rbind, out)
}

write_collect <- function(dir, cells, n_sim, exit = 0L, verdict = "COMPLETE", methods = METH, st = NULL) {
  d <- file.path(dir, "results", "combined")
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  if (is.null(st)) st <- status_rows(cells, n_sim)
  write.csv(st, file.path(d, "collect_status.csv"), row.names = FALSE)
  writeLines(c(paste0("exit=", exit), paste0("verdict=", verdict), paste0("methods=", paste(methods, collapse = ",")),
               paste0("scenarios=", paste(SCEN, collapse = ",")), paste0("n_sim=", n_sim), "time=2026-11-01 10:00:00 PDT"),
             file.path(d, "collect_result.txt"))
}

write_equivalence <- function(dir) {
  writeLines(c("date=2026-10-07", "host=toy", "n=1200", "setup_md5=x", sprintf("method=%s code_md5=code_%s", METH, METH)),
             file.path(dir, "results", "EQUIVALENCE_PASSED"))
}

# Empirical per-method results; est: named estimates by pipeline; times: Pipeline_Time_sec by pipeline
write_empirical <- function(dir, est = NULL, times = NULL, methods = METH) {
  d <- file.path(dir, "results", "empirical")
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  for (m in methods) {
    x <- toy_cell(m, "higher", 1L)
    r <- x$rows[, setdiff(names(x$rows), c("Data_ID", "Scenario", "True_RD", "SATE_RD")), drop = FALSE]
    if (!is.null(est)) r$Estimate <- est[r$Method]
    r$Wald.Lower <- r$Estimate - Z * r$SE; r$Wald.Upper <- r$Estimate + Z * r$SE
    if (m %in% c("lasso", "cclasso")) {
      r$Estimator_Time_sec <- 1; r$Shared_Time_sec <- 2
      r$Pipeline_Time_sec <- if (is.null(times)) 3 else times[r$Method]
    } else if (!is.null(times)) r$Computation_Time_sec <- times[r$Method]
    saveRDS(list(rows = r, extras = list(), meta = list(method = m, n = 7585L, seed = 12345L, elapsed_sec = 1,
                                                          reduced = FALSE, n_boot = 200L, cpus = "1", resumed = FALSE,
                                                          hal_unpenalize_A = TRUE, tmle_target_gwt = TRUE,
                                                          code_md5 = paste0("code_", m), driver_md5 = "drv",
                                                          session = list(host = "se-toy"))),
            file.path(d, paste0(m, ".rds")))
  }
}

toy_cells <- function(n_sim, ok_override = list(oal = list(higher = list("4" = 179L)))) {
  cells <- list()
  for (s in SCEN) for (m in METH) cells[[s]][[m]] <- toy_cell(m, s, n_sim, ok_override = ok_override[[m]][[s]])
  cells
}

build_tree <- function(dir, cells, n_sim, raw = TRUE) {
  unlink(dir, recursive = TRUE)
  dir.create(dir, recursive = TRUE)
  write_combined(dir, cells)
  if (raw) write_raw(dir, cells)
  write_design(dir, cells, n_sim)
  write_collect(dir, cells, n_sim)
  write_equivalence(dir)
  write_empirical(dir)
  invisible(dir)
}

# Run a TEMPORARY COPY of a frozen bundle script on a toy tree (never the bundle itself)
BUNDLE <- file.path(TMP, "bundle_copy")
run_copy <- function(tree, script, args = character(0), env = character(0)) {
  if (!dir.exists(BUNDLE)) {
    dir.create(file.path(BUNDLE, "scripts"), recursive = TRUE)
    file.copy(file.path(ARC, "R"), BUNDLE, recursive = TRUE)
    file.copy(file.path(ARC, "config"), BUNDLE, recursive = TRUE)
    file.copy(file.path(ARC, "scripts", c("05_summarize.R", "check_boot_quality.R")), file.path(BUNDLE, "scripts"))
  }
  old <- setwd(BUNDLE); on.exit(setwd(old), add = TRUE)
  ev <- c(OALR_RESULTS_DIR = file.path(tree, "results"), OALR_DGP_DIR = file.path(tree, "data", "dgp"),
          OALR_DATA_DIR = file.path(tree, "data", "sim"), env)
  do.call(Sys.setenv, as.list(ev))
  on.exit(Sys.unsetenv(names(ev)), add = TRUE)
  out <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), c(file.path("scripts", script), args),
                                  stdout = TRUE, stderr = TRUE))
  st <- attr(out, "status")
  list(status = if (is.null(st)) 0L else as.integer(st), out = out)
}

copy_tree <- function(src, dst) {
  unlink(dst, recursive = TRUE)
  dir.create(dst, recursive = TRUE)
  file.copy(list.files(src, full.names = TRUE), dst, recursive = TRUE)
  invisible(dst)
}

set_kv <- function(file, key, value) {
  x <- readLines(file, warn = FALSE)
  i <- grepl(paste0("^", key, "="), x)
  x[i] <- paste0(key, "=", value)
  if (!any(i)) x <- c(x, paste0(key, "=", value))
  writeLines(x, file)
}

# A summary consistent with the current combined files (what 05_summarize.R writes; T2
# shows rr_reproduce_05 equals the real script on the base tree)
regen_summary <- function(dir, n_sim) {
  inp <- rr_read_inputs(dir, "combined", n_sim = n_sim)
  tab <- rr_reproduce_05(inp)
  d <- file.path(dir, "results", "summary")
  dir.create(d, showWarnings = FALSE)
  write.csv(tab, file.path(d, "performance.csv"), row.names = FALSE)
  saveRDS(tab, file.path(d, "performance.rds"))
  cr <- inp$collect$result
  writeLines(c("summary=FINAL", "why_interim=", paste0("scenarios=", paste(SCEN, collapse = ",")),
               "common_set=per scenario", "OALR_ALLOW_MISSING=", "pipelines_left_out=",
               paste0("collect_", names(cr), "=", cr), "written=toy"), file.path(d, "performance_info.txt"))
}

# boot_quality.csv by hand from the combined rows (check_boot_quality.R's formulas),
# keeping the empirical rows of an existing file
regen_bq <- function(dir) {
  f <- file.path(dir, "results", "summary", "boot_quality.csv")
  old <- read.csv(f, stringsAsFactors = FALSE, colClasses = c(flagged_ids = "character", n_boot = "character", min_required = "character"))
  out <- list()
  for (s in SCEN) for (m in c("oal", "glider", "hal")) {
    p <- file.path(dir, "results", "combined", sprintf("%s_%s.rds", m, s))
    if (!file.exists(p)) next
    r <- readRDS(p); r <- r[r$CI.Type == "percentile-bootstrap", ]
    fl <- is.na(r$N_Successful_Boots) | r$N_Successful_Boots < 180
    ok0 <- ifelse(is.na(r$N_Successful_Boots), 0, r$N_Successful_Boots)
    out[[length(out) + 1]] <- data.frame(scenario = s, method = m, pipeline = r$Method[1], n_reps = nrow(r), n_boot = "200",
                                         min_required = "180", n_flagged = sum(fl), min_successful = min(r$N_Successful_Boots, na.rm = TRUE),
                                         failed_draws_pct = round(100 * sum(200 - ok0) / (200 * nrow(r)), 3),
                                         sum_boot_errors = sum(r$N_Boot_Errors, na.rm = TRUE), reduced = FALSE, n_unreadable = 0L,
                                         flagged_ids = paste(sort(r$Data_ID[fl]), collapse = ","), stringsAsFactors = FALSE)
  }
  write.csv(rbind(do.call(rbind, out), old[old$scenario == "empirical", names(out[[1]])]), f, row.names = FALSE)
}

build <- function(dir, route = "combined", n_sim = N, ...) rr_build(rr_read_inputs(dir, route, n_sim = n_sim), ...)
has_reason <- function(res, pattern) any(grepl(pattern, res$reasons))

N <- 12L

# =============================================================================
section("1. perf() loader and hand checks")
f05 <- file.path(ARC, "scripts", "05_summarize.R")
pf <- load_reference_fun(f05, "perf", RR$ref_md5[["scripts/05_summarize.R"]])
check("perf found at lines 49-70", identical(as.integer(attr(pf, "lines")), c(49L, 70L)))
check("perf returns the 17 reference columns", identical(names(pf(1:3 / 10, rep(0.1, 3), -1, 1, -1, 1, 0)), RR_PERF_COLS))
tampered <- file.path(TMP, "05_tampered.R")
writeLines(c(readLines(f05), "# changed"), tampered)
check("a file whose md5 differs is refused", errors_with(load_reference_fun(tampered, "perf", RR$ref_md5[["scripts/05_summarize.R"]]), "md5"))
check("perf() resolves sd/var from stats, not from a global sd() of a knit session", local({
  assign("sd", function(x, ...) 999, envir = globalenv())
  tryCatch({
    pg <- load_reference_fun(f05, "perf", RR$ref_md5[["scripts/05_summarize.R"]])
    near(pg(c(0.1, 0.3), c(0.1, 0.1), -1, 1, -1, 1, 0)$EmpSE, stats::sd(c(0.1, 0.3)))
  }, finally = rm("sd", envir = globalenv()))
}))
check("rr_init refuses a bundle with a changed reference file", {
  fake <- file.path(TMP, "fake_arc")
  dir.create(file.path(fake, "scripts"), recursive = TRUE); dir.create(file.path(fake, "R"))
  for (k in names(RR$ref_md5)) file.copy(file.path(ARC, k), file.path(fake, k))
  writeLines(c(readLines(file.path(fake, "R", "utils.R")), "# x"), file.path(fake, "R", "utils.R"))
  ok <- errors_with(rr_init(fake), "md5")
  rr_init(ARC)
  ok
})
est <- c(0.1, -0.2, 0.05, 0.3, 0); se <- c(0.1, 0.2, 0.15, 0.1, 0.12)
p <- pf(est, se, est - Z * se, est + Z * se, est - Z * se, est + Z * se, 0)
emp <- sd(est); mod <- sqrt(mean(se^2))
check("Bias, Bias_MCSE", near(p$Bias, mean(est)) && near(p$Bias_MCSE, emp / sqrt(5)))
check("EmpSE, EmpSE_MCSE (Morris Table 6)", near(p$EmpSE, emp) && near(p$EmpSE_MCSE, emp / sqrt(8)))
check("RMSE, ModSE, RelErr", near(p$RMSE, sqrt(mean(est^2))) && near(p$ModSE, mod) && near(p$RelErr_ModSE_pct, 100 * (mod / emp - 1)))
check("RelErr MCSE formula", near(p$RelErr_ModSE_MCSE, 100 * (mod / emp) * sqrt(var(se^2) / (4 * 5 * mod^4) + 1 / 8)))
cv <- mean(est - Z * se <= 0 & 0 <= est + Z * se)
check("coverage and its MCSE", near(p$Cov_Own, 100 * cv) && near(p$Cov_Own_MCSE, 100 * sqrt(cv * (1 - cv) / 5)))
p2 <- pf(c(0, 0.5), c(0.1, 0.1), c(0, 0.4), c(0.2, 0.6), c(-0.2, 0.3), c(0.2, 0.7), 0)
check("a bound at the truth covers; Bound_At_Truth and Exactly_Truth 50%",
      near(p2$Cov_Own, 50) && near(p2$Bound_At_Truth_pct, 50) && near(p2$Exactly_Truth_pct, 50))

# =============================================================================
section("2. layer metrics equal perf(); reproduction regression against a copy of 05_summarize.R")
cells <- toy_cells(N)
BASE <- file.path(TMP, "final_tree")
build_tree(BASE, cells, N)
r05 <- run_copy(BASE, "05_summarize.R")
check("copy of 05_summarize.R ran on the toy tree", r05$status == 0L && file.exists(file.path(BASE, "results", "summary", "performance.csv")))
rbq <- run_copy(BASE, "check_boot_quality.R", c("all", "all", "--empirical"))
check("copy of check_boot_quality.R ran (exit 5: one flagged row)", rbq$status == 5L && file.exists(file.path(BASE, "results", "summary", "boot_quality.csv")))
perf_csv <- read.csv(file.path(BASE, "results", "summary", "performance.csv"), stringsAsFactors = FALSE)
inp0 <- rr_read_inputs(BASE, "combined", n_sim = N)
rep0 <- rr_reproduce_05(inp0)
cc <- rr_crosscheck(rep0, perf_csv)
check("rr_reproduce_05 equals 05_summarize.R's performance.csv (1e-12)", cc$ok)
check("... and its performance.rds exactly", rr_crosscheck(rep0, readRDS(file.path(BASE, "results", "summary", "performance.rds")), tol = 0)$ok)
res0 <- rr_build(inp0)
m0 <- res0$tables$metrics
map <- c(n_common = "n_rep", n_rep_all = "n_rep_all", Bias = "Bias", Bias_MCSE = "Bias_MCSE", EmpSE = "EmpSE",
         EmpSE_MCSE = "EmpSE_MCSE", RMSE = "RMSE", ModSE_all = "ModSE", RelErr_ModSE_pct_all = "RelErr_ModSE_pct",
         RelErr_ModSE_MCSE_all = "RelErr_ModSE_MCSE", Cov_Own_all = "Cov_Own", Cov_Own_MCSE_all = "Cov_Own_MCSE",
         Cov_Wald_all = "Cov_Wald", Cov_Wald_MCSE_all = "Cov_Wald_MCSE", Bound_At_Truth_pct = "Bound_At_Truth_pct",
         Exactly_Truth_pct = "Exactly_Truth_pct", Reject_Null_Wald_pct = "Reject_Null_Wald_pct",
         Cov_Own_type6_all = "Cov_Own_type6", Floor_gcomp = "Floor_gcomp", Floor_iptw = "Floor_iptw",
         Floor_aipw = "Floor_aipw", Median_Time_sec = "Median_Time_sec")
k0 <- match(paste(perf_csv$Scenario, perf_csv$Method), paste(m0$Scenario, m0$Pipeline))
check("metrics.csv has every performance.csv row", !anyNA(k0))
for (k in names(map)) {
  check(paste0("metrics$", k, " == performance.csv$", map[[k]]),
        near(m0[[k]][k0], perf_csv[[map[[k]]]], 1e-12) || all(is.na(m0[[k]][k0]) == is.na(perf_csv[[map[[k]]]])) &&
          near(m0[[k]][k0][!is.na(m0[[k]][k0])], perf_csv[[map[[k]]]][!is.na(perf_csv[[map[[k]]]])], 1e-12))
}
# rr_block against perf() on a hand-selected subset (no flagged rows: Q set = C)
d <- cells$higher$lasso$rows; d <- d[d$Method == "LASSO_TMLE (mse)" & d$Data_ID %in% 2:9, ]
b <- rr_block(d, 0)
pd <- pf(d$Estimate, d$SE, d$CI.Lower, d$CI.Upper, d$Wald.Lower, d$Wald.Upper, 0)
check("rr_block shared columns equal perf() on the subset",
      near(b$Bias, pd$Bias) && near(b$EmpSE, pd$EmpSE) && near(b$RMSE, pd$RMSE) && near(b$Cov_Own, pd$Cov_Own) &&
        near(b$Cov_Wald, pd$Cov_Wald) && near(b$RelErr_ModSE_pct, pd$RelErr_ModSE_pct) && near(b$ModSE, pd$ModSE) &&
        b$n == 8 && b$n_Q1 == 8 && is.na(b$n_flagged))

# =============================================================================
section("3. MCSE formulas on hand-computed cases")
check("percentage MCSE 100 sqrt(p(1-p)/n)", near(rr_pct_mcse(90, 100), 3) && near(rr_pct_mcse(50, 25), 10))
check("p = 100% gives MCSE 0", identical(rr_pct_mcse(100, 50), 0))
check("RMSE MCSE, delta method on Morris's MSE MCSE", near(rr_rmse_mcse(c(1, 2, 3, 4)), sqrt(129 / 12) / (2 * sqrt(7.5))))
b3 <- rr_block(d, 0)
check("Reject_Null_Wald MCSE", near(b3$Reject_Null_Wald_MCSE, rr_pct_mcse(b3$Reject_Null_Wald_pct, 8)))
check("bias-eliminated coverage MCSE", near(b3$Cov_BE_Own_MCSE, rr_pct_mcse(b3$Cov_BE_Own, 8)))

# =============================================================================
section("4. rule Q1: flagged rows keep their estimates, leave coverage and SE accuracy")
q <- cells$lowerOut$oal
qr <- q$rows[q$rows$Data_ID <= 10, ]
qr$N_Successful_Boots[qr$Data_ID == 3] <- 179L
qr$N_Successful_Boots[qr$Data_ID == 7] <- NA
qr$N_Boot_Errors[qr$Data_ID == 3] <- 21L
bq4 <- rr_block(qr, 0, q$boot, is_boot = TRUE)
keep <- !qr$Data_ID %in% c(3, 7)
pq <- pf(qr$Estimate[keep], qr$SE[keep], qr$CI.Lower[keep], qr$CI.Upper[keep], qr$Wald.Lower[keep], qr$Wald.Upper[keep], 0)
check("flagged rows stay in Bias/EmpSE/RMSE (n = 10)", bq4$n == 10 && near(bq4$Bias, mean(qr$Estimate)) && near(bq4$EmpSE, sd(qr$Estimate)) &&
        near(bq4$RMSE, sqrt(mean(qr$Estimate^2))))
check("flagged rows (179 draws, NA count) leave coverage: n_Q1 = 8", bq4$n_Q1 == 8 && identical(bq4$flagged_ids, "3,7") && bq4$n_flagged == 2)
check("Cov_Own, Cov_Wald on the Q1-reduced set", near(bq4$Cov_Own, pq$Cov_Own) && near(bq4$Cov_Wald, pq$Cov_Wald))
check("ModSE and EmpSE of RelErr both on the Q1-reduced set", near(bq4$ModSE, pq$ModSE) && near(bq4$EmpSE_Q1, pq$EmpSE) &&
        near(bq4$RelErr_ModSE_pct, pq$RelErr_ModSE_pct) && near(bq4$RelErr_ModSE_MCSE, pq$RelErr_ModSE_MCSE))
check("type-6 on the Q1-reduced set", bq4$n_type6 == 8)
check("*_all columns keep flagged rows (05_summarize.R)", near(bq4$Cov_Own_all, pf(qr$Estimate, qr$SE, qr$CI.Lower, qr$CI.Upper, qr$Wald.Lower, qr$Wald.Upper, 0)$Cov_Own))
qc <- rr_q1_counts(qr, TRUE)
ok0 <- ifelse(is.na(qr$N_Successful_Boots), 0, qr$N_Successful_Boots)
hand_bq <- data.frame(n_flagged = 2L, min_successful = min(qr$N_Successful_Boots, na.rm = TRUE),
                      failed_draws_pct = round(100 * sum(200 - ok0) / sum(rep(200, 10)), 3),
                      sum_boot_errors = sum(qr$N_Boot_Errors, na.rm = TRUE))
check("Q1 counts equal a hand-built boot_quality.csv row",
      qc$Q1_n_flagged_all == hand_bq$n_flagged && qc$Q1_min_successful == hand_bq$min_successful &&
        near(round(qc$Q1_failed_draws_pct, 3), hand_bq$failed_draws_pct) && qc$Q1_sum_boot_errors == hand_bq$sum_boot_errors)
check("need_ok(200) = 180 from check_boot_quality.R", rr_need_ok(200) == 180)
check("Q1 flag ignores non-bootstrap rows", !any(rr_q1_flag(cells$higher$hal$rows[cells$higher$hal$rows$Method == "HAL_TMLE", ])))

# =============================================================================
section("5. type-6 and bias-eliminated coverage")
dr <- list("1" = as.numeric(1:200), "2" = c(5, rep(NA, 199)), "3" = as.numeric(1:200))
check("type-6 quantiles of 1:200 are 5.025 and 195.975 (type 7: 5.975)",
      near(quantile(1:200, 0.025, type = 6, names = FALSE), 5.025) && near(quantile(1:200, 0.025, type = 7, names = FALSE), 5.975))
t6a <- rr_type6(c(1, 2, 3), dr, 5.0)
t6b <- rr_type6(c(1, 2, 3), dr, 5.03)
check("a replicate with fewer than 2 draws leaves n_type6", t6a$n == 2 && t6b$n == 2)
check("type-6 coverage at known quantiles", near(t6a$cov, 0) && near(t6b$cov, 100))
check("bias-eliminated coverage covers mean(est)", near(rr_be_cov(c(-1, 0.5, 2), c(1, 1.5, 3), c(0, 1, 2.5)), 100 / 3))
# paired coverage differences (categories; review 2026-10-12): per-replicate indicators, in the order of ids
check("type-6 indicator per replicate, NA where fewer than 2 draws", identical(t6a$ind, c(FALSE, NA, FALSE)) &&
        identical(t6b$ind, c(TRUE, NA, TRUE)))
pcd <- rr_paired_cov_diff(c(TRUE, TRUE, FALSE, TRUE), c(TRUE, FALSE, FALSE, FALSE))
check("paired coverage difference: d = 100 (a - b) = (0, 100, 0, 100): mean 50, MCSE sd(d)/sqrt(4)",
      near(pcd[1], 50) && near(pcd[2], sqrt(sum((c(0, 100, 0, 100) - 50)^2) / 3) / 2))
check("paired coverage difference drops NA pairs; one pair has no MCSE",
      identical(rr_paired_cov_diff(c(TRUE, NA), c(FALSE, TRUE)), c(100, NA_real_)) &&
        identical(rr_paired_cov_diff(logical(0), logical(0)), c(NA_real_, NA_real_)))
c7q <- qr$CI.Lower[keep] <= 0 & 0 <= qr$CI.Upper[keep]
mq <- mean(qr$Estimate[keep]); cbq <- qr$CI.Lower[keep] <= mq & mq <= qr$CI.Upper[keep]
c6q <- rr_type6(qr$Data_ID[keep], q$boot, 0)$ind
check("rr_block: Cov_BE_Diff = Cov_BE_Own - Cov_Own on Q, MCSE of the paired indicator difference",
      near(bq4$Cov_BE_Diff, bq4$Cov_BE_Own - bq4$Cov_Own) && near(bq4$Cov_BE_Diff, 100 * mean(cbq - c7q)) &&
        near(bq4$Cov_BE_Diff_MCSE, sd(100 * (cbq - c7q)) / sqrt(8)))
check("rr_block: Cov_type6_Diff = type-6 minus own coverage on the type-6 replicates, paired MCSE",
      near(bq4$Cov_type6_Diff, bq4$Cov_Own_type6 - bq4$Cov_Own) && near(bq4$Cov_type6_Diff, 100 * mean(c6q - c7q)) &&
        near(bq4$Cov_type6_Diff_MCSE, sd(100 * (c6q - c7q)) / sqrt(8)))
check("rr_block: no type-6 difference for a non-bootstrap pipeline", is.na(b3$Cov_type6_Diff) && is.na(b3$Cov_type6_Diff_MCSE) &&
        near(b3$Cov_BE_Diff, b3$Cov_BE_Own - b3$Cov_Own))

# =============================================================================
section("6. RMSE, PCBR and spread MCSEs: direct formulas and the jackknife (n = 400)")
set.seed(42); n6 <- 400
ec <- 0.08 + rnorm(n6, 0, 0.015)
ea <- 0.010 + 0.3 * (ec - 0.08) + rnorm(n6, 0, 0.012)
eb <- -0.004 + 0.2 * (ec - 0.08) + rnorm(n6, 0, 0.010)
jk <- function(x, stat) { th <- vapply(seq_along(x), function(i) stat(-i), 1); sqrt((length(x) - 1) / length(x) * sum((th - mean(th))^2)) }
pc <- rr_pcbr(ea, ec, 0)
R <- mean(ea) / mean(ec)
check("PCBR and its MCSE: direct formula", near(pc$PCBR, 100 * (1 - R)) &&
        near(pc$PCBR_MCSE, 100 * sd(ea - R * ec) / (sqrt(n6) * abs(mean(ec)))))
j_pcbr <- jk(ea, function(i) 100 * (1 - mean(ea[i]) / mean(ec[i])))
check("PCBR MCSE within 10% of the jackknife", abs(pc$PCBR_MCSE / j_pcbr - 1) < 0.10)
j_rmse <- jk(ea, function(i) sqrt(mean(ea[i]^2)))
check("RMSE MCSE within 10% of the jackknife", abs(rr_rmse_mcse(ea) / j_rmse - 1) < 0.10)
sp <- rr_spread(list(A = ea, B = eb), ec, 0)
S <- (mean(ea) - mean(eb)) / mean(ec)
check("spread S, its ends and PCBR range", sp$Pipeline_Rmax == "A" && sp$Pipeline_Rmin == "B" && near(sp$S, S) &&
        near(sp$PCBR_min, 100 * (1 - mean(ea) / mean(ec))) && near(sp$PCBR_max, 100 * (1 - mean(eb) / mean(ec))))
check("spread MCSE: direct formula", near(sp$S_MCSE, sd((ea - eb) - S * ec) / (sqrt(n6) * abs(mean(ec)))))
j_s <- jk(ea, function(i) (mean(ea[i]) - mean(eb[i])) / mean(ec[i]))
check("spread MCSE within 10% of the jackknife (a, b fixed)", abs(sp$S_MCSE / j_s - 1) < 0.10)

# =============================================================================
section("7. paired MCSEs (PD7)")
pr <- rr_pairs(list(A = ea, B = eb), 0)
pa <- pr[pr$Metric == "abs_bias", ]
check("|Bias| pair with opposite signs: Stat = |Bias_a| - |Bias_b|", near(pa$Stat, abs(mean(ea)) - abs(mean(eb))))
check("|Bias| pair MCSE uses d = s_a e_a - s_b e_b", near(pa$MCSE, sd(ea + eb) / sqrt(n6)))
pe <- pr[pr$Metric == "empse", ]; pe2 <- rr_pairs(list(B = eb, A = ea), 0)
pe2 <- pe2[pe2$Metric == "empse", ]
check("EmpSE log ratio and its MCSE sqrt((1 - rho^2)/(n - 1))", near(pe$Stat, log(sd(ea) / sd(eb))) &&
        near(pe$MCSE, sqrt((1 - cor(ea, eb)^2) / (n6 - 1))) && near(pe$rho, cor(ea, eb)))
check("EmpSE verdict symmetric in a and b", near(pe$Stat, -pe2$Stat) && near(pe$MCSE, pe2$MCSE) && pe$Differ == pe2$Differ)
pm <- pr[pr$Metric == "rmse", ]
check("MSE pair: Stat = MSE_a - MSE_b, MCSE sd(d)/sqrt(n)", near(pm$Stat, mean(ea^2) - mean(eb^2)) && near(pm$MCSE, sd(ea^2 - eb^2) / sqrt(n6)))
check("Differ = |Stat| > 2 MCSE", all(pr$Differ == (abs(pr$Stat) > 2 * pr$MCSE)))

# =============================================================================
section("8. PD7 tiers: the anchor rule")
dm <- matrix(NA, 3, 3, dimnames = list(c("A", "B", "C"), c("A", "B", "C")))
dm["A", "B"] <- dm["B", "A"] <- TRUE; dm["A", "C"] <- dm["C", "A"] <- FALSE; dm["B", "C"] <- dm["C", "B"] <- FALSE
tt <- rr_tiers(c(A = 1, B = 2, C = 3), dm)
check("C joins the anchor's tier although B (between them) does not", identical(tt$Tier, c(1L, 2L, 1L)) && identical(tt$Anchor, c("A", "B", "A")))
dm2 <- dm; dm2["A", "C"] <- dm2["C", "A"] <- NA
check("an undetermined pair counts as not different", identical(rr_tiers(c(A = 1, B = 2, C = 3), dm2)$Tier, c(1L, 2L, 1L)))
dm3 <- dm; dm3["A", "C"] <- dm3["C", "A"] <- TRUE
check("three-way split when everything differs from the anchor, and B~C", identical(rr_tiers(c(A = 1, B = 2, C = 3), dm3)$Tier, c(1L, 2L, 2L)))

# =============================================================================
section("9. PD6 categories, MCSE = 0, finite-B mark and attribution")
check("exactly 95 - 2 MCSE is Calibrated; below is Anti-conservative",
      rr_category(91, 2, 0, 1) == "Calibrated" && rr_category(90.9, 2, 0, 1) == "Anti-conservative")
check("exactly 95 + 2 MCSE is Calibrated; above is Conservative",
      rr_category(99, 2, 0, 1) == "Calibrated" && rr_category(99.1, 2, 0, 1) == "Conservative")
check("RelErr at exactly -2 MCSE is Calibrated; below is Anti-conservative",
      rr_category(95, 1, -2, 1) == "Calibrated" && rr_category(95, 1, -2.01, 1) == "Anti-conservative")
check("Anti-conservative is tested before Conservative", rr_category(99.5, 2, -5, 1) == "Anti-conservative")
check("100% coverage: MCSE 0, Conservative", rr_pct_mcse(100, 10) == 0 && rr_category(100, 0, 0, 1) == "Conservative")
check("finite-B mark: through coverage only, type-6 Calibrated",
      rr_finiteb_mark("percentile-bootstrap", "Anti-conservative", 90, 1, 0, 1, "Calibrated") &&
        !rr_finiteb_mark("percentile-bootstrap", "Anti-conservative", 90, 1, -5, 1, "Calibrated") &&
        !rr_finiteb_mark("wald-ic", "Anti-conservative", 90, 1, 0, 1, "Calibrated") &&
        !rr_finiteb_mark("percentile-bootstrap", "Anti-conservative", 90, 1, 0, 1, "Anti-conservative"))
att <- rr_attribution(rep("Anti-conservative", 4), c(95, 80, 80, 80), rep(1, 4), c(-5, 0, -5, 0), rep(1, 4),
                      c(95, 94, 94, 80), rep(1, 4))
check("attribution SE, bias, both, neither", identical(att, c("SE", "bias", "both", "neither")))
check("attribution of Conservative rows: SE or interval",
      identical(rr_attribution(c("Conservative", "Conservative", "Calibrated"), c(99, 99, 95), c(1, 1, 1), c(5, 0, 0), c(1, 1, 1), c(95, 95, 95), c(1, 1, 1)),
                c("SE", "interval", NA)))
cat0 <- res0$tables$categories
check("categories: the paired differences sit beside the labels (Cov_BE_Diff = Cov_BE_Own - Cov_Own; type-6 for bootstrap rows only)",
      all(c("Cov_BE_Diff", "Cov_BE_Diff_MCSE", "Cov_type6_Diff", "Cov_type6_Diff_MCSE") %in% names(cat0)) &&
        near(cat0$Cov_BE_Diff, cat0$Cov_BE_Own - cat0$Cov_Own) && all(is.finite(cat0$Cov_BE_Diff_MCSE)) &&
        all(is.na(cat0$Cov_type6_Diff[!cat0$Pipeline %in% c("OAL_IPTW", "GLiDeR", "HAL_GCOMP")])) &&
        all(is.finite(cat0$Cov_type6_Diff[cat0$Pipeline %in% c("OAL_IPTW", "GLiDeR", "HAL_GCOMP")])))
check("point accuracy A/B/C and borderline flag",
      identical(rr_point_accuracy(c(0.05, 0.3, 0.6, 0.05), c(1, 1.5, 1, 1.3)), c("A", "B", "C", "B")) &&
        identical(rr_point_borderline(c(0.05, 0.3), c(0.03, 0.01), c(1, 1), c(0.01, 0.01)), c(TRUE, FALSE)))

# =============================================================================
section("10. status: FINAL only when everything is complete and consistent")
check("the all-pass toy is FINAL", res0$status == "FINAL" && !length(res0$reasons))
if (res0$status != "FINAL") cat("  reasons:", paste(res0$reasons, collapse = " | "), "\n")
check("FINAL toy: one Q1-flagged row is reported, not an INTERIM reason", grepl("higher:OAL_IPTW:1", res0$q1_flagged))
check("FINAL toy: boot_quality.csv from the real script matches the layer", isTRUE(res0$boot_quality$matches))
check("FINAL toy: reproduction PASS", res0$repro$status == "PASS")
check("FINAL toy: Inputs_Complete TRUE everywhere", all(res0$tables$metrics$Inputs_Complete) && all(res0$tables$completeness$Inputs_Complete))
check("FINAL toy: Status column FINAL on every row of every table", all(vapply(res0$tables, function(t) all(t$Status == "FINAL"), TRUE)))

V <- function(name) file.path(TMP, paste0("v_", name))
cr_file <- function(dir) file.path(dir, "results", "combined", "collect_result.txt")

v <- copy_tree(BASE, V("no_collect")); unlink(cr_file(v))
r <- build(v); check("no collect_result.txt -> INTERIM", r$status == "INTERIM" && has_reason(r, "no results/combined/collect_result.txt"))

v <- copy_tree(BASE, V("exit1")); set_kv(cr_file(v), "exit", "1"); set_kv(cr_file(v), "verdict", "INCOMPLETE")
r <- build(v); check("collect exit 1 -> INTERIM", r$status == "INTERIM" && has_reason(r, "exit 1"))

v <- copy_tree(BASE, V("global"))
pc_f <- file.path(v, "results", "summary", "performance.csv"); x <- read.csv(pc_f, stringsAsFactors = FALSE); x$Common_Set <- "global"
write.csv(x, pc_f, row.names = FALSE); unlink(file.path(v, "results", "summary", "performance.rds"))
set_kv(file.path(v, "results", "summary", "performance_info.txt"), "common_set", "global (OALR_COMMON=global)")
r <- build(v); check("global-mode summary -> INTERIM (reproduced in global mode)", r$status == "INTERIM" && has_reason(r, "common set: global") && r$repro$status == "PASS")

v <- copy_tree(BASE, V("allow_missing"))
pc_f <- file.path(v, "results", "summary", "performance.csv"); x <- read.csv(pc_f, stringsAsFactors = FALSE); x$Allow_Missing <- TRUE
write.csv(x, pc_f, row.names = FALSE); unlink(file.path(v, "results", "summary", "performance.rds"))
set_kv(file.path(v, "results", "summary", "performance_info.txt"), "OALR_ALLOW_MISSING", "1")
r <- build(v); check("OALR_ALLOW_MISSING summary -> INTERIM", r$status == "INTERIM" && has_reason(r, "OALR_ALLOW_MISSING") && has_reason(r, "Allow_Missing"))

v <- copy_tree(BASE, V("stale_status")); set_kv(cr_file(v), "methods", "crude,lasso,cclasso,oal,glider")
r <- build(v)
check("stale collect_status rows (cell outside the collect's scope) -> INTERIM", r$status == "INTERIM" && has_reason(r, "covered only the methods") &&
        all(r$cells$Source[r$cells$Method_Family == "hal"] == "combined file (no in-scope collect_status row)"))

v <- copy_tree(BASE, V("one_missing"))
f <- file.path(v, "results", "combined", "crude_higher.rds"); x <- readRDS(f); saveRDS(x[x$Data_ID != 5, ], f)
cv5 <- cells; cv5$higher$crude$rows <- x[x$Data_ID != 5, ]
write_collect(v, cv5, N); regen_summary(v, N)
r <- build(v)
check("a cell with n_sim - 1 replicates -> INTERIM even with a COMPLETE verdict and a FINAL summary",
      r$status == "INTERIM" && has_reason(r, "incomplete cells.*crude/higher 11/12") && r$repro$status == "PASS")
check("... and crude leaves C in that scenario; the other pipelines go to the incomplete table",
      !"crude" %in% r$scenarios$higher$included_methods && any(r$tables$incomplete_own_set$Pipeline == "Crude (unadjusted)"))

v <- copy_tree(BASE, V("failed_row"))
f <- file.path(v, "results", "combined", "lasso_higher.rds"); x <- readRDS(f)
x$Estimate[x$Data_ID == 3 & x$Method == "LASSO_IPTW (deviance)"] <- NA; saveRDS(x, f)
cf <- cells; cf$higher$lasso$rows <- x
write_collect(v, cf, N, exit = 4L, verdict = "FAILED_ROWS"); regen_summary(v, N)
r <- build(v)
check("a failed row (collect exit 4) -> INTERIM by default", r$status == "INTERIM" && has_reason(r, "failed rows.*lasso/higher 1") && has_reason(r, "exit 4"))
r <- build(v, accept_recorded_failures = TRUE)
check("... FINAL_RECORDED_FAILURES (never plain FINAL) with --accept-recorded-failures, failed row listed and replicate 3 out of C",
      r$status == RR_STATUS_RF && !3 %in% r$scenarios$higher$C && length(r$scenarios$higher$C) == N - 1 &&
        r$cells$Row_Error_Reps[r$cells$Method_Family == "lasso" & r$cells$Scenario == "higher"] == 1 &&
        any(grepl("failed rows.*lasso/higher 1", r$recorded_failures)) && any(grepl("collect exit 4", r$recorded_failures)) &&
        all(vapply(r$tables, function(t) all(t$Status == RR_STATUS_RF), TRUE)))
check("... its caption clause is not the FINAL one", startsWith(report_caption("T.", r$status), RR_RF_PREFIX))

v <- copy_tree(BASE, V("det_failure"))
for (sfx in c("", "_boot", "_psdiag")) {
  f <- file.path(v, "results", "combined", sprintf("hal_lowerOut%s.rds", sfx)); x <- readRDS(f)
  x <- if (sfx == "_boot") x[names(x) != "7"] else x[x$Data_ID != 7, ]
  saveRDS(x, f)
}
st <- status_rows(cells, N)
i <- st$method == "hal" & st$scenario == "lowerOut"
st$done[i] <- N - 1L; st$error[i] <- 1L; st$error_known[i] <- 1L; st$missing[i] <- 0L; st$error_messages[i] <- "toy failure"
st$legacy_copy[i] <- "interim"
write_collect(v, cells, N, exit = 5L, verdict = "DETERMINISTIC_FAILURES", st = st); regen_summary(v, N); regen_bq(v)
r <- build(v)
check("a recorded deterministic failure (exit 5) -> INTERIM by default", r$status == "INTERIM" && has_reason(r, "error markers: hal/lowerOut 1"))
r <- build(v, accept_recorded_failures = TRUE)
check("... FINAL_RECORDED_FAILURES with --accept-recorded-failures (nothing left to run)",
      r$status == RR_STATUS_RF && r$cells$Nothing_Left_To_Run[i] && any(grepl("error markers: hal/lowerOut 1", r$recorded_failures)))
if (r$status != RR_STATUS_RF) cat("  reasons:", paste(r$reasons, collapse = " | "), "\n")

v <- copy_tree(BASE, V("missing_cell"))
unlink(file.path(v, "results", "combined", sprintf("hal_lowerOut%s.rds", c("", "_boot", "_psdiag"))))
cm <- cells; cm$lowerOut$hal <- list(rows = NULL)
write_collect(v, cm, N, exit = 1L, verdict = "INCOMPLETE"); unlink(file.path(v, "results", "summary", "performance.*"))
unlink(list.files(file.path(v, "results", "summary"), pattern = "^performance", full.names = TRUE))
r <- build(v, accept_recorded_failures = TRUE)
check("a missing cell -> INTERIM (even with --accept-recorded-failures)", r$status == "INTERIM" && has_reason(r, "hal/lowerOut 0/12") &&
        all(r$tables$incomplete_own_set$Absent[r$tables$incomplete_own_set$Scenario == "lowerOut"]))

v <- copy_tree(BASE, V("edited"))
f <- file.path(v, "results", "combined", "lasso_lowerExp.rds"); x <- readRDS(f); x$Estimate[1] <- x$Estimate[1] + 1e-6; saveRDS(x, f)
check("a combined file edited after the summary -> the reproduction check stops the run",
      errors_with(build(v), "reproduction check FAILED"))

r <- build(BASE, route = "raw")
check("raw route -> INTERIM ('raw snapshot')", r$status == "INTERIM" && has_reason(r, "raw snapshot") && all(r$cells$Done == N))
check("raw route: the summary's own route still reproduces performance.csv", r$repro$status == "PASS")

v <- copy_tree(BASE, V("no_bq")); unlink(file.path(v, "results", "summary", "boot_quality.csv"))
r <- build(v); check("boot_quality.csv absent -> INTERIM", r$status == "INTERIM" && has_reason(r, "boot_quality.csv absent"))

v <- copy_tree(BASE, V("bq_mismatch"))
f <- file.path(v, "results", "summary", "boot_quality.csv"); x <- read.csv(f, stringsAsFactors = FALSE); x$n_flagged[1] <- x$n_flagged[1] + 1L
write.csv(x, f, row.names = FALSE)
r <- build(v); check("boot_quality.csv disagreeing with the layer -> INTERIM", r$status == "INTERIM" && has_reason(r, "boot_quality.csv: .*n_flagged"))

v <- copy_tree(BASE, V("dgp_report"))
f <- file.path(v, "data", "dgp", "dgp_report.txt"); x <- readLines(f); x <- sub("bias = \\+0.08101", "bias = +0.08201", x); writeLines(x, f)
r <- build(v); check("dgp_report.txt differing from the design values -> INTERIM", r$status == "INTERIM" && has_reason(r, "dgp_report: higher"))

v <- copy_tree(BASE, V("gate"))
f <- file.path(v, "data", "sim", "lowerExp", "manifest.rds"); x <- readRDS(f); x$prev_A[1] <- 0.31; saveRDS(x, f)
r <- build(v); check("a manifest whose md5 differs from GATE_PASSED -> INTERIM", r$status == "INTERIM" && has_reason(r, "gate: lowerExp: manifest.rds md5"))

r <- build(BASE, common_rule = "exclude:hal")
check("the PD9 exclusion rule is INTERIM and keeps HAL out of C, tiers and the spread",
      r$status == "INTERIM" && has_reason(r, "PD9 fallback") && !any(grepl("HAL", r$tables$tiers$Pipeline)) &&
        all(r$tables$spread$n_adjusted == 8) && all(grepl("^HAL", r$tables$incomplete_own_set$Pipeline)))

# =============================================================================
section("11. incomplete cells: partial pipelines kept out of C, tiers and PCBR")
v <- copy_tree(BASE, V("partial_oal"))
f <- file.path(v, "results", "combined", "oal_higher.rds"); x <- readRDS(f); saveRDS(x[x$Data_ID <= 8, ], f)
f <- file.path(v, "results", "combined", "oal_higher_boot.rds"); x <- readRDS(f); saveRDS(x[as.integer(names(x)) <= 8], f)
f <- file.path(v, "results", "combined", "oal_higher_psdiag.rds"); x <- readRDS(f); saveRDS(x[x$Data_ID <= 8, ], f)
cp <- cells; cp$higher$oal$rows <- cp$higher$oal$rows[cp$higher$oal$rows$Data_ID <= 8, ]
write_collect(v, cp, N, exit = 1L, verdict = "INCOMPLETE")
unlink(list.files(file.path(v, "results", "summary"), pattern = "^performance", full.names = TRUE))
r <- build(v)
mh <- r$tables$metrics[r$tables$metrics$Scenario == "higher", ]
check("INTERIM, with the partial cell named", r$status == "INTERIM" && has_reason(r, "oal/higher 8/12"))
check("C in higher spans the complete methods only (all 12 replicates)", identical(r$scenarios$higher$C, seq_len(N)) &&
        !"oal" %in% r$scenarios$higher$included_methods)
check("OAL_IPTW absent from metrics, tiers, pairs and PCBR in higher", !"OAL_IPTW" %in% mh$Pipeline &&
        !"OAL_IPTW" %in% r$tables$tiers$Pipeline[r$tables$tiers$Scenario == "higher"] &&
        !any(c(r$tables$pairs$Pipeline_a, r$tables$pairs$Pipeline_b)[rep(r$tables$pairs$Scenario, 2) == "higher"] == "OAL_IPTW") &&
        r$tables$spread$n_adjusted[r$tables$spread$Scenario == "higher"] == 9)
io <- r$tables$incomplete_own_set
check("OAL_IPTW reported on its own 8 replicates in the separate INTERIM table",
      nrow(io) == 1 && io$Pipeline == "OAL_IPTW" && io$n_own == 8 && io$Cell_Done == 8 && !io$Inputs_Complete && io$Status == "INTERIM")
check("Inputs_Complete FALSE for higher rows, TRUE for complete scenarios",
      all(!mh$Inputs_Complete) && all(r$tables$metrics$Inputs_Complete[r$tables$metrics$Scenario != "higher"]))
check("OAL_IPTW still in C and tiers of the other scenarios", "OAL_IPTW" %in% r$tables$tiers$Pipeline[r$tables$tiers$Scenario == "lowerOut"])
check("oal PS model summarized on its own set, separately", any(r$tables$incomplete_psdiag$PS_model == "oal") &&
        !any(r$tables$psdiag_summary$PS_model == "oal" & r$tables$psdiag_summary$Scenario == "higher"))

# =============================================================================
section("12. raw route: markers and completeness counts")
v <- copy_tree(BASE, V("raw_markers"))
unlink(file.path(v, "results", "combined"), recursive = TRUE)
unlink(list.files(file.path(v, "results", "summary"), pattern = "^performance", full.names = TRUE))
d <- file.path(v, "results", "raw", "glider", "lowerOut")
invisible(file.remove(file.path(d, "rep_0005.rds")))
saveRDS(list(rep = 5L, message = "toy", env_failure = FALSE, worker_failure = FALSE, code_md5 = "code_glider",
             data_md5 = "data_lowerOut_0005", truth_md5 = "truth_lowerOut_0005"), file.path(d, "rep_0005.error.rds"))
d2 <- file.path(v, "results", "raw", "oal", "lowerExp")
invisible(file.remove(file.path(d2, "rep_0006.rds")))
saveRDS(list(rep = 6L, message = "no space left", env_failure = TRUE, worker_failure = FALSE, code_md5 = "code_oal",
             data_md5 = "data_lowerExp_0006", truth_md5 = "truth_lowerExp_0006"), file.path(d2, "rep_0006.error.rds"))
saveRDS(list(message = "x"), file.path(v, "results", "raw", "crude", "higher", "rep_0002.warn.rds"))
invisible(file.remove(file.path(v, "results", "raw", "lasso", "higher", "rep_0012.rds")))
writeLines("not an rds", file.path(v, "results", "raw", "cclasso", "higher", "rep_0011.rds"))
r <- build(v, route = "raw", accept_recorded_failures = TRUE)
cg <- function(m, s) r$cells[r$cells$Method_Family == m & r$cells$Scenario == s, ]
check("deterministic error marker: Error 1, Error_Known 1, nothing left to run",
      cg("glider", "lowerOut")$Error == 1 && cg("glider", "lowerOut")$Error_Known == 1 && cg("glider", "lowerOut")$Nothing_Left_To_Run)
check("environment failure: not known, left to run", cg("oal", "lowerExp")$Error_Known == 0 && !cg("oal", "lowerExp")$Nothing_Left_To_Run)
check("warn marker counted", cg("crude", "higher")$Warn_Markers == 1)
check("missing replicate counted", cg("lasso", "higher")$Missing == 1 && cg("lasso", "higher")$First_Missing == "12")
check("unreadable file counts as missing and warns", cg("cclasso", "higher")$Unreadable == 1 && cg("cclasso", "higher")$Missing == 1 &&
        grepl("unreadable", cg("cclasso", "higher")$Warnings))
check("raw provenance checks pass on consistent meta", !nzchar(cg("hal", "higher")$Warnings))
check("raw route never FINAL", r$status == "INTERIM")
v2 <- copy_tree(BASE, V("raw_meta")); unlink(file.path(v2, "results", "combined"), recursive = TRUE)
f <- file.path(v2, "results", "raw", "lasso", "lowerOut", "rep_0003.rds"); x <- readRDS(f); x$meta$code_md5 <- "other"; x$meta$data_md5 <- "changed"; saveRDS(x, f)
r <- build(v2, route = "raw")
w <- r$cells$Warnings[r$cells$Method_Family == "lasso" & r$cells$Scenario == "lowerOut"]
check("raw meta: code_md5 and data_md5 mismatches are cell warnings", grepl("EQUIVALENCE_PASSED", w) && grepl("manifest", w) && grepl("2 different code versions", w))

# =============================================================================
section("13. labelling and file names")
OUT <- file.path(TMP, "out_labels"); dir.create(OUT)
writeLines("sentinel", file.path(OUT, "metrics.csv")); writeLines("report=FINAL", file.path(OUT, "report_info.txt"))
ri <- build(V("exit1"))
inp_i <- rr_read_inputs(V("exit1"), "combined", n_sim = N)
fw <- rr_write_outputs(ri, inp_i, OUT)
fe <- paste0("empirical", rr_suffix(ri$empirical$status), ".csv")
check("an INTERIM run writes only *_INTERIM tables (the empirical file follows its own status)",
      fe %in% fw && all(grepl("_INTERIM[.]", setdiff(fw, fe))) && all(file.exists(file.path(OUT, fw))))
check("... never writes or deletes an unsuffixed table", identical(readLines(file.path(OUT, "metrics.csv")), "sentinel"))
check("... and renames the older report_info.txt to report_info_SUPERSEDED.txt (the newest verdict wins)",
      !file.exists(file.path(OUT, "report_info.txt")) &&
        identical(readLines(file.path(OUT, "report_info_SUPERSEDED.txt")), "report=FINAL") &&
        grepl("report_info.txt -> report_info_SUPERSEDED.txt", kv_read(file.path(OUT, "report_info_INTERIM.txt"))[["superseded"]], fixed = TRUE))
check("INTERIM tables carry Status = INTERIM on every row",
      all(read.csv(file.path(OUT, "metrics_INTERIM.csv"))$Status == "INTERIM") &&
        all(read.csv(file.path(OUT, "completeness_INTERIM.csv"))$Status == "INTERIM"))
OUT2 <- file.path(TMP, "out_final"); dir.create(OUT2); writeLines("stale", file.path(OUT2, "metrics_INTERIM.csv"))
fw2 <- rr_write_outputs(res0, inp0, OUT2)
check("a FINAL run writes unsuffixed files and removes stale *_INTERIM ones",
      file.exists(file.path(OUT2, "metrics.csv")) && !file.exists(file.path(OUT2, "metrics_INTERIM.csv")) &&
        identical(unname(kv_read(file.path(OUT2, "report_info.txt"))["report"]), "FINAL"))
check("rr_read_table reads FINAL only when report_info.txt says so", nrow(rr_read_table(OUT2, "metrics")) > 0 &&
        identical(attr(rr_read_table(OUT2, "metrics"), "status"), "FINAL") &&
        errors_with(rr_read_table(file.path(TMP, "nowhere"), "metrics"), "no report") &&
        errors_with(rr_read_table(OUT, "metrics"), "interim = TRUE") &&
        identical(attr(rr_read_table(OUT, "metrics", interim = TRUE), "status"), "INTERIM"))
check("report_caption prefixes INTERIM unless FINAL",
      identical(report_caption("Table 3.", "FINAL"), "Table 3.") &&
        identical(report_caption("Table 3.", "INTERIM"), "INTERIM (not final; not for interpretation): Table 3."))

# =============================================================================
section("14. HAL effective values")
g <- c(0.001, 0.5, 0.999, 0.2, 0.0085); A <- c(1, 0, 0, 1, 1); b <- 5 / (sqrt(4500) * log(4500))
he <- hal_effective(g, A, n = 4500)
raw_max <- max(ifelse(A == 1, 1 / g, 1 / (1 - g)))
w <- ifelse(A == 1, 1 / pmax(g, b), 1 / pmax(1 - g, b))
check("max_weight_eff == min(max_weight, 1/b)", near(he$max_weight_eff, min(raw_max, 1 / b)))
check("effective ESS: Kish ESS of the bounded weights", near(he$ess_treated_eff, sum(w[A == 1])^2 / sum(w[A == 1]^2)) &&
        near(he$ess_control_eff, sum(w[A == 0])^2 / sum(w[A == 0]^2)))
check("share bounded on either side", near(he$frac_bounded_eff, 0.6))
ph <- res0$tables$psdiag_summary[res0$tables$psdiag_summary$PS_model == "hal_g", ]
check("hal_g summary: effective max weight capped at 1/b; ESS not available without A",
      all(ph$max_max_weight_eff <= 1 / b + 1e-9) && all(ph$Eff_ESS_Source == "not available") && all(is.na(ph$median_min_ess_eff)))
check("hal_g summary: reps with a capped weight = 100 mean(max_weight > 1/b) on C; n_eff 0 without the file",
      all(vapply(seq_len(nrow(ph)), function(i) {
        s <- ph$Scenario[i]; C <- res0$scenarios[[s]]$C
        pd <- inp0$cells[[s]]$hal$psdiag; pd <- pd[pd$PS_model == "hal_g" & pd$Data_ID %in% C, ]
        near(ph$pct_reps_capped_eff[i], 100 * mean(pd$max_weight > 1 / b)) && ph$n_eff[i] == 0
      }, TRUE)) && any(ph$pct_reps_capped_eff > 0) && any(ph$pct_reps_capped_eff < 100))
check("hal_effective status: ABSENT, UNKNOWN without the attribute, else the recorded status",
      rr_hal_eff_status(NULL) == "ABSENT" && rr_hal_eff_status(data.frame(a = 1)) == "UNKNOWN" &&
        rr_hal_eff_status(structure(data.frame(a = 1), hal_effective_info = list(status = "PARTIAL"))) == "PARTIAL" &&
        identical(RR_HAL_EFF_OK, c("COMPLETE", "COMPLETE_RECORDED_FAILURES")))
check("report_info records hal_eff_status=ABSENT without the file",
      identical(kv_read(file.path(OUT2, "report_info.txt"))[["hal_eff_status"]], "ABSENT"))

# =============================================================================
section("15. readers")
sd15 <- file.path(TMP, "readers", "results", "combined"); dir.create(sd15, recursive = TRUE)
st15 <- status_rows(cells, N)
write.csv(st15, file.path(sd15, "collect_status.csv"), row.names = FALSE)
writeLines(c("exit=0", "verdict=COMPLETE", "why=a=b; c=d"), file.path(sd15, "collect_result.txt"))
rs <- rr_read_status(file.path(TMP, "readers"))
check("all-blank text columns of collect_status.csv read as character",
      is.character(rs$status$warnings) && all(rs$status$warnings == "") && is.character(rs$status$error_messages))
check("kv_read keeps '=' inside values", identical(unname(rs$result["why"]), "a=b; c=d"))
check("dgp_report.txt parser", near(rr_parse_dgp_report(readLines(file.path(BASE, "data", "dgp", "dgp_report.txt")))$lowerExp, DESIGN$lowerExp))

# =============================================================================
section("16. empirical: movement from crude and compute tiers")
check("compute tiers at the cut points", identical(rr_compute_tier(c(59.9, 60, 3599, 3600)), c("fast", "moderate", "moderate", "slow")))
check("tier borderline: within a factor of 2 of a cut point",
      identical(rr_tier_borderline(c(29, 30, 59.9, 121, 1799, 7200, 7201)), c(FALSE, TRUE, TRUE, FALSE, FALSE, TRUE, FALSE)))
E16 <- file.path(TMP, "emp"); dir.create(file.path(E16, "results"), recursive = TRUE); write_equivalence(E16)
est16 <- stats::setNames(c(0.07, 0.071, 0.072, 0.073, 0.074, 0.075, 0.076, 0.077, 0.078, 0.079, 0.10), RR_PIPELINES$Pipeline)
tm16 <- stats::setNames(c(59.9, 60, 3599, 3600, 1, 2, 3, 4, 5, 6, 0.1), RR_PIPELINES$Pipeline)
write_empirical(E16, est16, tm16)
inp16 <- list(methods = METH, empirical = rr_read_empirical(E16), summary = list(boot_quality = NULL),
              equivalence = rr_read_equivalence(E16))
e16 <- rr_empirical_table(inp16)$table
check("Diff_From_Crude and Pct_Diff_From_Crude", near(e16$Diff_From_Crude, est16[e16$Pipeline] - 0.10) &&
        near(e16$Pct_Diff_From_Crude, 100 * (est16[e16$Pipeline] - 0.10) / 0.10))
check("compute tiers from Pipeline_Time_sec (LASSO rows: the suite total)",
      identical(e16$Compute_Tier[1:4], c("fast", "moderate", "moderate", "slow")) && identical(e16$Tier_Borderline[1:4], c(TRUE, TRUE, TRUE, TRUE)))
check("per-method source is INTERIM; bootstrap rows carry N_Successful_Boots and Q1_Flag",
      all(e16$Status == "INTERIM") && all(!is.na(e16$N_Successful_Boots[e16$CI_Type == "percentile-bootstrap"])) &&
        all(is.na(e16$Q1_Flag[e16$CI_Type != "percentile-bootstrap"])))
x16 <- rr_read_empirical(E16)
rows16 <- rr_bind(lapply(x16$per_method, function(z) { r <- z$rows; r$Resumed <- FALSE; r$cpus <- "1"; r }))
saveRDS(data.frame(Method = rows16$Method, Computation_Time_sec = 1, Pipeline_Time_sec = tm16[rows16$Method], Resumed = FALSE, cpus = "1"),
        file.path(E16, "results", "empirical", "time_records.rds"))
saveRDS(rows16[, c("Method", "Method_ID", "Estimate", "SE", "CI.Lower", "CI.Upper", "CI.Type", "Wald.Lower", "Wald.Upper")],
        file.path(E16, "results", "empirical", "combined_df.rds"))
inp16$empirical <- rr_read_empirical(E16)
check("time_records.rds + combined_df.rds covering all 11 pipelines -> empirical FINAL", rr_empirical_table(inp16)$status == "FINAL")
invisible(file.remove(file.path(E16, "results", "empirical", "hal.rds")))
inp16$empirical <- rr_read_empirical(E16)
inp16$empirical$time_records <- NULL; inp16$empirical$combined_df <- NULL
check("a missing method on the per-method route -> INTERIM, absent rows kept",
      rr_empirical_table(inp16)$status == "INTERIM" && sum(rr_empirical_table(inp16)$table$Source == "absent") == 2)

# =============================================================================
section("17. edge cases")

# -- collect_status.csv must have exactly one in-scope row per expected cell --------------
v <- copy_tree(BASE, V("status_row_missing"))
sf <- file.path(v, "results", "combined", "collect_status.csv"); x <- read.csv(sf, stringsAsFactors = FALSE)
write.csv(x[!(x$method == "hal" & x$scenario == "lowerOut"), ], sf, row.names = FALSE)
r <- build(v)
check("a missing collect_status row -> INTERIM (no silent fallback to the combined file)",
      r$status == "INTERIM" && has_reason(r, "not exactly 1: hal/lowerOut 0") && has_reason(r, "cells not read from an in-scope collect_status.csv row.*hal/lowerOut"))
write.csv(rbind(x, x[x$method == "hal" & x$scenario == "lowerOut", ]), sf, row.names = FALSE)
r <- build(v)
check("a duplicated collect_status row -> INTERIM", r$status == "INTERIM" && has_reason(r, "not exactly 1: hal/lowerOut 2"))

# -- a degenerate pipeline (constant estimates, EmpSE = 0) ----------------------------------
set.seed(7)
Ed <- list(A = rep(0.001, 200), B = rnorm(200, 0, 0.01), C = rnorm(200, 0, 0.05))
pd <- rr_pairs(Ed, 0)
pe <- pd[pd$Metric == "empse", ]
check("EmpSE = 0 against EmpSE > 0: Stat -Inf, Differ TRUE (not NA)",
      all(is.infinite(pe$Stat[pe$Pipeline_a == "A"])) && all(pe$Differ[pe$Pipeline_a == "A"] %in% TRUE) && !anyNA(pd$Differ))
td <- rr_tiers(c(A = 0, B = sd(Ed$B), C = sd(Ed$C)), rr_differ_matrix(pd, "empse", names(Ed)))
check("... so the degenerate anchor is alone in EmpSE tier 1", identical(td$Tier[td$Pipeline == "A"], 1L) &&
        all(td$Tier[td$Pipeline != "A"] > 1L))
p0 <- rr_pairs(list(A = rep(0.001, 50), B = rep(0.002, 50)), 0)
check("two pipelines with EmpSE = 0 do not differ on EmpSE", identical(p0$Differ[p0$Metric == "empse"], FALSE))

# -- the newest verdict wins: FINAL then INTERIM in the same folder --------------------------
OUT3 <- file.path(TMP, "out_stale"); unlink(OUT3, recursive = TRUE)
rr_write_outputs(res0, inp0, OUT3)
check("a FINAL build writes report_info.txt", identical(rr_report_status(OUT3)$status, "FINAL"))
rr_write_outputs(ri, inp_i, OUT3)
check("a later INTERIM build supersedes it: report_info.txt renamed, the reader says INTERIM",
      !file.exists(file.path(OUT3, "report_info.txt")) && file.exists(file.path(OUT3, "report_info_SUPERSEDED.txt")) &&
        identical(rr_report_status(OUT3)$status, "INTERIM") && errors_with(rr_read_table(OUT3, "metrics"), "INTERIM"))
rr_write_outputs(res0, inp0, OUT3)
check("a FINAL rebuild removes the stale *_INTERIM set and is read as FINAL",
      identical(rr_report_status(OUT3)$status, "FINAL") && !file.exists(file.path(OUT3, "report_info_INTERIM.txt")))
# readers alone (a folder written by an older layer, with no rename): compare the stamps
OUT4 <- file.path(TMP, "out_stamps"); dir.create(OUT4, showWarnings = FALSE)
wr <- function(f, st, t) writeLines(c(paste0("report=", st), paste0("written_epoch=", t)), file.path(OUT4, f))
wr("report_info.txt", "FINAL", 100); wr("report_info_INTERIM.txt", "INTERIM", 200)
check("reader: an older FINAL beside a newer INTERIM -> INTERIM", identical(rr_report_status(OUT4)$status, "INTERIM"))
wr("report_info_INTERIM.txt", "INTERIM", 100)
check("reader: a tie -> the conservative INTERIM", identical(rr_report_status(OUT4)$status, "INTERIM"))
wr("report_info_INTERIM.txt", "INTERIM", 50)
check("reader: a newer FINAL -> FINAL", identical(rr_report_status(OUT4)$status, "FINAL"))
writeLines("report=INTERIM", file.path(OUT4, "report_info_INTERIM.txt"))
check("reader: an INTERIM with no time stamp beside a FINAL -> INTERIM", identical(rr_report_status(OUT4)$status, "INTERIM"))

# -- a bootstrap row with 0 successful draws (SE and CI NA): a failed row --------------------
v <- copy_tree(BASE, V("zero_draws"))
f <- file.path(v, "results", "combined", "oal_lowerOut.rds"); x <- readRDS(f)
k <- x$Data_ID == 4
x$N_Successful_Boots[k] <- 0L; x$N_Boot_Errors[k] <- 200L
x$SE[k] <- NA; x$CI.Lower[k] <- NA; x$CI.Upper[k] <- NA; x$Wald.Lower[k] <- NA; x$Wald.Upper[k] <- NA
saveRDS(x, f)
fb <- file.path(v, "results", "combined", "oal_lowerOut_boot.rds"); b4 <- readRDS(fb); b4[["4"]] <- rep(NA_real_, 200); saveRDS(b4, fb)
cz <- cells; cz$lowerOut$oal$rows <- x
write_collect(v, cz, N, exit = 4L, verdict = "FAILED_ROWS"); regen_summary(v, N); regen_bq(v)
r <- build(v)
check("0-draw bootstrap row (NA SE) -> a failed row, INTERIM by default", r$status == "INTERIM" && has_reason(r, "failed rows.*oal/lowerOut 1"))
check("... the 05 finite-SE rule wins: replicate 4 leaves C for every pipeline, listed in zero_draw_rows",
      !4 %in% r$scenarios$lowerOut$C && length(r$scenarios$lowerOut$C) == N - 1 &&
        all(r$tables$metrics$n_common[r$tables$metrics$Scenario == "lowerOut" & r$tables$metrics$Role %in% c("adjusted", "reference-crude")] == N - 1) &&
        identical(r$zero_draw_rows, "lowerOut:OAL_IPTW:4"))
check("... Q1 counts it among all rows, not in the common set",
      with(r$tables$metrics[r$tables$metrics$Scenario == "lowerOut" & r$tables$metrics$Pipeline == "OAL_IPTW", ],
           Q1_n_flagged_all == 1 && Q1_n_flagged_common == 0))
check("... FINAL_RECORDED_FAILURES with --accept-recorded-failures", build(v, accept_recorded_failures = TRUE)$status == RR_STATUS_RF)
check("a non-finite SE alone makes a failed row", identical(.failed_rows(data.frame(Estimate = c(0.1, 0.1), SE = c(0.01, NA))), c(FALSE, TRUE)))

# -- n_sim must be the production 1000 for FINAL ---------------------------------------------
options(rr.allow_test_nsim = NULL)
r <- build(BASE)
check("n_sim other than 1000 -> INTERIM unless the test override is set", r$status == "INTERIM" && has_reason(r, "n_sim = 12, not the production 1000"))
options(rr.allow_test_nsim = TRUE)

# -- a single replicate per cell: runs, no FINAL without the override, NA MCSEs ---------------
v1 <- file.path(TMP, "single_rep"); build_tree(v1, toy_cells(1L, ok_override = list()), 1L)
options(rr.allow_test_nsim = NULL)
r <- build(v1, n_sim = 1L)
options(rr.allow_test_nsim = TRUE)
check("n_sim = 1: INTERIM (n_sim reason), EmpSE NA, no tiers", r$status == "INTERIM" && has_reason(r, "n_sim = 1,") &&
        all(is.na(r$tables$metrics$EmpSE[r$tables$metrics$Role == "adjusted"])) && nrow(r$tables$tiers) == 0)

# -- a scenario with no complete method (raw route) ------------------------------------------
v <- copy_tree(BASE, V("no_complete")); unlink(file.path(v, "results", "combined"), recursive = TRUE)
unlink(list.files(file.path(v, "results", "summary"), pattern = "^performance", full.names = TRUE))
for (m in METH) invisible(file.remove(file.path(v, "results", "raw", m, "higher", "rep_0001.rds")))
r <- build(v, route = "raw")
check("a scenario with no complete method: empty C, no adjusted metrics rows, other scenarios unaffected",
      length(r$scenarios$higher$C) == 0 && !length(r$scenarios$higher$included_methods) &&
        !any(r$tables$metrics$Scenario == "higher" & r$tables$metrics$Role == "adjusted") &&
        length(r$scenarios$lowerOut$C) == N && nrow(r$tables$incomplete_own_set[r$tables$incomplete_own_set$Scenario == "higher", ]) == 11)

# -- a duplicated row per Data_ID (raw route): no misaligned vectors ---------------------------
v <- copy_tree(BASE, V("dup_row")); unlink(file.path(v, "results", "combined"), recursive = TRUE)
unlink(list.files(file.path(v, "results", "summary"), pattern = "^performance", full.names = TRUE))
f <- file.path(v, "results", "raw", "crude", "higher", "rep_0005.rds"); x <- readRDS(f); x$rows <- rbind(x$rows, x$rows); saveRDS(x, f)
wn <- character(0)
r <- withCallingHandlers(build(v, route = "raw"), warning = function(w) { wn <<- c(wn, conditionMessage(w)); invokeRestart("muffleWarning") })
mh <- r$tables$metrics[r$tables$metrics$Scenario == "higher" & r$tables$metrics$Role %in% c("adjusted", "reference-crude"), ]
check("a duplicated row: the replicate leaves C, n_common == |C| for every pipeline, no recycling warnings",
      !5 %in% r$scenarios$higher$C && all(mh$n_common == length(r$scenarios$higher$C)) && !any(grepl("longer object", wn)) &&
        grepl("Crude \\(unadjusted\\):5", r$duplicated_rows) && has_reason(r, "without exactly 1 rows"))

# -- raw route with an older performance.csv: MISMATCH reason, not a stop ---------------------
v <- copy_tree(BASE, V("raw_stale_summary")); unlink(file.path(v, "results", "combined"), recursive = TRUE)
f <- file.path(v, "results", "raw", "lasso", "lowerExp", "rep_0001.rds"); x <- readRDS(f); x$rows$Estimate[1] <- x$rows$Estimate[1] + 1e-6; saveRDS(x, f)
r <- tryCatch(build(v, route = "raw"), error = function(e) NULL)
check("raw route, summary older than the raw files: INTERIM with a MISMATCH reason (the combined route still stops)",
      !is.null(r) && r$repro$status == "MISMATCH" && has_reason(r, "reproduction check MISMATCH"))

# -- empirical: a later PARTIAL beside the complete outputs; combined_df vs <m>.rds -----------
inp17 <- inp16; inp17$empirical <- rr_read_empirical(E16)
E17 <- file.path(TMP, "emp17"); copy_tree(E16, E17)
write_empirical(E17, est16, tm16)   # restore hal.rds removed above
inp17$empirical <- rr_read_empirical(E17)
check("time_records + combined_df matching every <m>.rds -> empirical FINAL", rr_empirical_table(inp17)$status == "FINAL")
saveRDS(readRDS(file.path(E17, "results", "empirical", "time_records.rds")), file.path(E17, "results", "empirical", "time_records_PARTIAL.rds"))
inp17$empirical <- rr_read_empirical(E17)
e17 <- rr_empirical_table(inp17)
check("... a *_PARTIAL file beside them -> INTERIM", e17$status == "INTERIM" && any(grepl("PARTIAL", e17$reasons)))
unlink(file.path(E17, "results", "empirical", "time_records_PARTIAL.rds"))
cdf <- readRDS(file.path(E17, "results", "empirical", "combined_df.rds")); cdf$Estimate[cdf$Method == "GLiDeR"] <- 0.5
saveRDS(cdf, file.path(E17, "results", "empirical", "combined_df.rds"))
inp17$empirical <- rr_read_empirical(E17)
e17 <- rr_empirical_table(inp17)
check("... combined_df differing from glider.rds -> INTERIM", e17$status == "INTERIM" && any(grepl("glider: combined_df.rds differs", e17$reasons)))

# -- the driver: exit status and provenance --------------------------------------------------
run_driver <- function(args) {
  Sys.setenv(RR_ALLOW_TEST_NSIM = "1"); on.exit(Sys.unsetenv("RR_ALLOW_TEST_NSIM"))
  out <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), c(file.path(LIB_DIR, "build_report.R"), args),
                                  stdout = TRUE, stderr = TRUE))
  st <- attr(out, "status"); if (is.null(st)) 0L else as.integer(st)
}
OUT5 <- file.path(TMP, "drv_final"); OUT6 <- file.path(TMP, "drv_interim")
check("build_report.R exits 0 for FINAL", run_driver(c(BASE, OUT5, "--route", "combined", "--n-sim", N)) == 0L &&
        identical(rr_report_status(OUT5)$status, "FINAL"))
check("build_report.R exits 3 for INTERIM", run_driver(c(V("exit1"), OUT6, "--route", "combined", "--n-sim", N)) == 3L)
check("report_info records the md5 of report_lib.R, build_report.R and rmd_loaders.R",
      grepl("^report_lib.R:[0-9a-f]{32},build_report.R:[0-9a-f]{32},rmd_loaders.R:[0-9a-f]{32}$", kv_read(file.path(OUT5, "report_info.txt"))[["layer_md5"]]))

# =============================================================================
section("18. absolute-bias reduction (ABR) and the sign-change flag")
# hand case: Bias_p = -0.02, Bias_crude = 0.08, so r = 0.25, ABR = 75, PCBR = 125 (a sign change)
ab1 <- rr_abr(c(-0.01, -0.03), c(0.10, 0.06), 0)
pc1 <- rr_pcbr(c(-0.01, -0.03), c(0.10, 0.06), 0)
check("hand case: ABR = 75 while PCBR = 125; Sign_Change TRUE", near(ab1$ABR, 75) && near(pc1$PCBR, 125) && isTRUE(ab1$Sign_Change) &&
        near(ab1$r, 0.25))
# d = -(e_p) - 0.25 e_c = (-0.015, 0.015): sd 0.0212132, MCSE 100 * 0.0212132 / (sqrt(2) * 0.08) = 18.75
check("hand case: ABR MCSE = 18.75 (d = s_p e_p - r s_c e_c), equal to PCBR's", near(ab1$ABR_MCSE, 18.75) && near(pc1$PCBR_MCSE, 18.75))
ab2 <- rr_abr(c(0.01, 0.03), c(0.10, 0.06), 0)
check("same sign: ABR = PCBR = 75, no sign change", near(ab2$ABR, 75) && near(ab2$ABR, rr_pcbr(c(0.01, 0.03), c(0.10, 0.06), 0)$PCBR) &&
        identical(ab2$Sign_Change, FALSE))
ab3 <- rr_abr(c(0.10, 0.14), c(0.10, 0.06), 0)
check("adjusted bias larger than crude, same sign: ABR = PCBR = -50", near(ab3$ABR, -50) && identical(ab3$Sign_Change, FALSE))
check("a zero adjusted bias is no sign change (ABR 100)", { z <- rr_abr(c(-0.01, 0.01), c(0.10, 0.06), 0); near(z$ABR, 100) && identical(z$Sign_Change, FALSE) })
set.seed(11); n18 <- 400
ec18 <- 0.08 + rnorm(n18, 0, 0.015)
ep18 <- -0.004 + 0.3 * (ec18 - 0.08) + rnorm(n18, 0, 0.010)
ab18 <- rr_abr(ep18, ec18, 0); pc18 <- rr_pcbr(ep18, ec18, 0)
r18 <- abs(mean(ep18)) / abs(mean(ec18))
check("n = 400 sign change: ABR = 200 - PCBR, Sign_Change, PCBR > 100", near(ab18$ABR, 100 * (1 - r18)) && near(ab18$ABR, 200 - pc18$PCBR) &&
        isTRUE(ab18$Sign_Change) && pc18$PCBR > 100)
check("ABR MCSE: direct formula, equal to PCBR MCSE", near(ab18$ABR_MCSE, 100 * sd(-ep18 - r18 * ec18) / (sqrt(n18) * abs(mean(ec18)))) &&
        near(ab18$ABR_MCSE, pc18$PCBR_MCSE))
j_abr <- jk(ep18, function(i) 100 * (1 - abs(mean(ep18[i])) / abs(mean(ec18[i]))))
check("ABR MCSE within 10% of the jackknife", abs(ab18$ABR_MCSE / j_abr - 1) < 0.10)
ma0 <- m0[m0$Role == "adjusted", ]
bc0 <- m0$Bias[m0$Role == "reference-crude"][match(ma0$Scenario, m0$Scenario[m0$Role == "reference-crude"])]
check("metrics: ABR = 100 (1 - |Bias|/|Bias_crude|), ABR_MCSE = PCBR_MCSE, Sign_Change = opposite signs = PCBR > 100",
      near(ma0$ABR, 100 * (1 - abs(ma0$Bias) / abs(bc0))) && near(ma0$ABR_MCSE, ma0$PCBR_MCSE) &&
        identical(ma0$Sign_Change, ma0$Bias * bc0 < 0) && identical(ma0$Sign_Change, ma0$PCBR > 100) &&
        all(is.na(m0$ABR[m0$Role != "adjusted"])) && all(is.na(m0$Sign_Change[m0$Role != "adjusted"])))
check("metrics: ABR, ABR_MCSE, Sign_Change and Sign_Change_Resolved follow PCBR_MCSE in the column order",
      identical(match(c("PCBR_MCSE", "ABR", "ABR_MCSE", "Sign_Change", "Sign_Change_Resolved"), names(m0)),
                match("PCBR_MCSE", names(m0)) + 0:4))
check("rr_sign_resolved: a sign change counts as resolved only when |Bias| > 2 Bias_MCSE",
      isTRUE(rr_sign_resolved(TRUE, -0.004, 0.001)) && identical(rr_sign_resolved(TRUE, -0.0005, 0.0007), FALSE) &&
        identical(rr_sign_resolved(FALSE, 0.01, 0.001), FALSE) && is.na(rr_sign_resolved(TRUE, -0.004, NA)) &&
        identical(rr_sign_resolved(TRUE, -0.002, 0.001), FALSE))   # exactly 2 MCSE: not resolved
check("metrics: Sign_Change_Resolved = Sign_Change & |Bias| > 2 Bias_MCSE; NA on reference rows",
      identical(ma0$Sign_Change_Resolved, ma0$Sign_Change & abs(ma0$Bias) > 2 * ma0$Bias_MCSE) &&
        all(is.na(m0$Sign_Change_Resolved[m0$Role != "adjusted"])))
sp0 <- res0$tables$spread
check("spread: ABR range over the adjusted pipelines and the sign-change count",
      all(vapply(seq_len(nrow(sp0)), function(i) {
        x <- ma0[ma0$Scenario == sp0$Scenario[i], ]
        near(sp0$ABR_min[i], min(x$ABR)) && near(sp0$ABR_max[i], max(x$ABR)) && sp0$n_sign_change[i] == sum(x$Sign_Change) &&
          sp0$n_sign_change_resolved[i] == sum(x$Sign_Change_Resolved) &&
          identical(sp0$Sign_Change_Pipelines[i], paste(x$Pipeline[x$Sign_Change], collapse = "; "))
      }, TRUE)))
cat(sprintf("  (toy sign changes: %s)\n", paste(sprintf("%s:%s", sp0$Scenario, sp0$Sign_Change_Pipelines), collapse = " | ")))
check("denominators: ABR on the common set for every adjusted pipeline",
      with(res0$tables$denominators, sum(Metric == "ABR" & Set == "common") == 30 && all(n[Metric == "ABR"] == N)))

# =============================================================================
section("19. SA7: the 2025 HAL specification beside the current HAL pipelines")
# Hand-built rows, 6 replicates; replicate 4 has no 2025 values (both 2025 fits failed), so the
# comparison uses replicates 1, 2, 3, 5, 6 for all four versions.
ids7 <- 1:6; k7 <- c(1, 2, 3, 5, 6)
g_cur <- c(0.004, 0.010, -0.002, 0.006, 0.003, 0.008); g_pen <- c(0, -0.004, 0, NA, 0, -0.002)
t_cur <- c(0.003, 0.020, -0.004, 0.005, 0.001, 0.009); t_se <- c(0.006, 0.007, 0.006, 0.008, 0.005, 0.006)
t_pen <- c(0.002, 0.011, -0.003, NA, 0.002, 0.007); t_pse <- c(0.0061, 0.0072, 0.0058, NA, 0.0049, 0.0062)
cr7 <- c(0.08, 0.07, 0.09, 0.085, 0.075, 0.082)
mk7 <- function(method, est, se) data.frame(Data_ID = ids7, Method = method, Estimate = est, SE = se, CI.Lower = est - Z * se,
                                            CI.Upper = est + Z * se, Wald.Lower = est - Z * se, Wald.Upper = est + Z * se,
                                            True_RD = 0, stringsAsFactors = FALSE)
h1 <- mk7("HAL_GCOMP", g_cur, rep(0.006, 6)); h1$GCOMP_PenalizedA_Estimate <- g_pen
h1$GCOMP_PenalizedA_Error <- ifelse(is.na(g_pen), "failed", NA)
h2 <- mk7("HAL_TMLE", t_cur, t_se); h2$TMLE_PenalizedQ_Estimate <- t_pen; h2$TMLE_PenalizedQ_SE <- t_pse
fin7 <- rr_bind(list(h1, h2, mk7("Crude (unadjusted)", cr7, rep(0.01, 6))))
s7 <- rr_sa7(fin7, "lowerOut", 0, C = ids7, hal_in_C = TRUE, inputs_complete = TRUE)
sg7 <- s7[s7$Estimator == "G-computation", ]; st7 <- s7[s7$Estimator == "TMLE", ]
check("two rows (G-computation, TMLE), set C, replicate 4 out of both: n_base 6, n 5, one non-finite 2025 value each",
      nrow(s7) == 2 && identical(s7$Pipeline, c("HAL_GCOMP", "HAL_TMLE")) && all(s7$Set == "common") && all(s7$n_base == 6) &&
        all(s7$n == 5) && all(s7$n_2025_nonfinite == 1) && all(s7$Inputs_Complete))
a <- g_cur[k7]; b <- g_pen[k7]
check("G-computation, current: Bias, MCSE, EmpSE, RMSE (and MCSEs) by hand",
      near(sg7$Current_Bias, mean(a)) && near(sg7$Current_Bias_MCSE, sd(a) / sqrt(5)) && near(sg7$Current_EmpSE, sd(a)) &&
        near(sg7$Current_EmpSE_MCSE, sd(a) / sqrt(8)) && near(sg7$Current_RMSE, sqrt(mean(a^2))) &&
        near(sg7$Current_RMSE_MCSE, sd(a^2) / sqrt(5) / (2 * sqrt(mean(a^2)))) && near(sg7$Current_Exactly_Zero_pct, 0))
check("G-computation, 2025: Bias, EmpSE, RMSE by hand; 3 of 5 estimates exactly 0 (60%, MCSE 100 sqrt(.24/5))",
      near(sg7$Spec2025_Bias, -0.0012) && near(sg7$Spec2025_EmpSE, sd(b)) && near(sg7$Spec2025_RMSE, sqrt(mean(b^2))) &&
        near(sg7$Spec2025_Exactly_Zero_pct, 60) && near(sg7$Spec2025_Exactly_Zero_MCSE, 100 * sqrt(0.24 / 5)))
check("G-computation has no SE: SE-based columns NA for both versions and their differences",
      all(is.na(unlist(sg7[c("Current_ModSE", "Current_RelErr_ModSE_pct", "Current_Cov_Wald", "Spec2025_ModSE", "Spec2025_Cov_Wald",
                              "Diff_ModSE", "Diff_RelErr_ModSE_pct", "Diff_Cov_Wald")]))))
ifs <- function(x) ((x - mean(x))^2 - var(x)) / (2 * sd(x))
ifr <- function(e) (e^2 - mean(e^2)) / (2 * sqrt(mean(e^2)))
check("G-computation paired differences (current - 2025) by hand; |Bias| uses each version's own sign",
      near(sg7$Diff_Bias, mean(a) - mean(b)) && near(sg7$Diff_Bias_MCSE, sd(a - b) / sqrt(5)) &&
        near(sg7$Diff_AbsBias, abs(mean(a)) - abs(mean(b))) && near(sg7$Diff_AbsBias_MCSE, sd(a + b) / sqrt(5)) &&
        near(sg7$Diff_EmpSE, sd(a) - sd(b)) && near(sg7$Diff_EmpSE_MCSE, sd(ifs(a) - ifs(b)) / sqrt(5)) && near(sg7$rho, cor(a, b)) &&
        near(sg7$Diff_RMSE, sqrt(mean(a^2)) - sqrt(mean(b^2))) && near(sg7$Diff_RMSE_MCSE, sd(ifr(a) - ifr(b)) / sqrt(5)) &&
        near(sg7$Diff_Exactly_Zero_pct, -60) && near(sg7$Diff_Exactly_Zero_MCSE, sd(100 * (b == 0)) / sqrt(5)))
bc7 <- mean(cr7[k7])
check("G-computation ABR on the same replicates; the 2025 bias changed sign",
      near(sg7$Bias_crude, bc7) && near(sg7$Current_ABR, 100 * (1 - abs(mean(a)) / bc7)) && identical(sg7$Current_Sign_Change, FALSE) &&
        near(sg7$Spec2025_ABR, 100 * (1 - 0.0012 / bc7)) && isTRUE(sg7$Spec2025_Sign_Change) &&
        near(sg7$Spec2025_ABR_MCSE, 100 * sd(-b - (0.0012 / bc7) * cr7[k7]) / (sqrt(5) * bc7)))
a <- t_cur[k7]; sa <- t_se[k7]; b <- t_pen[k7]; sb <- t_pse[k7]
ca <- abs(a) <= Z * sa; cb <- abs(b) <= Z * sb    # Wald intervals covering 0
Ma <- sqrt(mean(sa^2)); Mb <- sqrt(mean(sb^2))
check("TMLE hand case has a non-covering current interval (replicate 2) and full 2025 coverage", identical(ca, c(TRUE, FALSE, TRUE, TRUE, TRUE)) && all(cb))
check("TMLE, both versions: ModSE, RelErr (perf formula), Wald coverage and MCSE by hand",
      near(st7$Current_ModSE, Ma) && near(st7$Spec2025_ModSE, Mb) &&
        near(st7$Current_RelErr_ModSE_pct, 100 * (Ma / sd(a) - 1)) && near(st7$Spec2025_RelErr_ModSE_pct, 100 * (Mb / sd(b) - 1)) &&
        near(st7$Current_RelErr_ModSE_MCSE, 100 * (Ma / sd(a)) * sqrt(var(sa^2) / (4 * 5 * Ma^4) + 1 / 8)) &&
        near(st7$Current_Cov_Wald, 80) && near(st7$Current_Cov_Wald_MCSE, 100 * sqrt(0.16 / 5)) &&
        near(st7$Spec2025_Cov_Wald, 100) && near(st7$Spec2025_Cov_Wald_MCSE, 0) &&
        near(st7$Current_Bias, mean(a)) && near(st7$Spec2025_EmpSE, sd(b)) && near(st7$Spec2025_Exactly_Zero_pct, 0))
ifm <- function(s) (s^2 - mean(s^2)) / (2 * sqrt(mean(s^2)))
ire <- function(x, s) 100 * (sqrt(mean(s^2)) / sd(x)) * (ifm(s) / sqrt(mean(s^2)) - ifs(x) / sd(x))
check("TMLE paired differences by hand: ModSE, RelErr (influence values), Wald coverage",
      near(st7$Diff_ModSE, Ma - Mb) && near(st7$Diff_ModSE_MCSE, sd(ifm(sa) - ifm(sb)) / sqrt(5)) &&
        near(st7$Diff_RelErr_ModSE_pct, 100 * (Ma / sd(a) - Mb / sd(b))) && near(st7$Diff_RelErr_ModSE_MCSE, sd(ire(a, sa) - ire(b, sb)) / sqrt(5)) &&
        near(st7$Diff_Cov_Wald, -20) && near(st7$Diff_Cov_Wald_MCSE, sd(100 * (ca - cb)) / sqrt(5)) &&
        near(st7$Diff_Bias, mean(a - b)) && near(st7$Diff_EmpSE, sd(a) - sd(b)))
s7own <- rr_sa7(fin7[!(fin7$Method == "HAL_TMLE" & fin7$Data_ID == 6), ], "higher", 0, C = integer(0), hal_in_C = FALSE,
                inputs_complete = FALSE)
check("HAL not in C: its own complete set (both HAL rows finite), labelled, Inputs_Complete FALSE",
      all(s7own$Set == "HAL own") && all(s7own$n_base == 5) && all(s7own$n == 4) && !any(s7own$Inputs_Complete) &&
        near(s7own$Current_Bias[1], mean(g_cur[c(1, 2, 3, 5)])))
s7none <- rr_sa7(fin7[fin7$Method == "Crude (unadjusted)", ], "higher", 0, C = integer(0), hal_in_C = FALSE, inputs_complete = FALSE)
check("no HAL rows: two rows with n = 0 and NA metrics", nrow(s7none) == 2 && all(s7none$n == 0) && all(is.na(s7none$Current_Bias)) &&
        all(is.na(s7none$Diff_Bias)))
s7old <- rr_sa7(fin7[, setdiff(names(fin7), c("GCOMP_PenalizedA_Estimate", "TMLE_PenalizedQ_Estimate", "TMLE_PenalizedQ_SE"))],
                "higher", 0, C = ids7, hal_in_C = TRUE, inputs_complete = TRUE)
check("files without the 2025 columns: n = 0, every replicate counted non-finite", all(s7old$n == 0) && all(s7old$n_2025_nonfinite == 6))
# jackknife checks of the influence-value MCSEs (n = 400)
set.seed(19); n19 <- 400
a19 <- rnorm(n19, 0.003, 0.010); b19 <- 0.6 * a19 + rnorm(n19, 0, 0.004); b19[sample(n19, 250)] <- 0   # zero-inflated, as the 2025 G-comp
sa19 <- 0.010 * runif(n19, 0.8, 1.2); sb19 <- sa19 * runif(n19, 0.9, 1.1)
d19 <- rr_sa7_diff(a19, b19, 0, sa19, sb19, abs(a19) <= Z * sa19, abs(b19) <= Z * sb19)
check("Diff_EmpSE MCSE within 10% of the jackknife (zero-inflated b)",
      abs(d19$Diff_EmpSE_MCSE / jk(a19, function(i) sd(a19[i]) - sd(b19[i])) - 1) < 0.10)
check("Diff_RMSE MCSE within 10% of the jackknife",
      abs(d19$Diff_RMSE_MCSE / jk(a19, function(i) sqrt(mean(a19[i]^2)) - sqrt(mean(b19[i]^2))) - 1) < 0.10)
check("Diff_RelErr MCSE within 10% of the jackknife",
      abs(d19$Diff_RelErr_ModSE_MCSE / jk(a19, function(i) 100 * (sqrt(mean(sa19[i]^2)) / sd(a19[i]) - sqrt(mean(sb19[i]^2)) / sd(b19[i]))) - 1) < 0.10)
# end to end: the FINAL toy (HAL in C), file names, the raw route and a partial HAL cell
s70 <- res0$tables$sa7_hal2025
check("FINAL toy: sa7_hal2025 has 6 rows, Status FINAL, on C less replicate 5 (no 2025 value)",
      nrow(s70) == 6 && all(s70$Status == "FINAL") && all(s70$Set == "common") && all(s70$n_base == N) && all(s70$n == N - 1) &&
        all(s70$n_2025_nonfinite == 1) && all(s70$Inputs_Complete))
hg <- cells$higher$hal$rows; hg <- hg[hg$Method == "HAL_GCOMP" & hg$Data_ID != 5, ]
check("FINAL toy: values from the HAL rows (current HAL_GCOMP bias; 2025 exactly-0 share)",
      near(s70$Current_Bias[s70$Scenario == "higher" & s70$Pipeline == "HAL_GCOMP"], mean(hg$Estimate)) &&
        near(s70$Spec2025_Exactly_Zero_pct[s70$Scenario == "higher" & s70$Pipeline == "HAL_GCOMP"], 100 * mean(hg$GCOMP_PenalizedA_Estimate == 0)))
check("written as sa7_hal2025.csv (FINAL) and sa7_hal2025_INTERIM.csv (INTERIM)",
      file.exists(file.path(OUT2, "sa7_hal2025.csv")) && file.exists(file.path(OUT, "sa7_hal2025_INTERIM.csv")) &&
        !file.exists(file.path(OUT, "sa7_hal2025.csv")))
check("report_info lists the SA7 sets", identical(kv_read(file.path(OUT2, "report_info.txt"))[["sa7_hal2025_sets"]],
                                                  "higher:common:11/12,lowerExp:common:11/12,lowerOut:common:11/12"))
check("denominators list the SA7 n", with(res0$tables$denominators, sum(Metric == "SA7 (current and 2025 specification)") == 6 &&
                                            all(n[Metric == "SA7 (current and 2025 specification)"] == N - 1)))
rraw <- build(BASE, route = "raw")
num7 <- names(s70)[vapply(s70, is.numeric, TRUE)]
check("raw route gives the same SA7 numbers as the combined route",
      all(vapply(num7, function(k) near(rraw$tables$sa7_hal2025[[k]], s70[[k]]) ||
                   identical(is.na(rraw$tables$sa7_hal2025[[k]]), is.na(s70[[k]])) && all(is.na(s70[[k]])), TRUE)))
v <- copy_tree(BASE, V("partial_hal"))
for (sfx in c("", "_psdiag")) {
  f <- file.path(v, "results", "combined", sprintf("hal_higher%s.rds", sfx)); x <- readRDS(f); saveRDS(x[x$Data_ID <= 8, ], f)
}
f <- file.path(v, "results", "combined", "hal_higher_boot.rds"); x <- readRDS(f); saveRDS(x[as.integer(names(x)) <= 8], f)
ch <- cells; ch$higher$hal$rows <- ch$higher$hal$rows[ch$higher$hal$rows$Data_ID <= 8, ]
write_collect(v, ch, N, exit = 1L, verdict = "INCOMPLETE")
unlink(list.files(file.path(v, "results", "summary"), pattern = "^performance", full.names = TRUE))
r <- build(v)
s7p <- r$tables$sa7_hal2025
check("partial HAL cell: SA7 on HAL's own 8 replicates (7 with 2025 values), INTERIM, Inputs_Complete FALSE; other scenarios on C",
      r$status == "INTERIM" && all(s7p$Set[s7p$Scenario == "higher"] == "HAL own") && all(s7p$n_base[s7p$Scenario == "higher"] == 8) &&
        all(s7p$n[s7p$Scenario == "higher"] == 7) && !any(s7p$Inputs_Complete[s7p$Scenario == "higher"]) &&
        all(s7p$Status == "INTERIM") && all(s7p$Set[s7p$Scenario != "higher"] == "common"))
r <- build(V("missing_cell"), accept_recorded_failures = TRUE)
s7m <- r$tables$sa7_hal2025
check("absent HAL cell: SA7 rows with n_base 0 and NA metrics", all(s7m$n_base[s7m$Scenario == "lowerOut"] == 0) &&
        all(is.na(s7m$Current_Bias[s7m$Scenario == "lowerOut"])))

# =============================================================================
cat(sprintf("\n%d passed, %d failed\n", PASS, length(FAILED)))
if (length(FAILED)) {
  cat("failed:\n", paste0("  - ", FAILED, collapse = "\n"), "\n", sep = "")
  quit(save = "no", status = 1)
}
