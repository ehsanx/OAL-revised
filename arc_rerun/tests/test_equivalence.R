# =============================================================================
# test_equivalence.R -- prove the port did not change any estimator.
#
#   Rscript tests/test_equivalence.R [n]        (default n = 1200)
#
# For one replicate of the NEW data-generating process, each pipeline is run
# twice from the same seed: once with the ORIGINAL 2025 function (taken
# verbatim from reference/original_scripts/) and once with the ported
# function in R/methods/.
# Estimates, SEs and intervals must agree exactly (tolerance 1e-10). The
# original TMLE calls run under the 2025 targeting default (see the shim below).
#
# HAL is compared with the 2025 specification switched back on
# (hal_unpenalize_A = FALSE, no diagnostic fit): the outcome fit, the PS fit,
# the G-computation point estimate and the TMLE row must match. (The ported
# function runs the bootstrap after TMLE instead of before it, so G-computation
# bootstrap draws use a different stretch of the random stream by design.)
# Both pre-processing comparisons (zero_var_cols() against caret, and the 2025
# create_analysis_data(), which itself needs caret) run only when caret loads.
# setup_login.sh does not install caret, so "SKIP  caret not installed" is
# expected on Sockeye unless another project put caret in the shared default
# library (see the equivalence workflow in the README).
#
# On "EQUIVALENCE TESTS PASSED" it writes results/EQUIVALENCE_PASSED: date=,
# host=, n=, setup_md5= (md5 of setup_record.txt as this run started, or
# "none") and one line "method=<m> code_md5=<md5>" per method in cfg$methods
# (code_md5 is platform-specific: compare Sockeye with Sockeye). Any earlier
# marker is removed at the start, so a failed or interrupted run leaves none.
# =============================================================================

source("R/setup.R")
equiv_marker <- file.path(CFG$root, "results", "EQUIVALENCE_PASSED")
unlink(equiv_marker)
# the package versions this run tests are those of the setup record now
setup_md5 <- file_md5(file.path(CFG$root, "setup_record.txt"))
if (is.na(setup_md5)) setup_md5 <- "none"
# The original scripts call several functions unqualified (tmle, cv.glmnet, auc,
# ctmleGeneral, ...) after attaching their packages at the top of the script.
suppressPackageStartupMessages({
  library(glmnet); library(Matrix); library(tmle); library(WeightIt); library(sandwich)
  library(ctmle); library(pROC); library(lqa); library(hal9001); library(boot)
})
args <- commandArgs(trailingOnly = TRUE)
n_test <- if (length(args)) as.integer(args[1]) else 1200L
cfg <- CFG
cfg$replicate_size <- n_test
cfg$n_boot <- 3L

n_fail <- 0L
check <- function(cond, what) {
  cat(if (isTRUE(cond)) "  PASS  " else "  FAIL  ", what, "\n", sep = "")
  if (!isTRUE(cond)) n_fail <<- n_fail + 1L
}
same <- function(a, b) isTRUE(all.equal(unname(as.numeric(a)), unname(as.numeric(b)), tolerance = 1e-10))
quiet <- function(expr) { r <- NULL; utils::capture.output(r <- suppressMessages(suppressWarnings(expr))); r }

# Load only the function definitions from an original script (no top-level runs).
load_original <- function(file) {
  env <- new.env(parent = globalenv())
  for (e in parse(file)) {
    if (is.call(e) && identical(e[[1]], as.name("<-")) && is.call(e[[3]]) &&
        identical(e[[3]][[1]], as.name("function"))) {
      eval(e, envir = env)
    }
  }
  env
}
orig <- lapply(c(lasso = "lasso", cclasso = "cclasso", oal = "oal", glider = "glider", hal = "hal"),
               function(m) load_original(file.path("reference", "original_scripts", paste0(m, "_nhanes_scenario.R"))))
# The 2025 runs used tmle 2.0.1.1, whose default targeting is target.gwt = TRUE;
# the pinned tmle 2.1.1 defaults to FALSE. tmle 2.1.1 with target.gwt = TRUE
# reproduces 2.0.1.1 exactly (tests/test_tmle_version.R), so the original
# functions are run with that shim: the comparison is against the 2025 estimator.
for (m in c("lasso", "cclasso", "hal")) {
  assign("tmle", function(...) tmle::tmle(..., target.gwt = TRUE), envir = orig[[m]])
}

# one replicate from the corrected DGP
anchor <- load_anchor(cfg)
dgp <- build_dgp(anchor, get_scenario(cfg, "higher"), cfg)
g <- generate_replicate(dgp, anchor, 7L, cfg)
sim_data <- g$data
prep <- prepare_replicate(sim_data, cfg)
cat(sprintf("test replicate: n = %d, %d covariates after screening (%d proxies)\n\n",
            nrow(sim_data), length(prep$cov_names), length(prep$proxy_names)))

cat("== pre-processing ==\n")
if (requireNamespace("caret", quietly = TRUE)) {
  X <- model.matrix(as.formula(paste("~", paste(c(cfg$inv_covs, names(sim_data)[startsWith(names(sim_data), "rec_dx_")]), collapse = "+"))), sim_data)[, -1]
  check(identical(unname(zero_var_cols(X)), unname(which(caret::nearZeroVar(X, saveMetrics = TRUE)$zeroVar))),
        "zero_var_cols() == caret::nearZeroVar(...)$zeroVar")
  pn <- names(sim_data)[startsWith(names(sim_data), "rec_dx_")]
  o <- quiet(orig$lasso$create_analysis_data(sim_data, "exposure", "outcome", c(cfg$inv_covs, pn), min_freq = 20))
  check(identical(o$analysis_df, prep$analysis_df) && identical(o$final_cov_names, prep$cov_names),
        "create_analysis_data(): identical analysis data and covariate names")
} else {
  cat("  SKIP  caret not installed; pre-processing comparison skipped\n")
}

seed <- 4242L
cmp_rows <- function(o, n, label) {
  o <- o[order(o$Method), ]; n <- n[order(n$Method), ]
  check(identical(as.character(o$Method), as.character(n$Method)), paste(label, "same pipelines"))
  for (k in c("Estimate", "SE", "CI.Lower", "CI.Upper")) check(same(o[[k]], n[[k]]), paste(label, k, "identical"))
}

cat("\n== LASSO (4 pipelines) ==\n")
set_rep_seed(seed)
o <- quiet(orig$lasso$run_lasso_suite(data = prep$analysis_df, investigator_covs = prep$investigator_covs,
                                      proxy_names = prep$proxy_names, methods = c("lasso_iptw", "lasso_tmle"),
                                      type_measures = c("deviance", "mse")))$results
set_rep_seed(seed); n <- quiet(method_lasso(sim_data, prep, cfg))$rows
cmp_rows(o, n, "lasso:")

cat("\n== C-TMLE and CV-LASSO TMLE ==\n")
set_rep_seed(seed)
o <- quiet(orig$cclasso$run_cclasso_tmle_analysis(data = prep$analysis_df, covariate_names = prep$cov_names,
                                                  proxy_names = prep$proxy_names))$summary_results
set_rep_seed(seed); n <- quiet(method_cclasso(sim_data, prep, cfg))$rows
cmp_rows(o, n, "cclasso:")

cat("\n== OAL (3 bootstrap resamples) ==\n")
set_rep_seed(seed)
o <- quiet(orig$oal$run_outcome_adaptive_lasso(data = prep$analysis_df, cov_names = prep$cov_names,
                                               proxy_cov_names = prep$proxy_names, n_boot = 3,
                                               lambda_grid = seq(-26, -18, by = 2)))
set_rep_seed(seed); n <- quiet(method_oal(sim_data, prep, cfg))$rows
cmp_rows(o, n, "oal:")

cat("\n== GLiDeR (3 bootstrap resamples) ==\n")
# The original sources "../../sources/GLiDeR_Rfunctions.txt" relative to its working directory.
gl <- file.path(tempdir(), "glider_eq"); dir.create(file.path(gl, "a", "b"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(gl, "sources"), showWarnings = FALSE)
invisible(file.copy(cfg$glider_source, file.path(gl, "sources", "GLiDeR_Rfunctions.txt"), overwrite = TRUE))
owd <- setwd(file.path(gl, "a", "b"))
set_rep_seed(seed)
o <- quiet(orig$glider$run_glider_analysis(data = prep$analysis_df, investigator_covs = prep$investigator_covs,
                                           proxy_names = prep$proxy_names, n_boot = 3))$results
setwd(owd)
set_rep_seed(seed); n <- quiet(method_glider(sim_data, prep, cfg))$rows
cmp_rows(o, n, "glider:")

cat("\n== HAL with the 2025 specification (treatment penalized) ==\n")
W <- as.matrix(prep$analysis_df[, prep$cov_names]); A <- prep$analysis_df$exposure; Y <- prep$analysis_df$outcome
set_rep_seed(seed); oq <- quiet(orig$hal$fit_hal_Q_model(Y, A, W, 1, "binomial"))
set_rep_seed(seed); nq <- quiet(fit_hal_Q_model(Y, A, W, 1, "binomial", unpenalize_A = FALSE))
check(same(oq$Q0W, nq$Q0W) && same(oq$Q1W, nq$Q1W), "hal: outcome-model predictions identical")
set_rep_seed(seed); og <- quiet(orig$hal$fit_hal_g_model(A, W, 1))
set_rep_seed(seed); ng <- quiet(fit_hal_g_model(A, W, 1))
check(same(og$g1W, ng$g1W), "hal: propensity-model predictions identical")
check(identical(sort(orig$hal$get_hal_selected_vars(oq$hal_fit)), sort(get_hal_selected_vars(nq$hal_fit))),
      "hal: selected-variable extraction identical (penalized-treatment fit)")

cfg_legacy <- cfg
cfg_legacy$hal_unpenalize_A <- FALSE; cfg_legacy$hal_penalized_A_diagnostic <- FALSE
cfg_legacy$hal_tmle_share_Q <- TRUE; cfg_legacy$n_boot <- 2L
set_rep_seed(seed)
o_t <- quiet(orig$hal$run_hal_analysis(data = prep$analysis_df, cov_names = prep$cov_names,
                                       proxy_cov_names = prep$proxy_names, n_boot = 2, max_degree = 1,
                                       methods = "tmle"))$summary_df
set_rep_seed(seed); n_all <- quiet(method_hal(sim_data, prep, cfg_legacy))$rows
nt <- n_all[n_all$Method == "HAL_TMLE", ]
check(same(o_t$tmle.hal_tmle_estimate, nt$Estimate) && same(o_t$tmle.hal_tmle_se, nt$SE) &&
        same(o_t$tmle.hal_tmle_ci_lower, nt$CI.Lower) && same(o_t$tmle.hal_tmle_ci_upper, nt$CI.Upper),
      "hal: HAL-TMLE estimate, SE and interval identical")
set_rep_seed(seed)
o_g <- quiet(orig$hal$run_hal_analysis(data = prep$analysis_df, cov_names = prep$cov_names,
                                       proxy_cov_names = prep$proxy_names, n_boot = 2, max_degree = 1,
                                       methods = "gcomp"))$summary_df
check(same(o_g$gcomp.hal_gcomp_estimate, n_all$Estimate[n_all$Method == "HAL_GCOMP"]),
      "hal: G-computation point estimate identical")

cat("\n== HAL with the revised specification (treatment unpenalized) ==\n")
set_rep_seed(seed); nu <- quiet(method_hal(sim_data, prep, cfg))$rows
gu <- nu[nu$Method == "HAL_GCOMP", ]
check(is.finite(gu$Estimate) && is.finite(gu$A_Coef_LogOdds), "hal: runs; treatment coefficient recorded")
check(is.finite(gu$GCOMP_PenalizedA_Estimate), "hal: 2025-specification diagnostic recorded")
# (The diagnostic fit runs after the revised fit, so it uses different CV folds
#  from a standalone 2025-specification run; equality is not expected.)
cat(sprintf("        revised G-comp estimate %.5f (A log-odds %.4f); 2025-spec estimate %.5f\n",
            gu$Estimate, gu$A_Coef_LogOdds, gu$GCOMP_PenalizedA_Estimate))

if (n_fail == 0) {
  marker <- c(paste0("date=", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
              paste0("host=", Sys.info()[["nodename"]]),
              paste0("n=", n_test),
              paste0("setup_md5=", setup_md5),
              sprintf("method=%s code_md5=%s", cfg$methods,
                      vapply(cfg$methods, function(m) code_md5(cfg, m), character(1))))
  # binary write (LF on every platform), read back, then renamed into place
  dir.create(dirname(equiv_marker), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(".EQUIVALENCE_PASSED.", tmpdir = dirname(equiv_marker))
  ok <- tryCatch({
    writeBin(charToRaw(paste0(marker, "\n", collapse = "")), tmp)
    identical(readLines(tmp), marker) && file.rename(tmp, equiv_marker)
  }, error = function(e) FALSE, warning = function(w) FALSE)
  if (!isTRUE(ok)) { unlink(tmp); stop("could not write ", equiv_marker, call. = FALSE) }
  cat("\ncode_md5 of every method written to ", equiv_marker, "\n", sep = "")
} else unlink(equiv_marker)
cat("\n", if (n_fail == 0) "EQUIVALENCE TESTS PASSED" else sprintf("EQUIVALENCE TESTS FAILED (%d)", n_fail), "\n", sep = "")
quit(status = if (n_fail == 0) 0 else 1)
