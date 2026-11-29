# =============================================================================
# report_lib.R -- the paper-side reporting layer for the 2026 corrected re-run
# of the simulation: turns the Sockeye outputs into the paper's tables.
#
# Plain base R. The repository README describes the inputs, the FINAL/INTERIM
# rule and the outputs. The classification rules and sensitivity analyses are
# in Web Appendix C of the Supporting Information.
#
#
# * Every metric that 05_summarize.R also reports is computed by perf() itself,
#   loaded from the frozen arc_rerun/scripts/05_summarize.R after an md5 check
#   (rr_init). Nothing under arc_rerun/ is run or changed.
# * The rr_read_* functions read files; every other function works on the
#   in-memory list returned by rr_read_inputs() and touches no file, except
#   rr_write_outputs() and the helpers named as such.
# * Status. The report is FINAL only when every expected cell has all n_sim
#   replicates, no failed row and no error or warning marker, the final
#   collect's verdict is COMPLETE, the summary and bootstrap-quality files of
#   that collect agree with the layer, and the design files check out. Anything
#   else is INTERIM, with the reasons listed. Every output row carries Status.
#   With --accept-recorded-failures, recorded failed rows and deterministic
#   failures give FINAL_RECORDED_FAILURES (own suffix and caption), never FINAL.
# * Incomplete cells. Within a scenario the common set C is built only from the
#   methods whose cell has nothing left to run; the pipelines of the other
#   methods are reported on their own replicates in a separate table
#   (incomplete_own_set) and never enter C, tiers, PCBR or the spread.
# * PCBR above 100 means the bias changed sign, not extra accuracy: every PCBR is
#   reported with the absolute-bias reduction ABR = 100 (1 - |Bias|/|Bias_crude|)
#   and a Sign_Change flag (metrics, spread); Sign_Change_Resolved adds that the
#   adjusted bias is distinguishable from 0 (|Bias| > 2 Bias_MCSE).
# * SA7 (sa7_hal2025): the 2025 HAL specification beside the
#   current HAL pipelines on the same replicates, with paired differences. With
#   truth 0, the 2025 G-computation's exact zeros have zero error, so its lower
#   Bias/EmpSE/RMSE and higher ABR reflect shrinkage to a null truth, not
#   accuracy: SA7 supports only the zero-estimate attribution.
# =============================================================================

# ---- constants -------------------------------------------------------------------

RR <- list(
  methods = c("crude", "lasso", "cclasso", "oal", "glider", "hal"),
  scenarios = c("higher", "lowerExp", "lowerOut"),
  n_sim = 1000L,
  n_boot = 200L,
  n_rep_size = 4500L,            # n per replicate: sets the PS bound b = 5 / (sqrt(n) log n)
  rows_per_rep = c(crude = 1L, lasso = 4L, cclasso = 2L, oal = 1L, glider = 1L, hal = 2L),
  cov_target = 95,
  tier_cuts = c(60, 3600),       # compute tiers, seconds
  emp_seed = 12345L,
  # md5 of the reference files (LF line endings)
  ref_md5 = c("scripts/05_summarize.R" = "ee771107fbabe67f3e8c4649d085d1f6",
              "scripts/04_collect.R" = "babd28d908ccf26cec4f547e38b0b77d",
              "scripts/check_boot_quality.R" = "eb070e81d12f7933fac9ed082ac99c14",
              "scripts/06_time_records.R" = "6094eeb65b01683ccc9b309055073755",
              "R/utils.R" = "1a9d3113f6c9f0d581fe492ea483c0ed"),
  perf_lines = c(49L, 70L),
  # Design values, to the digits shown: expected crude bias and the
  # screening bias floor (g-comp, IPTW, AIPW); dgp_report.txt must match them
  design_notes = list(
    higher   = c(crude_bias = 0.0810, gcomp = 0.0024, iptw = 0.0022, aipw = 0.0022),
    lowerExp = c(crude_bias = 0.0975, gcomp = 0.0026, iptw = 0.0036, aipw = 0.0022),
    lowerOut = c(crude_bias = 0.0544, gcomp = 0.0014, iptw = 0.0016, aipw = 0.0014)),
  design_digits = 4L
)

# Report statuses. FINAL: every check passes. FINAL_RECORDED_FAILURES: every
# check passes except recorded failed rows or deterministic failures, accepted with
# --accept-recorded-failures; its own file suffix and caption clause.
# INTERIM: anything else. FALLBACK is reserved for the PD9 route and never issued.
RR_STATUS_RF <- "FINAL_RECORDED_FAILURES"
RR_FINAL_LIKE <- c("FINAL", RR_STATUS_RF)
# Caption prefixes; rmd_loaders.R uses the same strings (tests/test_rmd_loaders.R checks it).
RR_INTERIM_PREFIX <- "INTERIM (not final; not for interpretation): "
RR_RF_PREFIX <- "FINAL with recorded failures (replicates without a usable result leave the common set; see the notes): "

# The 11 pipelines, in display order
RR_PIPELINES <- data.frame(
  Pipeline = c("LASSO_IPTW (deviance)", "LASSO_IPTW (mse)", "LASSO_TMLE (deviance)", "LASSO_TMLE (mse)",
               "TMLE (CV-LASSO)", "C-TMLE1 (Collaborative)", "OAL_IPTW", "GLiDeR", "HAL_GCOMP", "HAL_TMLE",
               "Crude (unadjusted)"),
  Method_ID = c("lasso_iptw_deviance", "lasso_iptw_mse", "lasso_tmle_deviance", "lasso_tmle_mse",
                "tmle_cvlasso", "ctmle_collab", "oal_iptw", "glider", "hal_gcomp", "hal_tmle", "crude"),
  Method_Family = c("lasso", "lasso", "lasso", "lasso", "cclasso", "cclasso", "oal", "glider", "hal", "hal",
                    "crude"),
  CI_Type = c("wald-sandwich", "wald-sandwich", "wald-ic", "wald-ic", "wald-ic", "wald-ic",
              "percentile-bootstrap", "percentile-bootstrap", "percentile-bootstrap", "wald-ic", "wald-unpooled"),
  PS_model = c("lasso_deviance", "lasso_mse", "lasso_deviance", "lasso_mse", "standard", "collaborative",
               "oal", "glider", NA, "hal_g", NA),
  Role = c(rep("adjusted", 10), "reference-crude"),
  Pipeline_Order = 1:11,
  stringsAsFactors = FALSE)

RR_REFERENCE_ROWS <- data.frame(
  Pipeline = c("Oracle g-computation", "Oracle IPTW", "Floor g-computation", "Floor IPTW", "Floor AIPW"),
  Method_ID = c("oracle_gcomp", "oracle_iptw", "floor_gcomp", "floor_iptw", "floor_aipw"),
  Method_Family = "dgp",
  CI_Type = NA_character_,
  Role = c("reference-oracle", "reference-oracle", "reference-floor", "reference-floor", "reference-floor"),
  Pipeline_Order = 12:16,
  stringsAsFactors = FALSE)

RR_PS_MODELS <- data.frame(
  PS_model = c("lasso_deviance", "lasso_mse", "standard", "collaborative", "oal", "glider", "hal_g"),
  Method_Family = c("lasso", "lasso", "cclasso", "cclasso", "oal", "glider", "hal"),
  Pipelines = c("LASSO_IPTW (deviance); LASSO_TMLE (deviance)", "LASSO_IPTW (mse); LASSO_TMLE (mse)",
                "TMLE (CV-LASSO)", "C-TMLE1 (Collaborative)", "OAL_IPTW", "GLiDeR", "HAL_TMLE"),
  Truncation = c("bounded by ps_trunc", "bounded by ps_trunc", "bounded by ps_trunc", "bounded by ps_trunc",
                 "none", "none", "tmle() bound (summary before the bound)"),
  stringsAsFactors = FALSE)

# SA7: the 2025 HAL specification (treatment penalized in
# the outcome fit), recorded on the HAL rows of the re-run beside the current pipelines. The 2025
# G-computation has no SE (no bootstrap was run for it); its HAL-TMLE uses the same PS as HAL_TMLE.
RR_SA7 <- data.frame(
  Estimator = c("G-computation", "TMLE"),
  Pipeline = c("HAL_GCOMP", "HAL_TMLE"),
  Spec2025_Estimate = c("GCOMP_PenalizedA_Estimate", "TMLE_PenalizedQ_Estimate"),
  Spec2025_SE = c(NA, "TMLE_PenalizedQ_SE"),
  stringsAsFactors = FALSE)

# Columns of 05_summarize.R's performance.csv that the layer must reproduce
RR_SHARED_COLS <- c("n_rep_all", "n_rep", "Truth", "Bias", "Bias_MCSE", "EmpSE", "EmpSE_MCSE", "RMSE", "ModSE",
                    "RelErr_ModSE_pct", "RelErr_ModSE_MCSE", "Cov_Own", "Cov_Own_MCSE", "Cov_Wald",
                    "Cov_Wald_MCSE", "Bound_At_Truth_pct", "Exactly_Truth_pct", "Reject_Null_Wald_pct",
                    "Cov_Own_type6", "Floor_gcomp", "Floor_iptw", "Floor_aipw", "Median_Time_sec")
RR_PERF_COLS <- c("n_rep", "Truth", "Bias", "Bias_MCSE", "EmpSE", "EmpSE_MCSE", "RMSE", "ModSE",
                  "RelErr_ModSE_pct", "RelErr_ModSE_MCSE", "Cov_Own", "Cov_Own_MCSE", "Cov_Wald", "Cov_Wald_MCSE",
                  "Bound_At_Truth_pct", "Exactly_Truth_pct", "Reject_Null_Wald_pct")

# Output columns
RR_COLS <- local({
  key <- c("Pipeline", "Method_ID", "Method_Family", "Role", "Pipeline_Order", "CI_Type", "Truth")
  set_block <- c("Bias", "Bias_MCSE", "EmpSE", "EmpSE_MCSE", "RMSE", "RMSE_MCSE", "Reject_Null_Wald_pct",
                 "Reject_Null_Wald_MCSE", "Bound_At_Truth_pct", "Exactly_Truth_pct")
  q_block <- c("ModSE", "RelErr_ModSE_pct", "RelErr_ModSE_MCSE", "EmpSE_Q1", "Cov_Own", "Cov_Own_MCSE",
               "Cov_Wald", "Cov_Wald_MCSE", "n_type6", "Cov_Own_type6", "Cov_Own_type6_MCSE", "Cov_BE_Own",
               "Cov_BE_Own_MCSE", "Cov_BE_Wald", "Cov_BE_Wald_MCSE")
  q1_rule <- c("Q1_n_flagged_all", "Q1_min_successful", "Q1_failed_draws_pct", "Q1_sum_boot_errors")
  repro <- c("n_rep_all", "ModSE_all", "RelErr_ModSE_pct_all", "RelErr_ModSE_MCSE_all", "Cov_Own_all",
             "Cov_Own_MCSE_all", "Cov_Wald_all", "Cov_Wald_MCSE_all", "Cov_Own_type6_all")
  head3 <- c("Status", "Inputs_Complete", "Scenario")
  # SA7 (the 2025 HAL specification): one block per version, then the paired differences
  sa7_block <- c("Bias", "Bias_MCSE", "EmpSE", "EmpSE_MCSE", "RMSE", "RMSE_MCSE", "ModSE", "RelErr_ModSE_pct",
                 "RelErr_ModSE_MCSE", "Cov_Wald", "Cov_Wald_MCSE", "Exactly_Zero_pct", "Exactly_Zero_MCSE")
  sa7_diff <- c("Diff_Bias", "Diff_Bias_MCSE", "Diff_AbsBias", "Diff_AbsBias_MCSE", "Diff_EmpSE", "Diff_EmpSE_MCSE",
                "rho", "Diff_RMSE", "Diff_RMSE_MCSE", "Diff_ModSE", "Diff_ModSE_MCSE", "Diff_RelErr_ModSE_pct",
                "Diff_RelErr_ModSE_MCSE", "Diff_Cov_Wald", "Diff_Cov_Wald_MCSE", "Diff_Exactly_Zero_pct",
                "Diff_Exactly_Zero_MCSE")
  list(
    metrics = c(head3, key, "n_common", set_block, "R_ratio", "PCBR", "PCBR_MCSE", "ABR", "ABR_MCSE", "Sign_Change",
                "Sign_Change_Resolved", "n_Q1", q_block,
                "Q1_n_flagged_common", q1_rule, "Q1_flagged_ids", repro,
                "Floor_gcomp", "Floor_iptw", "Floor_aipw", "Median_Time_sec", "n_resumed_common"),
    own_set = c(head3, key, "n_own", set_block, "n_own_Q1", q_block, "Q1_n_flagged_own", q1_rule,
                "Median_Time_sec", "n_resumed_own"),
    incomplete_own_set = c(head3, key, "Cell_Done", "Cell_Expected", "Cell_Missing", "Cell_Nothing_Left_To_Run",
                           "Absent", "n_own", set_block, "n_own_Q1", q_block, "Q1_n_flagged_own", q1_rule,
                           "Median_Time_sec", "n_resumed_own"),
    spread = c(head3, "n_common", "Bias_crude", "Pipeline_Rmax", "Pipeline_Rmin", "S", "S_MCSE", "PCBR_min",
               "PCBR_max", "ABR_min", "ABR_max", "n_sign_change", "n_sign_change_resolved", "Sign_Change_Pipelines",
               "n_adjusted"),
    sa7_hal2025 = c(head3, "Estimator", "Pipeline", "Spec2025_Columns", "Set", "n_base", "n_2025_nonfinite", "n",
                    "Truth", paste0("Current_", sa7_block), paste0("Spec2025_", sa7_block), sa7_diff, "Bias_crude",
                    "Current_ABR", "Current_ABR_MCSE", "Current_Sign_Change", "Spec2025_ABR", "Spec2025_ABR_MCSE",
                    "Spec2025_Sign_Change"),
    denominators = c(head3, "Pipeline", "Role", "Metric", "Set", "n", "n_expected"),
    categories = c(head3, "Pipeline", "Pipeline_Order", "n_Q1", "Cov_Own", "Cov_Own_MCSE", "Cov_Wald",
                   "Cov_Wald_MCSE", "Cov_Own_type6", "Cov_Own_type6_MCSE", "Cov_type6_Diff", "Cov_type6_Diff_MCSE",
                   "RelErr_ModSE_pct", "RelErr_ModSE_MCSE", "Cov_BE_Own", "Cov_BE_Own_MCSE", "Cov_BE_Diff",
                   "Cov_BE_Diff_MCSE", "Category", "Category_Wald",
                   "Category_type6", "Cov_MCSE_Zero", "FiniteB_Mark", "Attribution", "r", "r_MCSE", "q",
                   "q_MCSE", "Median_Adjusted_RMSE", "Point_Accuracy", "Point_Borderline"),
    tiers = c(head3, "Metric", "Pipeline", "Value", "Tier", "Anchor", "n_common"),
    pairs = c(head3, "Metric", "Pipeline_a", "Pipeline_b", "Stat", "MCSE", "rho", "Differ", "n_common"),
    psdiag_summary = c(head3, "Set", "PS_model", "Pipelines", "Truncation", "n", "n_missing", "median_max_weight",
                       "p90_max_weight", "max_max_weight", "median_min_ess", "median_ess_treated",
                       "median_ess_control", "mean_frac_at_lower", "mean_frac_at_upper", "pct_reps_any_at_bound",
                       "median_min", "median_min_among_treated", "median_max_among_control",
                       "median_frac_raw_below_bound", "median_frac_raw_above_bound", "median_max_weight_eff",
                       "max_max_weight_eff", "mean_frac_bounded_eff", "pct_reps_capped_eff", "median_min_ess_eff",
                       "median_ess_treated_eff", "median_ess_control_eff", "n_eff", "Eff_ESS_Source"),
    completeness = c("Status", "Inputs_Complete", "Level", "Scenario", "Method_Family", "Pipeline", "Expected",
                     "Done", "Error", "Error_Known", "Missing", "First_Missing", "Row_Error_Reps", "Row_Error_IDs",
                     "Warn_Markers", "Unreadable", "Warnings", "Structure_Problems", "Boot_Below_90pct",
                     "Legacy_Copy", "Cell_Final", "Nothing_Left_To_Run", "Strict_Complete", "Source", "Rows",
                     "N_Finite", "N_Error_Col", "N_Common", "In_Common_Set", "Q1_Flagged_All", "Absent"),
    empirical = c("Status", "Inputs_Complete", "Pipeline", "Method_ID", "Method_Family", "Role", "Estimate", "SE",
                  "CI_Type", "CI.Lower", "CI.Upper", "Wald.Lower", "Wald.Upper", "Diff_From_Crude",
                  "Pct_Diff_From_Crude", "N_Successful_Boots", "Q1_Flag", "Computation_Time_sec",
                  "Pipeline_Time_sec", "Resumed", "cpus", "host", "Compute_Tier", "Tier_Borderline", "Source"),
    reproduction = c("Status", "Inputs_Complete", "Scenario", "Method", "CI_Type", RR_SHARED_COLS)
  )
})

# ---- small helpers -----------------------------------------------------------------

.or <- function(a, b) if (is.null(a) || !length(a)) b else a
.scalar <- function(x, default = NA) if (is.null(x) || !length(x)) default else x[[1]]
.csv_set <- function(x) if (is.null(x) || is.na(x) || !nzchar(x)) character(0) else strsplit(x, ",")[[1]]
.ids_txt <- function(x, k = 10L) {
  x <- sort(unique(x))
  paste0(paste(utils::head(x, k), collapse = ","), if (length(x) > k) ",..." else "")
}
.nan_na <- function(x) { x[is.nan(x)] <- NA; x }
.med <- function(v) if (length(v) && any(!is.na(v))) stats::median(v, na.rm = TRUE) else NA_real_
.mean <- function(v) if (length(v) && any(!is.na(v))) mean(v, na.rm = TRUE) else NA_real_
.col <- function(d, name, fill = NA) if (name %in% names(d)) d[[name]] else rep(fill, nrow(d))

# Align a data frame to a column list: add missing columns as NA, keep the given order.
rr_align <- function(df, cols) {
  if (is.null(df)) df <- data.frame()
  n <- nrow(df)
  out <- lapply(cols, function(k) if (k %in% names(df)) df[[k]] else rep(NA, n))
  out <- as.data.frame(stats::setNames(out, cols), stringsAsFactors = FALSE, optional = TRUE)
  names(out) <- cols
  rownames(out) <- NULL
  out
}
rr_rbind <- function(lst, cols) {
  lst <- Filter(function(d) is.data.frame(d) && nrow(d) > 0, lst)
  if (!length(lst)) return(rr_align(NULL, cols))
  out <- do.call(rbind, lapply(lst, rr_align, cols = cols))
  rownames(out) <- NULL
  out
}

# key=value files (collect_result.txt, performance_info.txt, GATE_PASSED_<s>); a value may contain "="
kv_read <- function(f) {
  x <- readLines(f, warn = FALSE)
  x <- x[grepl("=", x, fixed = TRUE)]
  stats::setNames(sub("^[^=]*=", "", x), sub("=.*$", "", x))
}

# ---- frozen reference functions -----------------------------------------------------

# Load ONE top-level function from a frozen script without running the script
#. Refuses a file whose md5 differs from `md5`.
load_reference_fun <- function(file, name, md5 = NULL) {
  if (!file.exists(file)) stop("reference file not found: ", file, call. = FALSE)
  if (!is.null(md5)) {
    got <- unname(tools::md5sum(file))
    if (!identical(got, unname(md5))) {
      stop("reference file ", file, " has md5 ", got, ", expected ", md5, " (the frozen bundle changed?)", call. = FALSE)
    }
  }
  ex <- parse(file, keep.source = TRUE)
  hit <- which(vapply(ex, function(e) {
    is.call(e) && length(e) >= 3 && is.name(e[[1]]) && as.character(e[[1]]) %in% c("<-", "=") &&
      identical(e[[2]], as.name(name))
  }, logical(1)))
  if (length(hit) != 1) stop("expected one top-level assignment to ", name, " in ", file, call. = FALSE)
  # stats::sd/var, then base through the namespace chain: a global sd() or mean() cannot shadow them
  env <- new.env(parent = asNamespace("stats"))
  eval(ex[[hit]], envir = env)
  f <- get(name, envir = env)
  sr <- attr(ex, "srcref")[[hit]]
  attr(f, "lines") <- c(sr[1], sr[3])
  f
}

.rr <- new.env(parent = emptyenv())

# Check the md5 of every frozen reference file, then load perf() (05_summarize.R),
# bind_rows_fill() (R/utils.R) and need_ok() (check_boot_quality.R).
rr_init <- function(arc_dir) {
  arc_dir <- normalizePath(arc_dir, winslash = "/", mustWork = TRUE)
  files <- file.path(arc_dir, names(RR$ref_md5))
  got <- unname(tools::md5sum(files))
  bad <- names(RR$ref_md5)[is.na(got) | got != RR$ref_md5]
  if (length(bad)) {
    stop("frozen reference file(s) missing or changed (md5): ", paste(bad, collapse = ", "), call. = FALSE)
  }
  .rr$perf <- load_reference_fun(file.path(arc_dir, "scripts", "05_summarize.R"), "perf",
                                 RR$ref_md5[["scripts/05_summarize.R"]])
  if (!identical(as.integer(attr(.rr$perf, "lines")), RR$perf_lines)) {
    stop("perf() is not at lines ", paste(RR$perf_lines, collapse = "-"), " of 05_summarize.R", call. = FALSE)
  }
  .rr$bind_rows_fill <- load_reference_fun(file.path(arc_dir, "R", "utils.R"), "bind_rows_fill",
                                           RR$ref_md5[["R/utils.R"]])
  .rr$need_ok <- load_reference_fun(file.path(arc_dir, "scripts", "check_boot_quality.R"), "need_ok",
                                    RR$ref_md5[["scripts/check_boot_quality.R"]])
  .rr$arc_dir <- arc_dir
  .rr$md5 <- stats::setNames(got, names(RR$ref_md5))
  invisible(TRUE)
}
rr_ref <- function(name) {
  f <- get0(name, envir = .rr, inherits = FALSE)
  if (is.null(f)) stop("call rr_init(<arc_rerun folder>) first", call. = FALSE)
  f
}
rr_bind <- function(dfs) rr_ref("bind_rows_fill")(dfs)

# ---- readers (the only functions besides rr_write_outputs that touch files) ---------

.empty_cell <- function(m, s, source, n_sim) {
  list(method = m, scenario = s, source = source, present = FALSE, rows = NULL, boot = NULL, psdiag = NULL,
       meta = NULL, done = integer(0), error = integer(0), errors = NULL, warn = integer(0),
       unreadable = character(0), missing = seq_len(n_sim), folder = FALSE)
}

.meta_row <- function(meta, file_rep) {
  pk <- meta$session$packages
  data.frame(file_rep = file_rep, rep = as.integer(.scalar(meta$rep)), reduced = .scalar(meta$reduced),
             n_boot = as.integer(.scalar(meta$n_boot)), hal_unpenalize_A = .scalar(meta$hal_unpenalize_A),
             tmle_target_gwt = .scalar(meta$tmle_target_gwt), code_md5 = as.character(.scalar(meta$code_md5)),
             data_md5 = as.character(.scalar(meta$data_md5)), truth_md5 = as.character(.scalar(meta$truth_md5)),
             dgp_md5 = as.character(.scalar(meta$dgp_md5)), row_problems = as.character(.scalar(meta$row_problems, "")),
             packages = paste(pk, collapse = ";"), host = as.character(.scalar(meta$session$host)),
             elapsed_sec = as.numeric(.scalar(meta$elapsed_sec)), stringsAsFactors = FALSE)
}

# Route "raw": gather results/raw/<m>/<s>/rep_NNNN.rds in memory as 04_collect.R
# lines 114-134 do. Large extras (PS vectors) are dropped as each file is read.
rr_read_cell_raw <- function(root, m, s, n_sim = RR$n_sim) {
  d <- file.path(root, "results", "raw", m, s)
  out <- .empty_cell(m, s, "raw", n_sim)
  if (!dir.exists(d)) return(out)
  out$folder <- TRUE
  files <- sort(list.files(d, pattern = "^rep_[0-9]+[.]rds$", full.names = TRUE))
  efiles <- sort(list.files(d, pattern = "^rep_[0-9]+[.]error[.]rds$", full.names = TRUE))
  wfiles <- list.files(d, pattern = "^rep_[0-9]+[.]warn[.]rds$")
  ids_all <- as.integer(sub("^rep_([0-9]+)[.]rds$", "\\1", basename(files)))
  k <- length(files)
  rows <- vector("list", k); psd <- vector("list", k); boot <- vector("list", k)
  meta <- vector("list", k); ok <- logical(k)
  for (i in seq_len(k)) {
    x <- tryCatch(readRDS(files[i]), error = function(e) NULL)
    ok[i] <- is.list(x) && is.data.frame(x$rows) && is.list(x$meta) && length(x$meta$rep) == 1
    if (!ok[i]) next
    rows[[i]] <- x$rows
    p <- x$extras$ps_diag
    if (is.data.frame(p) && nrow(p)) psd[[i]] <- cbind(Data_ID = x$meta$rep, p)
    if (!is.null(x$extras$boot_draws)) boot[[i]] <- x$extras$boot_draws
    meta[[i]] <- .meta_row(x$meta, ids_all[i])
  }
  done <- ids_all[ok]
  bl <- stats::setNames(boot[ok], done)
  bl <- Filter(Negate(is.null), bl)
  err_all <- as.integer(sub("^rep_([0-9]+)[.]error[.]rds$", "\\1", basename(efiles)))
  open_err <- efiles[!err_all %in% done]
  errs <- lapply(open_err, function(f) {
    e <- tryCatch(readRDS(f), error = function(e) NULL)
    data.frame(rep = as.integer(sub("^rep_([0-9]+)[.]error[.]rds$", "\\1", basename(f))), readable = !is.null(e),
               env_failure = isTRUE(e$env_failure), worker_failure = isTRUE(e$worker_failure),
               systematic = isTRUE(e$systematic), code_md5 = as.character(.scalar(e$code_md5)),
               data_md5 = as.character(.scalar(e$data_md5)), truth_md5 = as.character(.scalar(e$truth_md5)),
               message = as.character(.scalar(e$message)), stringsAsFactors = FALSE)
  })
  out$present <- length(done) > 0
  out$rows <- rr_bind(rows[ok])
  out$boot <- if (length(bl)) bl else NULL
  out$psdiag <- rr_bind(psd[ok])
  out$meta <- rr_bind(meta[ok])
  out$done <- done
  out$error <- setdiff(err_all, done)
  out$errors <- rr_bind(errs)
  out$warn <- as.integer(sub("^rep_([0-9]+)[.]warn[.]rds$", "\\1", wfiles))
  out$unreadable <- basename(files[!ok])
  out$missing <- setdiff(seq_len(n_sim), c(done, out$error))
  out
}

# Route "combined": the final collect's files.
rr_read_cell_combined <- function(root, m, s, n_sim = RR$n_sim) {
  d <- file.path(root, "results", "combined")
  f <- function(sfx) {
    p <- file.path(d, sprintf("%s_%s%s.rds", m, s, sfx))
    if (file.exists(p)) readRDS(p)
  }
  out <- .empty_cell(m, s, "combined", n_sim)
  out$rows <- f("")
  out$present <- is.data.frame(out$rows) && nrow(out$rows) > 0
  out$boot <- f("_boot")
  out$psdiag <- f("_psdiag")
  out$done <- if (out$present) sort(unique(as.integer(out$rows$Data_ID))) else integer(0)
  out$error <- NA_integer_
  out$missing <- setdiff(seq_len(n_sim), out$done)
  out
}

rr_read_status <- function(root) {
  d <- file.path(root, "results", "combined")
  txt <- c("first_missing", "nonfinite_rows", "error_messages", "warnings", "row_error_reps", "legacy_copy")
  sf <- file.path(d, "collect_status.csv")
  st <- NULL
  if (file.exists(sf)) {
    hdr <- names(utils::read.csv(sf, nrows = 1, check.names = FALSE))
    tc <- intersect(txt, hdr)
    cc <- if (length(tc)) stats::setNames(rep("character", length(tc)), tc) else NA
    st <- utils::read.csv(sf, stringsAsFactors = FALSE, colClasses = cc, na.strings = "NA")
    for (k in intersect(txt, names(st))) st[[k]][is.na(st[[k]])] <- ""
  }
  rf <- file.path(d, "collect_result.txt")
  list(result = if (file.exists(rf)) kv_read(rf), status = st)
}

rr_read_summary <- function(root) {
  d <- file.path(root, "results", "summary")
  rd_csv <- function(f, ...) if (file.exists(file.path(d, f))) utils::read.csv(file.path(d, f), stringsAsFactors = FALSE, ...)
  rd_kv <- function(f) if (file.exists(file.path(d, f))) kv_read(file.path(d, f))
  rd_rds <- function(f) if (file.exists(file.path(d, f))) readRDS(file.path(d, f))
  list(perf = rd_csv("performance.csv"), perf_rds = rd_rds("performance.rds"), info = rd_kv("performance_info.txt"),
       perf_interim = rd_csv("performance_INTERIM.csv"), info_interim = rd_kv("performance_INTERIM_info.txt"),
       boot_quality = rd_csv("boot_quality.csv",
                             colClasses = c(flagged_ids = "character", n_boot = "character",
                                            min_required = "character")))
}

rr_read_design <- function(root, s) {
  dd <- file.path(root, "data", "dgp")
  rd <- function(p) if (file.exists(p)) tryCatch(readRDS(p), error = function(e) NULL)
  mf <- file.path(root, "data", "sim", s, "manifest.rds")
  gf <- file.path(dd, paste0("GATE_PASSED_", s))
  list(dgp = rd(file.path(dd, paste0("dgp_", s, ".rds"))),
       oracle = rd(file.path(dd, paste0("oracle_", s, ".rds"))),
       manifest = rd(mf),
       manifest_md5 = if (file.exists(mf)) unname(tools::md5sum(mf)) else NA_character_,
       gate = if (file.exists(gf)) kv_read(gf))
}

rr_read_equivalence <- function(root) {
  f <- file.path(root, "results", "EQUIVALENCE_PASSED")
  if (!file.exists(f)) return(NULL)
  x <- readLines(f, warn = FALSE)
  x <- x[grepl("^method=\\S+ code_md5=\\S+", x)]
  stats::setNames(sub(".*code_md5=(\\S+).*", "\\1", x), sub("^method=(\\S+) .*", "\\1", x))
}

rr_read_empirical <- function(root, methods = RR$methods) {
  d <- file.path(root, "results", "empirical")
  rd <- function(f) {
    p <- file.path(d, f)
    if (file.exists(p)) tryCatch(readRDS(p), error = function(e) NULL)
  }
  per <- lapply(stats::setNames(nm = methods), function(m) {
    x <- rd(paste0(m, ".rds"))
    if (!is.list(x) || !is.data.frame(x$rows)) return(NULL)
    list(rows = x$rows, meta = x$meta[setdiff(names(x$meta), "session")],
         host = as.character(.scalar(x$meta$session$host)))
  })
  list(time_records = rd("time_records.rds"), combined_df = rd("combined_df.rds"),
       time_records_partial = rd("time_records_PARTIAL.rds"), combined_df_partial = rd("combined_df_PARTIAL.rds"),
       per_method = per)
}

# Everything the layer reads, as one in-memory list. `route` is never guessed here.
rr_read_inputs <- function(root, route = c("raw", "combined"), n_sim = RR$n_sim, methods = RR$methods,
                           scenarios = RR$scenarios) {
  route <- match.arg(route)
  root <- normalizePath(root, winslash = "/", mustWork = TRUE)
  rdr <- if (route == "raw") rr_read_cell_raw else rr_read_cell_combined
  cells <- lapply(stats::setNames(nm = scenarios), function(s) {
    lapply(stats::setNames(nm = methods), function(m) rdr(root, m, s, n_sim))
  })
  dd <- file.path(root, "data", "dgp")
  rl <- function(f) if (file.exists(file.path(dd, f))) readLines(file.path(dd, f), warn = FALSE)
  hf <- file.path(root, "results", "hal_effective_psdiag.rds")
  list(root = root, route = route, n_sim = as.integer(n_sim), methods = methods, scenarios = scenarios,
       cells = cells, collect = rr_read_status(root), summary = rr_read_summary(root),
       design = lapply(stats::setNames(nm = scenarios), function(s) rr_read_design(root, s)),
       dgp_report = rl("dgp_report.txt"), dgp_check_report = rl("dgp_check_report.txt"),
       equivalence = rr_read_equivalence(root), empirical = rr_read_empirical(root, methods),
       hal_eff = if (file.exists(hf)) readRDS(hf))
}

# ---- metric primitives ---------------------------------------------------------------

# perf() of 05_summarize.R on a pipeline's rows (NA row for an empty set)
rr_perf <- function(d, truth) {
  if (is.null(d) || !nrow(d)) {
    out <- as.data.frame(stats::setNames(as.list(rep(NA_real_, length(RR_PERF_COLS))), RR_PERF_COLS))
    out$n_rep <- 0L
    out$Truth <- truth
    return(out)
  }
  rr_ref("perf")(d$Estimate, d$SE, d$CI.Lower, d$CI.Upper, d$Wald.Lower, d$Wald.Upper, truth)
}

# MCSE of a percentage at the observed proportion (Morris et al. 2019, Table 6)
rr_pct_mcse <- function(pct, n) {
  p <- pct / 100
  ifelse(is.na(p) | is.na(n) | n < 1, NA_real_, 100 * sqrt(p * (1 - p) / n))
}

# RMSE MCSE: delta method on the MSE MCSE of Morris et al. Table 6
rr_rmse_mcse <- function(err) {
  n <- length(err)
  if (n < 2) return(NA_real_)
  mse <- mean(err^2)
  rmse <- sqrt(mse)
  if (rmse == 0) return(NA_real_)
  sqrt(sum((err^2 - mse)^2) / (n * (n - 1))) / (2 * rmse)
}

rr_need_ok <- function(n_boot = RR$n_boot) rr_ref("need_ok")(n_boot)

# Rule Q1 (see check_boot_quality.R): a percentile-bootstrap
# row with fewer than ceiling(0.9 n_boot) successful draws, or none recorded, is flagged.
rr_q1_flag <- function(d, n_boot = RR$n_boot) {
  if (is.null(d) || !nrow(d)) return(logical(0))
  ns <- .col(d, "N_Successful_Boots")
  d$CI.Type %in% "percentile-bootstrap" & (is.na(ns) | ns < rr_need_ok(n_boot))
}

# Type-6 percentile coverage from the saved draws (05_summarize.R lines 119-133):
# replicates with fewer than 2 non-NA draws are dropped from the mean. `ind` is the per-replicate
# indicator in the order of `ids` (NA where dropped), for the paired type-6 minus own difference.
rr_type6 <- function(ids, draws, truth) {
  if (is.null(draws) || !length(ids)) return(list(n = if (is.null(draws)) NA_integer_ else 0L, cov = NA_real_,
                                                  ind = logical(0)))
  cv <- vapply(as.character(ids), function(id) {
    x <- draws[[id]]
    x <- x[!is.na(x)]
    if (length(x) < 2) return(NA)
    q <- stats::quantile(x, c(0.025, 0.975), type = 6, names = FALSE)
    q[1] <= truth && truth <= q[2]
  }, logical(1))
  list(n = sum(!is.na(cv)), cov = 100 * mean(cv, na.rm = TRUE), ind = unname(cv))
}

# Paired difference of two coverage indicators on the same replicates (x 100): the mean, and the
# MCSE sd(d)/sqrt(n) of the per-replicate difference d (NA with fewer than 2 replicates).
rr_paired_cov_diff <- function(a, b) {
  d <- 100 * (as.numeric(a) - as.numeric(b))
  d <- d[!is.na(d)]
  n <- length(d)
  c(if (n) mean(d) else NA_real_, if (n >= 2) stats::sd(d) / sqrt(n) else NA_real_)
}

# Bias-eliminated coverage: the interval covers the mean estimate over the same set
rr_be_cov <- function(lo, hi, est) {
  if (!length(est)) return(NA_real_)
  m <- mean(est)
  100 * mean(lo <= m & m <= hi)
}

# All set-based metrics of one pipeline on one replicate set S (rows `d`, all finite).
# Shared metrics come from perf(); flagged rows (Q1) stay in Bias/EmpSE/RMSE and
# leave coverage, ModSE and RelErr (the Q1-reduced set Q = S minus flagged).
rr_block <- function(d, truth, draws = NULL, is_boot = FALSE, n_boot = RR$n_boot) {
  if (is.null(d)) d <- data.frame(Data_ID = integer(0))
  d <- d[order(d$Data_ID), , drop = FALSE]
  n <- nrow(d)
  flag <- if (n) rr_q1_flag(d, n_boot) else logical(0)
  pa <- rr_perf(d, truth)
  q <- d[!flag, , drop = FALSE]
  pq <- rr_perf(q, truth)
  t6 <- if (is_boot) rr_type6(q$Data_ID, draws, truth) else list(n = NA_integer_, cov = NA_real_)
  # *_all: exactly as 05_summarize.R (all rows of S, flagged kept)
  t6all <- if (n && all(d$CI.Type == "percentile-bootstrap") && !is.null(draws)) {
    rr_type6(d$Data_ID, draws, truth)$cov
  } else NA_real_
  rej <- pa$Reject_Null_Wald_pct
  be_own <- if (nrow(q)) rr_be_cov(q$CI.Lower, q$CI.Upper, q$Estimate) else NA_real_
  be_wald <- if (nrow(q)) rr_be_cov(q$Wald.Lower, q$Wald.Upper, q$Estimate) else NA_real_
  cov6 <- .nan_na(t6$cov)
  # Paired coverage differences on Q (the categories' reading of PD6): bias-eliminated
  # minus own-interval coverage, and type-6 minus own (type-7) coverage on the replicates with type-6
  # coverage. Same replicates, so the MCSE is that of the per-replicate difference of indicators.
  c7 <- if (nrow(q)) q$CI.Lower <= truth & truth <= q$CI.Upper else logical(0)
  cbe <- if (nrow(q)) { mq <- mean(q$Estimate); q$CI.Lower <= mq & mq <= q$CI.Upper } else logical(0)
  dbe <- rr_paired_cov_diff(cbe, c7)
  d6 <- if (is_boot && length(t6$ind) == length(c7) && length(c7)) rr_paired_cov_diff(t6$ind, c7) else c(NA_real_, NA_real_)
  list(
    n = n, Bias = pa$Bias, Bias_MCSE = pa$Bias_MCSE, EmpSE = pa$EmpSE, EmpSE_MCSE = pa$EmpSE_MCSE,
    RMSE = pa$RMSE, RMSE_MCSE = if (n) rr_rmse_mcse(d$Estimate - truth) else NA_real_,
    Reject_Null_Wald_pct = rej, Reject_Null_Wald_MCSE = rr_pct_mcse(rej, n),
    Bound_At_Truth_pct = pa$Bound_At_Truth_pct, Exactly_Truth_pct = pa$Exactly_Truth_pct,
    n_Q1 = nrow(q), ModSE = pq$ModSE, RelErr_ModSE_pct = pq$RelErr_ModSE_pct,
    RelErr_ModSE_MCSE = pq$RelErr_ModSE_MCSE, EmpSE_Q1 = pq$EmpSE,
    Cov_Own = pq$Cov_Own, Cov_Own_MCSE = pq$Cov_Own_MCSE, Cov_Wald = pq$Cov_Wald, Cov_Wald_MCSE = pq$Cov_Wald_MCSE,
    n_type6 = t6$n, Cov_Own_type6 = cov6, Cov_Own_type6_MCSE = rr_pct_mcse(cov6, t6$n),
    Cov_BE_Own = be_own, Cov_BE_Own_MCSE = rr_pct_mcse(be_own, nrow(q)),
    Cov_BE_Wald = be_wald, Cov_BE_Wald_MCSE = rr_pct_mcse(be_wald, nrow(q)),
    Cov_BE_Diff = dbe[1], Cov_BE_Diff_MCSE = dbe[2], Cov_type6_Diff = d6[1], Cov_type6_Diff_MCSE = d6[2],
    n_flagged = if (is_boot) sum(flag) else NA_integer_,
    flagged_ids = if (is_boot) paste(d$Data_ID[flag], collapse = ",") else NA_character_,
    ModSE_all = pa$ModSE, RelErr_ModSE_pct_all = pa$RelErr_ModSE_pct, RelErr_ModSE_MCSE_all = pa$RelErr_ModSE_MCSE,
    Cov_Own_all = pa$Cov_Own, Cov_Own_MCSE_all = pa$Cov_Own_MCSE, Cov_Wald_all = pa$Cov_Wald,
    Cov_Wald_MCSE_all = pa$Cov_Wald_MCSE, Cov_Own_type6_all = t6all,
    Median_Time_sec = if (n) stats::median(d$Computation_Time_sec, na.rm = TRUE) else NA_real_,
    n_resumed = if (n) sum(!is.na(.col(d, "Boot_Resumed_From"))) else 0L)
}

# Q1 counts over ALL rows of a bootstrap pipeline (as boot_quality.csv counts them)
rr_q1_counts <- function(rows_p, is_boot, n_boot = RR$n_boot) {
  na <- list(Q1_n_flagged_all = NA_integer_, Q1_min_successful = NA_real_, Q1_failed_draws_pct = NA_real_,
             Q1_sum_boot_errors = NA_real_, n_reps = NA_integer_)
  if (!is_boot || is.null(rows_p) || !nrow(rows_p)) return(na)
  ns <- .col(rows_p, "N_Successful_Boots")
  ne <- .col(rows_p, "N_Boot_Errors")
  ok0 <- ifelse(is.na(ns), 0, ns)
  list(Q1_n_flagged_all = sum(rr_q1_flag(rows_p, n_boot)),
       Q1_min_successful = if (all(is.na(ns))) NA_real_ else min(ns, na.rm = TRUE),
       Q1_failed_draws_pct = 100 * sum(n_boot - ok0) / (n_boot * nrow(rows_p)),
       Q1_sum_boot_errors = if (all(is.na(ne))) NA_real_ else sum(ne, na.rm = TRUE),
       n_reps = nrow(rows_p))
}

# ---- paired statistics, tiers, categories (PD4, PD6, PD7, section 7) -----------------

# Paired comparisons on the common set. E: named
# list of estimate vectors aligned by Data_ID, names in display order.
# A degenerate pipeline (constant estimates, EmpSE = 0) has no correlation, so the
# EmpSE log ratio has no MCSE: it differs from a pipeline with EmpSE > 0 (Stat = -Inf
# or Inf), and two pipelines with EmpSE = 0 do not differ. Any other undetermined
# verdict stays NA (rr_tiers reads it as "not different"; report_info counts them).
rr_pairs <- function(E, truth) {
  pn <- names(E)
  out <- list()
  if (length(pn) < 2) return(rr_align(NULL, c("Metric", "Pipeline_a", "Pipeline_b", "Stat", "MCSE", "rho", "Differ")))
  for (i in seq_len(length(pn) - 1)) for (j in seq(i + 1, length(pn))) {
    a <- E[[i]]; b <- E[[j]]; n <- length(a)
    if (length(b) != n) stop("rr_pairs: ", pn[i], " and ", pn[j], " are not aligned (", n, " vs ", length(b), " values)", call. = FALSE)
    sa <- if (mean(a) - truth >= 0) 1 else -1
    sb <- if (mean(b) - truth >= 0) 1 else -1
    d_abs <- sa * (a - truth) - sb * (b - truth)
    d_mse <- (a - truth)^2 - (b - truth)^2
    sd_a <- stats::sd(a); sd_b <- stats::sd(b)
    rho <- if (isTRUE(sd_a > 0 && sd_b > 0)) stats::cor(a, b) else NA_real_
    L <- log(sd_a / sd_b)
    mc <- c(stats::sd(d_abs) / sqrt(n), sqrt((1 - rho^2) / (n - 1)), stats::sd(d_mse) / sqrt(n))
    st <- c(mean(d_abs), L, mean(d_mse))
    differ <- abs(st) > 2 * mc
    if (isTRUE(is.finite(sd_a) && is.finite(sd_b))) {
      if (xor(sd_a == 0, sd_b == 0)) differ[2] <- TRUE
      else if (sd_a == 0 && sd_b == 0) differ[2] <- FALSE
    }
    out[[length(out) + 1]] <- data.frame(Metric = c("abs_bias", "empse", "rmse"), Pipeline_a = pn[i],
                                         Pipeline_b = pn[j], Stat = st, MCSE = mc,
                                         rho = c(NA, rho, NA), Differ = differ,
                                         stringsAsFactors = FALSE)
  }
  do.call(rbind, out)
}

# PD7 tiers by the anchor rule: the anchor is the remaining pipeline with the
# smallest value; its tier is the anchor plus every remaining pipeline that does
# not differ from the ANCHOR; remove them and repeat. `differ` is a symmetric
# logical matrix (dimnames = pipelines); NA counts as "not different".
rr_tiers <- function(values, differ) {
  rem <- names(values)
  tier <- stats::setNames(rep(NA_integer_, length(rem)), rem)
  anchor <- stats::setNames(rep(NA_character_, length(rem)), rem)
  k <- 0L
  while (length(rem)) {
    v <- values[rem]
    if (all(is.na(v))) break
    a <- rem[which.min(v)]
    mem <- rem[rem == a | (!is.na(v) & !vapply(rem, function(p) isTRUE(differ[a, p]), logical(1)))]
    k <- k + 1L
    tier[mem] <- k
    anchor[mem] <- a
    rem <- setdiff(rem, mem)
  }
  data.frame(Pipeline = names(values), Value = unname(values), Tier = unname(tier), Anchor = unname(anchor),
             stringsAsFactors = FALSE)
}

rr_differ_matrix <- function(pairs, metric, pn) {
  m <- matrix(NA, length(pn), length(pn), dimnames = list(pn, pn))
  p <- pairs[pairs$Metric == metric, , drop = FALSE]
  for (i in seq_len(nrow(p))) {
    m[p$Pipeline_a[i], p$Pipeline_b[i]] <- p$Differ[i]
    m[p$Pipeline_b[i], p$Pipeline_a[i]] <- p$Differ[i]
  }
  m
}

# PD6, tested in order: Anti-conservative, Conservative, Calibrated (target 95%)
rr_category <- function(c, c_mcse, e, e_mcse, target = RR$cov_target) {
  anti <- c < target - 2 * c_mcse | e < -2 * e_mcse
  cons <- c > target + 2 * c_mcse | e > 2 * e_mcse
  out <- ifelse(anti, "Anti-conservative", ifelse(cons, "Conservative", "Calibrated"))
  out[is.na(c) | is.na(c_mcse) | is.na(e) | is.na(e_mcse)] <- NA
  out
}

# PD6 attribution label; it never changes the category
rr_attribution <- function(category, c, c_mcse, e, e_mcse, cbe, cbe_mcse, target = RR$cov_target) {
  out <- rep(NA_character_, length(category))
  for (i in seq_along(category)) {
    if (is.na(category[i])) next
    if (category[i] == "Anti-conservative") {
      se <- isTRUE(e[i] < -2 * e_mcse[i])
      bias <- isTRUE(c[i] < target - 2 * c_mcse[i]) && isTRUE(cbe[i] >= target - 2 * cbe_mcse[i])
      out[i] <- if (se && bias) "both" else if (se) "SE" else if (bias) "bias" else "neither"
    } else if (category[i] == "Conservative") {
      out[i] <- if (isTRUE(e[i] > 2 * e_mcse[i])) "SE" else "interval"
    }
  }
  out
}

# PD6 finite-B mark: a bootstrap pipeline Anti-conservative through its own-interval
# coverage only (RelErr not below -2 MCSE) and Calibrated on type-6 coverage
rr_finiteb_mark <- function(ci_type, category, c, c_mcse, e, e_mcse, category_type6, target = RR$cov_target) {
  through_c <- (c < target - 2 * c_mcse) %in% TRUE & !((e < -2 * e_mcse) %in% TRUE)
  ci_type %in% "percentile-bootstrap" & category %in% "Anti-conservative" & through_c &
    category_type6 %in% "Calibrated"
}

# PD4: R = Bias_p / Bias_crude and PCBR = 100 (1 - R), with the paired delta-method MCSE
# 100 sd(d) / (sqrt(n) |Bias_crude|), d = (est_p - truth) - R (est_crude - truth); paired by Data_ID
rr_pcbr <- function(est_p, est_c, truth) {
  n <- length(est_p)
  bc <- mean(est_c) - truth
  R <- (mean(est_p) - truth) / bc
  d <- (est_p - truth) - R * (est_c - truth)
  list(R = R, PCBR = 100 * (1 - R), PCBR_MCSE = 100 * stats::sd(d) / (sqrt(n) * abs(bc)))
}

# Absolute-bias reduction (the interpretation companion of PCBR): ABR = 100 (1 - r),
# r = |Bias_p| / |Bias_crude|, so ABR = PCBR unless the bias changed sign (PCBR > 100, where
# ABR = 200 - PCBR). Paired delta-method MCSE on the same replicates, as PCBR's:
# 100 sd(d) / (sqrt(n) |Bias_crude|), d = s_p (est_p - truth) - r s_c (est_crude - truth), with the
# signs s of the two biases held fixed (as in the PD7 |Bias| pairs). Because s_p r s_c = R, d is
# s_p times PCBR's d, so ABR_MCSE equals PCBR_MCSE (and MCSE(r) = PCBR_MCSE/100, section 7).
# Sign_Change: Bias_p and Bias_crude have opposite signs (a zero bias is no sign change).
rr_abr <- function(est_p, est_c, truth) {
  n <- length(est_p)
  bp <- mean(est_p) - truth
  bc <- mean(est_c) - truth
  sp <- if (bp >= 0) 1 else -1
  sc <- if (bc >= 0) 1 else -1
  r <- abs(bp) / abs(bc)
  d <- sp * (est_p - truth) - r * sc * (est_c - truth)
  list(r = r, ABR = 100 * (1 - r), ABR_MCSE = 100 * stats::sd(d) / (sqrt(n) * abs(bc)), Sign_Change = bp * bc < 0)
}

# A sign change is resolved only when the adjusted bias is distinguishable from 0, |Bias| > 2 Bias_MCSE.
# Otherwise the point estimate of the bias has the opposite sign but the sign itself is not resolved,
# and ABR_MCSE (= PCBR_MCSE, a delta method with the signs held fixed) is unreliable at the |.| kink:
# read such a row as consistent with near-complete removal.
rr_sign_resolved <- function(sign_change, bias, bias_mcse) sign_change & abs(bias) > 2 * bias_mcse

# PD4 spread over the adjusted pipelines: S = max R - min R, with MCSE
# sd(d) / (sqrt(n) |Bias_crude|), d = (est_a - est_b) - S (est_crude - truth), given a and b
rr_spread <- function(E, est_c, truth) {
  bc <- mean(est_c) - truth
  R <- vapply(E, function(e) (mean(e) - truth) / bc, numeric(1))
  a <- names(R)[which.max(R)]
  b <- names(R)[which.min(R)]
  S <- R[[a]] - R[[b]]
  d <- (E[[a]] - E[[b]]) - S * (est_c - truth)
  list(Pipeline_Rmax = a, Pipeline_Rmin = b, S = S, S_MCSE = stats::sd(d) / (sqrt(length(est_c)) * abs(bc)),
       PCBR_min = 100 * (1 - R[[a]]), PCBR_max = 100 * (1 - R[[b]]))
}

# Section 7 point accuracy: A (r <= 0.10 and q <= 1.25), B (r <= 0.50 and q <= 2), C
rr_point_accuracy <- function(r, q) {
  out <- ifelse(r <= 0.10 & q <= 1.25, "A", ifelse(r <= 0.50 & q <= 2, "B", "C"))
  out[is.na(r) | is.na(q)] <- NA
  out
}
# TRUE when the +-2 MCSE band of r or q contains a cut point; never changes the category
rr_point_borderline <- function(r, r_mcse, q, q_mcse) {
  band <- function(x, m, cuts) vapply(seq_along(x), function(i) {
    if (is.na(x[i]) || is.na(m[i])) return(NA)
    any(cuts >= x[i] - 2 * m[i] & cuts <= x[i] + 2 * m[i])
  }, logical(1))
  band(r, r_mcse, c(0.10, 0.50)) | band(q, q_mcse, c(1.25, 2))
}

# Compute tier on the single-core empirical Pipeline_Time_sec (section 7)
rr_compute_tier <- function(t, cuts = RR$tier_cuts) {
  ifelse(is.na(t), NA_character_, ifelse(t < cuts[1], "fast", ifelse(t < cuts[2], "moderate", "slow")))
}
rr_tier_borderline <- function(t, cuts = RR$tier_cuts) {
  out <- rep(FALSE, length(t))
  for (cp in cuts) out <- out | (!is.na(t) & t >= cp / 2 & t <= cp * 2)
  out[is.na(t)] <- NA
  out
}

# ---- SA7: the 2025 HAL specification beside the current HAL pipelines -------

# One version (current or 2025) of one HAL estimator on the SA7 set. Bias, EmpSE, RMSE and, with
# an SE, ModSE, RelErr and Wald coverage come from perf(); RMSE MCSE as rr_rmse_mcse(); plus the
# share of estimates exactly 0 (the 2025 pathology) with its binomial MCSE. se = NULL (the 2025
# G-computation has no SE): the SE-based columns are NA.
rr_sa7_block <- function(est, truth, se = NULL, wlo = NULL, whi = NULL) {
  cols <- c("Bias", "Bias_MCSE", "EmpSE", "EmpSE_MCSE", "RMSE", "RMSE_MCSE", "ModSE", "RelErr_ModSE_pct",
            "RelErr_ModSE_MCSE", "Cov_Wald", "Cov_Wald_MCSE", "Exactly_Zero_pct", "Exactly_Zero_MCSE")
  out <- as.list(stats::setNames(rep(NA_real_, length(cols)), cols))
  n <- length(est)
  if (!n) return(out)
  na <- rep(NA_real_, n)
  p <- rr_ref("perf")(est, .or(se, na), .or(wlo, na), .or(whi, na), .or(wlo, na), .or(whi, na), truth)
  k <- c("Bias", "Bias_MCSE", "EmpSE", "EmpSE_MCSE", "RMSE")
  out[k] <- as.list(p[k])
  out$RMSE_MCSE <- rr_rmse_mcse(est - truth)
  if (!is.null(se)) {
    k <- c("ModSE", "RelErr_ModSE_pct", "RelErr_ModSE_MCSE", "Cov_Wald", "Cov_Wald_MCSE")
    out[k] <- as.list(p[k])
  }
  out$Exactly_Zero_pct <- 100 * mean(est == 0)
  out$Exactly_Zero_MCSE <- rr_pct_mcse(out$Exactly_Zero_pct, n)
  out
}

# Paired differences a - b (a = current, b = 2025 specification) on the same replicates. Every
# MCSE is sd(d)/sqrt(n) of the per-replicate difference of influence values, which assumes no
# normality (the 2025 G-computation estimates are mostly exactly 0):
#   Bias: d = est_a - est_b;  |Bias|: d = s_a (est_a - theta) - s_b (est_b - theta) (PD7);
#   EmpSE: IF_S = ((x - mean x)^2 - S^2) / (2 S);  RMSE: IF_R = ((est - theta)^2 - R^2) / (2 R)
#   (as rr_rmse_mcse); ModSE: IF_M = (se^2 - M^2) / (2 M) (as perf());
#   RelErr = 100 (M/S - 1): IF = 100 (M/S) (IF_M/M - IF_S/S);  coverage and the exactly-0 share:
#   d = 100 (indicator_a - indicator_b). rho = cor(est_a, est_b) (NA when an EmpSE is 0).
# se_*/cov_* NULL (G-computation): the SE-based differences are NA.
rr_sa7_diff <- function(a, b, truth, se_a = NULL, se_b = NULL, cov_a = NULL, cov_b = NULL) {
  cols <- c("Diff_Bias", "Diff_Bias_MCSE", "Diff_AbsBias", "Diff_AbsBias_MCSE", "Diff_EmpSE", "Diff_EmpSE_MCSE",
            "rho", "Diff_RMSE", "Diff_RMSE_MCSE", "Diff_ModSE", "Diff_ModSE_MCSE", "Diff_RelErr_ModSE_pct",
            "Diff_RelErr_ModSE_MCSE", "Diff_Cov_Wald", "Diff_Cov_Wald_MCSE", "Diff_Exactly_Zero_pct",
            "Diff_Exactly_Zero_MCSE")
  out <- as.list(stats::setNames(rep(NA_real_, length(cols)), cols))
  n <- length(a)
  if (!n || length(b) != n) return(out)
  mc <- function(d) if (n >= 2) stats::sd(d) / sqrt(n) else NA_real_
  ea <- a - truth; eb <- b - truth
  out$Diff_Bias <- mean(ea) - mean(eb)
  out$Diff_Bias_MCSE <- mc(a - b)
  sa <- if (mean(ea) >= 0) 1 else -1
  sb <- if (mean(eb) >= 0) 1 else -1
  out$Diff_AbsBias <- abs(mean(ea)) - abs(mean(eb))
  out$Diff_AbsBias_MCSE <- mc(sa * ea - sb * eb)
  if_sd <- function(x, S) if (isTRUE(S > 0)) ((x - mean(x))^2 - S^2) / (2 * S) else rep(0, length(x))
  Sa <- if (n >= 2) stats::sd(a) else NA_real_
  Sb <- if (n >= 2) stats::sd(b) else NA_real_
  if (n >= 2) {
    out$rho <- if (Sa > 0 && Sb > 0) stats::cor(a, b) else NA_real_
    out$Diff_EmpSE <- Sa - Sb
    out$Diff_EmpSE_MCSE <- mc(if_sd(a, Sa) - if_sd(b, Sb))
  }
  Ra <- sqrt(mean(ea^2)); Rb <- sqrt(mean(eb^2))
  if_r <- function(e, R) if (R > 0) (e^2 - R^2) / (2 * R) else rep(0, length(e))
  out$Diff_RMSE <- Ra - Rb
  out$Diff_RMSE_MCSE <- mc(if_r(ea, Ra) - if_r(eb, Rb))
  za <- 100 * (a == 0); zb <- 100 * (b == 0)
  out$Diff_Exactly_Zero_pct <- mean(za) - mean(zb)
  out$Diff_Exactly_Zero_MCSE <- mc(za - zb)
  if (!is.null(se_a) && !is.null(se_b)) {
    Ma <- sqrt(mean(se_a^2)); Mb <- sqrt(mean(se_b^2))
    if_m <- function(se, M) (se^2 - M^2) / (2 * M)
    if (Ma > 0 && Mb > 0) {
      out$Diff_ModSE <- Ma - Mb
      out$Diff_ModSE_MCSE <- mc(if_m(se_a, Ma) - if_m(se_b, Mb))
      if (isTRUE(Sa > 0 && Sb > 0)) {
        out$Diff_RelErr_ModSE_pct <- 100 * (Ma / Sa - Mb / Sb)
        ia <- 100 * (Ma / Sa) * (if_m(se_a, Ma) / Ma - if_sd(a, Sa) / Sa)
        ib <- 100 * (Mb / Sb) * (if_m(se_b, Mb) / Mb - if_sd(b, Sb) / Sb)
        out$Diff_RelErr_ModSE_MCSE <- mc(ia - ib)
      }
    }
  }
  if (!is.null(cov_a) && !is.null(cov_b)) {
    ca <- 100 * as.numeric(cov_a); cb <- 100 * as.numeric(cov_b)
    out$Diff_Cov_Wald <- mean(ca) - mean(cb)
    out$Diff_Cov_Wald_MCSE <- mc(ca - cb)
  }
  out
}

# SA7 for one scenario: two rows (G-computation, TMLE). The set is C when HAL is in C (Set
# "common"), otherwise HAL's own complete set, the replicates where both HAL pipelines have a
# finite Estimate and SE (Set "HAL own"; for an incomplete cell a runtime-selected subset). From
# that base set, replicates without a finite 2025 value (GCOMP_PenalizedA_Estimate, or
# TMLE_PenalizedQ_Estimate/SE) leave BOTH rows, so all four versions use the same replicates;
# n_2025_nonfinite counts them per row. The 2025 Wald interval is est -/+ qnorm(0.975) SE, as the
# pipelines' Wald.Lower/Wald.Upper (R/utils.R). ABR uses the crude estimates of the same set.
# `fin`: the scenario's rows with a finite Estimate and SE, duplicates removed (rr_scenario).
rr_sa7 <- function(fin, s, truth, C, hal_in_C, inputs_complete) {
  hal <- fin[fin$Method %in% RR_SA7$Pipeline, , drop = FALSE]
  base <- if (hal_in_C) as.integer(C) else
    sort(as.integer(Reduce(intersect, lapply(RR_SA7$Pipeline, function(p) hal$Data_ID[hal$Method == p]))))
  al <- function(p) { d <- hal[hal$Method == p, , drop = FALSE]; d[match(base, d$Data_ID), , drop = FALSE] }
  num <- function(d, k) suppressWarnings(as.numeric(.col(d, k)))
  G <- al("HAL_GCOMP"); Tm <- al("HAL_TMLE")
  pg <- num(G, RR_SA7$Spec2025_Estimate[1])
  pt <- num(Tm, RR_SA7$Spec2025_Estimate[2]); pts <- num(Tm, RR_SA7$Spec2025_SE[2])
  ok_g <- is.finite(pg); ok_t <- is.finite(pt) & is.finite(pts)
  keep <- ok_g & ok_t
  ids <- base[keep]
  cr <- fin[fin$Method == "Crude (unadjusted)", , drop = FALSE]
  ce <- cr$Estimate[match(ids, cr$Data_ID)]
  bias_crude <- if (length(ids) && !anyNA(ce)) mean(ce) - truth else NA_real_
  z <- stats::qnorm(0.975)
  rows <- list()
  for (k in 1:2) {
    pr <- RR_SA7[k, ]
    if (k == 1) {
      a <- G$Estimate[keep]; b <- pg[keep]
      cur <- rr_sa7_block(a, truth); old <- rr_sa7_block(b, truth)
      dif <- rr_sa7_diff(a, b, truth)
      nonfin <- sum(!ok_g)
      cols <- pr$Spec2025_Estimate
    } else {
      a <- Tm$Estimate[keep]; sa <- Tm$SE[keep]; wla <- Tm$Wald.Lower[keep]; wha <- Tm$Wald.Upper[keep]
      b <- pt[keep]; sb <- pts[keep]; wlb <- b - z * sb; whb <- b + z * sb
      cur <- rr_sa7_block(a, truth, sa, wla, wha); old <- rr_sa7_block(b, truth, sb, wlb, whb)
      dif <- rr_sa7_diff(a, b, truth, sa, sb, wla <= truth & truth <= wha, wlb <= truth & truth <= whb)
      nonfin <- sum(!ok_t)
      cols <- paste(pr$Spec2025_Estimate, pr$Spec2025_SE, sep = ", ")
    }
    abr <- function(e) if (is.finite(bias_crude) && length(e)) rr_abr(e, ce, truth) else
      list(ABR = NA_real_, ABR_MCSE = NA_real_, Sign_Change = NA)
    ra <- abr(a); rb <- abr(b)
    rows[[k]] <- as.data.frame(c(
      list(Scenario = s, Estimator = pr$Estimator, Pipeline = pr$Pipeline, Spec2025_Columns = cols,
           Set = if (hal_in_C) "common" else "HAL own", n_base = length(base), n_2025_nonfinite = nonfin,
           n = length(ids), Truth = truth),
      stats::setNames(cur, paste0("Current_", names(cur))), stats::setNames(old, paste0("Spec2025_", names(old))), dif,
      list(Bias_crude = bias_crude, Current_ABR = ra$ABR, Current_ABR_MCSE = ra$ABR_MCSE,
           Current_Sign_Change = ra$Sign_Change, Spec2025_ABR = rb$ABR, Spec2025_ABR_MCSE = rb$ABR_MCSE,
           Spec2025_Sign_Change = rb$Sign_Change)),
      stringsAsFactors = FALSE, optional = TRUE)
  }
  out <- rr_rbind(rows, setdiff(RR_COLS$sa7_hal2025, c("Status", "Inputs_Complete")))
  out$Inputs_Complete <- rep(isTRUE(inputs_complete), nrow(out))
  out
}

# Status of results/hal_effective_psdiag.rds, from its "hal_effective_info" attribute
# (hal_effective_psdiag.R): ABSENT, UNKNOWN (no attribute), or the recorded status. The layer uses
# the file only with a status in RR_HAL_EFF_OK and every replicate of the set covered (ps_one).
RR_HAL_EFF_OK <- c("COMPLETE", "COMPLETE_RECORDED_FAILURES")
rr_hal_eff_status <- function(he) {
  if (is.null(he)) return("ABSENT")
  info <- attr(he, "hal_effective_info")
  st <- if (is.list(info)) info$status else NULL
  if (is.character(st) && length(st) == 1 && !is.na(st)) st else "UNKNOWN"
}

# HAL effective (post-bound) values from g1W and the exposure:
# tmle() bounds g1W below at b for the treated and 1 - g1W below at b for controls.
hal_effective <- function(g1W, A, n = length(g1W)) {
  b <- 5 / (sqrt(n) * log(n))
  w <- ifelse(A == 1, 1 / pmax(g1W, b), 1 / pmax(1 - g1W, b))
  ess <- function(x) if (length(x)) sum(x)^2 / sum(x^2) else NA_real_
  data.frame(ess_treated_eff = ess(w[A == 1]), ess_control_eff = ess(w[A == 0]), max_weight_eff = max(w),
             frac_bounded_eff = mean(g1W <= b + 1e-12) + mean(g1W >= 1 - b - 1e-12))
}

# ---- completeness -----------------------------------------------------------------------

.failed_rows <- function(rows) {
  if (is.null(rows) || !nrow(rows)) return(logical(0))
  bad <- !is.finite(rows$Estimate) | !is.finite(rows$SE)
  if ("Error" %in% names(rows)) bad <- bad | !is.na(rows$Error)
  bad
}

.status_row <- function(inp, m, s) {
  cr <- inp$collect$result
  st <- inp$collect$status
  if (is.null(cr) || is.null(st)) return(NULL)
  if (!(m %in% .csv_set(cr["methods"]) && s %in% .csv_set(cr["scenarios"]))) return(NULL)   # stale-row guard
  r <- st[st$method == m & st$scenario == s, , drop = FALSE]
  if (nrow(r) == 1) r else NULL
}

# Provenance and settings of a raw cell (04_collect.R lines 136-158, plus the
# EQUIVALENCE_PASSED, GATE_PASSED and manifest checks)
rr_raw_warnings <- function(cell, inp, s, m) {
  w <- character(0)
  if (length(cell$unreadable)) w <- c(w, sprintf("%d unreadable result file(s)", length(cell$unreadable)))
  mt <- cell$meta
  if (is.null(mt) || !nrow(mt)) return(w)
  if (any(mt$reduced %in% TRUE)) w <- c(w, "reduced (smoke-test) settings present")
  for (f in c("n_boot", "hal_unpenalize_A", "tmle_target_gwt", "dgp_md5")) {
    if (length(unique(format(mt[[f]]))) > 1) w <- c(w, paste("mixed", f))
  }
  if (length(unique(mt$code_md5)) > 1) w <- c(w, sprintf("results from %d different code versions", length(unique(mt$code_md5))))
  if (length(unique(mt$packages)) > 1) w <- c(w, sprintf("%d different package-version sets", length(unique(mt$packages))))
  if (any(is.na(mt$rep) | mt$rep != mt$file_rep)) w <- c(w, "meta$rep differs from the file name")
  if (any(is.na(mt$n_boot) | mt$n_boot != RR$n_boot)) w <- c(w, sprintf("n_boot is not %d", RR$n_boot))
  if (!all(mt$hal_unpenalize_A %in% TRUE) || !all(mt$tmle_target_gwt %in% TRUE)) {
    w <- c(w, "hal_unpenalize_A or tmle_target_gwt is not TRUE")
  }
  eq <- if (!is.null(inp$equivalence)) inp$equivalence[m] else NA
  if (is.na(eq)) w <- c(w, "no EQUIVALENCE_PASSED code_md5 to check against")
  else if (any(mt$code_md5 != eq)) w <- c(w, "code_md5 differs from results/EQUIVALENCE_PASSED")
  gate <- inp$design[[s]]$gate
  if (is.null(gate) || is.na(gate["dgp_md5"])) w <- c(w, "no GATE_PASSED dgp_md5 to check against")
  else if (any(mt$dgp_md5 != gate[["dgp_md5"]])) w <- c(w, "dgp_md5 differs from GATE_PASSED")
  mf <- inp$design[[s]]$manifest
  if (is.null(mf)) w <- c(w, "no manifest.rds to check data_md5 against")
  else {
    i <- match(mt$rep, mf$rep)
    bad_d <- is.na(i) | mt$data_md5 != mf$data_md5[i]
    bad_t <- is.na(i) | mt$truth_md5 != mf$truth_md5[i]
    if (any(bad_d %in% TRUE)) w <- c(w, sprintf("%d replicate(s) analysed data whose md5 differs from manifest.rds", sum(bad_d, na.rm = TRUE)))
    if (any(bad_t %in% TRUE)) w <- c(w, sprintf("%d replicate(s) used truth files whose md5 differs from manifest.rds", sum(bad_t, na.rm = TRUE)))
  }
  w
}

# Structure of a cell, for either route
rr_cell_structure <- function(cell, m, s, truth_dgp, n_boot = RR$n_boot) {
  rows <- cell$rows
  if (is.null(rows) || !nrow(rows)) return("")
  p <- character(0)
  exp_p <- RR_PIPELINES[RR_PIPELINES$Method_Family == m, , drop = FALSE]
  got <- unique(rows$Method)
  if (!setequal(got, exp_p$Pipeline)) p <- c(p, paste0("Method labels {", paste(sort(got), collapse = "; "), "}"))
  tb <- table(rows$Data_ID)
  if (any(tb != RR$rows_per_rep[[m]])) p <- c(p, sprintf("%d replicate(s) without exactly %d rows", sum(tb != RR$rows_per_rep[[m]]), RR$rows_per_rep[[m]]))
  i <- match(rows$Method, exp_p$Pipeline)
  if (any(!is.na(i) & (rows$Method_ID != exp_p$Method_ID[i] | rows$CI.Type != exp_p$CI_Type[i]))) {
    p <- c(p, "Method_ID or CI.Type differs from the pipeline table")
  }
  tr <- unique(rows$True_RD[!is.na(rows$True_RD)])
  if (length(tr) != 1) p <- c(p, "True_RD not unique")
  else if (!is.null(truth_dgp) && !isTRUE(abs(tr - truth_dgp) <= 1e-12)) p <- c(p, "True_RD differs from dgp$truth$RD")
  bp <- exp_p$Pipeline[exp_p$CI_Type == "percentile-bootstrap"]
  if (length(bp)) {
    br <- rows[rows$Method %in% bp, , drop = FALSE]
    ns <- .col(br, "N_Successful_Boots")
    chk <- vapply(seq_len(nrow(br)), function(k) {
      x <- if (is.null(cell$boot)) NULL else cell$boot[[as.character(br$Data_ID[k])]]
      !is.null(x) && length(x) == n_boot && isTRUE(sum(!is.na(x)) == ns[k])
    }, logical(1))
    if (any(!chk)) p <- c(p, sprintf("%d bootstrap row(s) without a matching draw vector (length %d, non-NA = N_Successful_Boots)", sum(!chk), n_boot))
  }
  pm <- RR_PS_MODELS$PS_model[RR_PS_MODELS$Method_Family == m]
  if (length(pm)) {
    pd <- cell$psdiag
    ids <- sort(unique(rows$Data_ID))
    if (m == "hal") ids <- setdiff(ids, rows$Data_ID[rows$Method == "HAL_TMLE" & .failed_rows(rows)])
    have <- if (is.null(pd)) character(0) else paste(pd$Data_ID, pd$PS_model)
    miss <- sum(!outer(ids, pm, paste) %in% have)
    if (miss) p <- c(p, sprintf("%d expected ps_diag row(s) missing", miss))
  }
  paste(p, collapse = "; ")
}

# One row per expected cell (Level = "cell")
rr_cell_table <- function(inp) {
  n_sim <- inp$n_sim
  out <- list()
  for (s in inp$scenarios) for (m in inp$methods) {
    cell <- inp$cells[[s]][[m]]
    rows <- cell$rows
    bad <- .failed_rows(rows)
    rerr <- if (length(bad)) sort(unique(rows$Data_ID[bad])) else integer(0)
    truth_dgp <- inp$design[[s]]$dgp$truth$RD
    struct <- rr_cell_structure(cell, m, s, truth_dgp)
    bb <- if (!is.null(rows) && any(rows$CI.Type %in% "percentile-bootstrap")) {
      fl <- rr_q1_flag(rows)
      length(unique(rows$Data_ID[fl]))
    } else NA_integer_
    if (inp$route == "raw") {
      known <- 0L
      if (length(cell$error)) {
        e <- cell$errors
        mf <- inp$design[[s]]$manifest
        eq <- if (!is.null(inp$equivalence)) inp$equivalence[m] else NA
        i <- if (!is.null(mf)) match(e$rep, mf$rep) else rep(NA_integer_, nrow(e))
        known <- sum(e$readable & !e$env_failure & !e$worker_failure & !e$systematic & !is.na(i) & !is.na(eq) &
                       e$code_md5 %in% eq & e$data_md5 == mf$data_md5[i] & e$truth_md5 == mf$truth_md5[i],
                     na.rm = TRUE)
      }
      warn <- if (!cell$folder) "never started" else paste(rr_raw_warnings(cell, inp, s, m), collapse = "; ")
      r <- data.frame(Expected = n_sim, Done = length(cell$done), Error = length(cell$error), Error_Known = known,
                      Missing = length(cell$missing),
                      First_Missing = if (!cell$folder) "1-..." else .ids_txt(cell$missing),
                      Row_Error_Reps = length(rerr), Row_Error_IDs = .ids_txt(rerr),
                      Warn_Markers = length(cell$warn), Unreadable = length(cell$unreadable), Warnings = warn,
                      Structure_Problems = struct, Boot_Below_90pct = bb, Legacy_Copy = NA_character_,
                      Source = "raw scan", stringsAsFactors = FALSE)
    } else {
      sr <- .status_row(inp, m, s)
      if (!is.null(sr)) {
        r <- data.frame(Expected = as.integer(sr$expected), Done = as.integer(sr$done), Error = as.integer(sr$error),
                        Error_Known = as.integer(sr$error_known), Missing = as.integer(sr$missing),
                        First_Missing = sr$first_missing, Row_Error_Reps = as.integer(sr$done_row_errors),
                        Row_Error_IDs = sr$row_error_reps, Warn_Markers = 0L, Unreadable = NA_integer_,
                        Warnings = sr$warnings, Structure_Problems = struct,
                        Boot_Below_90pct = as.integer(sr$boot_reps_below_90pct), Legacy_Copy = sr$legacy_copy,
                        Source = "collect_status.csv", stringsAsFactors = FALSE)
        extra <- c(if (r$Expected != n_sim) sprintf("collect_status expected = %d, not %d", r$Expected, n_sim),
                   if (r$Done != length(cell$done)) sprintf("combined file has %d replicates, collect_status done = %d", length(cell$done), r$Done),
                   if (r$Row_Error_Reps != length(rerr)) sprintf("combined file has %d replicates with failed rows, collect_status says %d", length(rerr), r$Row_Error_Reps))
        if (length(extra)) r$Structure_Problems <- paste(c(if (nzchar(struct)) struct, extra), collapse = "; ")
      } else {
        done <- length(cell$done)
        r <- data.frame(Expected = n_sim, Done = done, Error = if (done == n_sim) 0L else NA_integer_,
                        Error_Known = if (done == n_sim) 0L else NA_integer_, Missing = n_sim - done,
                        First_Missing = .ids_txt(cell$missing), Row_Error_Reps = length(rerr),
                        Row_Error_IDs = .ids_txt(rerr), Warn_Markers = 0L, Unreadable = NA_integer_,
                        Warnings = if (!cell$present) "no combined file" else "",
                        Structure_Problems = struct, Boot_Below_90pct = bb, Legacy_Copy = NA_character_,
                        Source = if (cell$present) "combined file (no in-scope collect_status row)" else "absent",
                        stringsAsFactors = FALSE)
      }
    }
    r$Scenario <- s
    r$Method_Family <- m
    r$Present <- isTRUE(cell$present)
    nw <- is.na(r$Warnings) | !nzchar(r$Warnings)
    r$Cell_Final <- isTRUE(r$Missing == 0 && r$Error == 0 && r$Row_Error_Reps == 0 &&
                             (nw || identical(r$Warnings, "reduced (smoke-test) settings present")))
    r$Nothing_Left_To_Run <- isTRUE(r$Missing == 0 && r$Error == r$Error_Known && nw)
    r$Strict_Complete <- isTRUE(r$Done == n_sim && r$Missing == 0 && r$Error == 0 && r$Row_Error_Reps == 0 &&
                                  r$Warn_Markers == 0 && !isTRUE(r$Unreadable > 0) && nw && !nzchar(r$Structure_Problems))
    # a method enters the common set C when its cell has nothing left to run
    r$Complete <- r$Nothing_Left_To_Run && r$Present
    out[[length(out) + 1]] <- r
  }
  do.call(rbind, out)
}

# ---- one scenario: C, metrics, own set, pairs, tiers, spread, categories, PS ---------

rr_scenario <- function(inp, s, cells_tab, exclude = character(0), n_boot = RR$n_boot) {
  cs <- inp$cells[[s]]
  dz <- inp$design[[s]]
  all_rows <- rr_bind(lapply(cs, `[[`, "rows"))
  if (is.null(all_rows)) all_rows <- data.frame(Data_ID = integer(0), Method = character(0), Estimate = numeric(0),
                                                SE = numeric(0), True_RD = numeric(0), stringsAsFactors = FALSE)
  fin <- all_rows[is.finite(all_rows$Estimate) & is.finite(all_rows$SE), , drop = FALSE]
  # A replicate with more than one row for a pipeline (a structure problem, so INTERIM) cannot be
  # paired: all its rows for that pipeline leave the finite set, and with it C and the own set.
  key_dup <- paste(fin$Method, fin$Data_ID, sep = "\r")
  dup <- duplicated(key_dup) | duplicated(key_dup, fromLast = TRUE)
  dup_txt <- if (any(dup)) .ids_txt(paste0(fin$Method[dup], ":", fin$Data_ID[dup])) else ""
  fin <- fin[!dup, , drop = FALSE]
  tr <- unique(fin$True_RD)
  truth <- if (length(tr) == 1) tr else .or(dz$dgp$truth$RD, NA_real_)
  ct <- cells_tab[cells_tab$Scenario == s, , drop = FALSE]
  inc_m <- setdiff(ct$Method_Family[ct$Complete], exclude)
  inp_complete <- all(ct$Nothing_Left_To_Run)
  inc_p <- RR_PIPELINES[RR_PIPELINES$Method_Family %in% inc_m, , drop = FALSE]
  ids <- lapply(inc_p$Pipeline, function(p) fin$Data_ID[fin$Method == p])
  C <- if (length(ids)) sort(Reduce(intersect, ids)) else integer(0)
  fl <- dz$dgp$floor
  floor_v <- c(gcomp = .or(fl$bias_gcomp, NA_real_), iptw = .or(fl$bias_iptw, NA_real_),
               aipw = .or(fl$bias_aipw, NA_real_))
  pipe_rows <- function(p) fin[fin$Method == p, , drop = FALSE]
  all_p <- function(p) all_rows[all_rows$Method == p, , drop = FALSE]
  key <- function(pr) list(Scenario = s, Pipeline = pr$Pipeline, Method_ID = pr$Method_ID,
                           Method_Family = pr$Method_Family, Role = pr$Role, Pipeline_Order = pr$Pipeline_Order,
                           CI_Type = pr$CI_Type, Truth = truth)
  set_cols <- c("Bias", "Bias_MCSE", "EmpSE", "EmpSE_MCSE", "RMSE", "RMSE_MCSE", "Reject_Null_Wald_pct",
                "Reject_Null_Wald_MCSE", "Bound_At_Truth_pct", "Exactly_Truth_pct")
  q_cols <- c("ModSE", "RelErr_ModSE_pct", "RelErr_ModSE_MCSE", "EmpSE_Q1", "Cov_Own", "Cov_Own_MCSE", "Cov_Wald",
              "Cov_Wald_MCSE", "n_type6", "Cov_Own_type6", "Cov_Own_type6_MCSE", "Cov_BE_Own", "Cov_BE_Own_MCSE",
              "Cov_BE_Wald", "Cov_BE_Wald_MCSE")

  # -- metrics on C (included pipelines) ----------------------------------------------
  met <- list(); E <- list(); pdc <- list()
  for (k in seq_len(nrow(inc_p))) {
    pr <- inc_p[k, ]
    is_boot <- pr$CI_Type == "percentile-bootstrap"
    d <- pipe_rows(pr$Pipeline)
    dC <- d[match(C, d$Data_ID), , drop = FALSE]      # one row per Data_ID of C, in C's order
    if (!identical(as.integer(dC$Data_ID), as.integer(C))) stop("internal: ", pr$Pipeline, " rows do not align with C in ", s, call. = FALSE)
    b <- rr_block(dC, truth, cs[[pr$Method_Family]]$boot, is_boot, n_boot)
    qc <- rr_q1_counts(all_p(pr$Pipeline), is_boot, n_boot)
    row <- c(key(pr), list(n_common = b$n), b[set_cols], list(n_Q1 = b$n_Q1), b[q_cols],
             list(Q1_n_flagged_common = b$n_flagged), qc[c("Q1_n_flagged_all", "Q1_min_successful",
                                                           "Q1_failed_draws_pct", "Q1_sum_boot_errors")],
             list(Q1_flagged_ids = b$flagged_ids, n_rep_all = nrow(d)),
             b[c("ModSE_all", "RelErr_ModSE_pct_all", "RelErr_ModSE_MCSE_all", "Cov_Own_all", "Cov_Own_MCSE_all",
                 "Cov_Wald_all", "Cov_Wald_MCSE_all", "Cov_Own_type6_all", "Median_Time_sec")],
             list(Floor_gcomp = floor_v[["gcomp"]], Floor_iptw = floor_v[["iptw"]], Floor_aipw = floor_v[["aipw"]],
                  n_resumed_common = b$n_resumed))
    met[[pr$Pipeline]] <- as.data.frame(row, stringsAsFactors = FALSE, optional = TRUE)
    E[[pr$Pipeline]] <- dC$Estimate
    pdc[[pr$Pipeline]] <- b[c("Cov_BE_Diff", "Cov_BE_Diff_MCSE", "Cov_type6_Diff", "Cov_type6_Diff_MCSE")]
  }
  metrics <- rr_rbind(met, setdiff(RR_COLS$metrics, c("Status", "Inputs_Complete")))
  crude_lab <- "Crude (unadjusted)"
  has_crude <- crude_lab %in% metrics$Pipeline && length(C) > 0
  bias_crude <- if (has_crude) metrics$Bias[metrics$Pipeline == crude_lab] else NA_real_
  adj <- metrics$Pipeline[metrics$Role == "adjusted"]
  if (has_crude && length(adj)) {
    for (p in adj) {
      pc <- rr_pcbr(E[[p]], E[[crude_lab]], truth)
      ab <- rr_abr(E[[p]], E[[crude_lab]], truth)
      i <- metrics$Pipeline == p
      metrics$R_ratio[i] <- pc$R
      metrics$PCBR[i] <- pc$PCBR
      metrics$PCBR_MCSE[i] <- pc$PCBR_MCSE
      metrics$ABR[i] <- ab$ABR
      metrics$ABR_MCSE[i] <- ab$ABR_MCSE
      metrics$Sign_Change[i] <- ab$Sign_Change
      metrics$Sign_Change_Resolved[i] <- rr_sign_resolved(ab$Sign_Change, metrics$Bias[i], metrics$Bias_MCSE[i])
    }
  }

  # -- reference rows: oracle (on C) and floor ------------------------------------------
  ref <- list()
  orc <- dz$oracle
  for (k in 1:2) {
    pr <- RR_REFERENCE_ROWS[k, ]
    col <- c("oracle_gcomp", "oracle_iptw")[k]
    row <- c(key(pr), list(n_common = NA_integer_))
    if (!is.null(orc) && col %in% names(orc) && length(C)) {
      est <- orc[[col]][match(C, orc$rep)]
      est <- est[!is.na(est)]
      n <- length(est)
      if (n) {
        e <- est - truth
        row$n_common <- n
        row$Bias <- mean(est) - truth
        row$Bias_MCSE <- stats::sd(est) / sqrt(n)
        row$EmpSE <- stats::sd(est)
        row$EmpSE_MCSE <- stats::sd(est) / sqrt(2 * (n - 1))
        row$RMSE <- sqrt(mean(e^2))
        row$RMSE_MCSE <- rr_rmse_mcse(e)
      }
    }
    ref[[pr$Pipeline]] <- as.data.frame(row, stringsAsFactors = FALSE, optional = TRUE)
  }
  for (k in 3:5) {
    pr <- RR_REFERENCE_ROWS[k, ]
    row <- c(key(pr), list(n_common = NA_integer_, Bias = unname(floor_v[k - 2])))
    ref[[pr$Pipeline]] <- as.data.frame(row, stringsAsFactors = FALSE, optional = TRUE)
  }
  metrics <- rr_rbind(c(list(metrics), ref), setdiff(RR_COLS$metrics, c("Status", "Inputs_Complete")))
  metrics$Inputs_Complete <- inp_complete

  # -- pairs and tiers (adjusted pipelines on C) ------------------------------------------
  Eadj <- E[adj]
  pairs <- if (length(C) >= 3 && length(adj) >= 2) rr_pairs(Eadj, truth) else NULL
  tiers <- list()
  if (!is.null(pairs)) {
    vals <- list(abs_bias = abs(metrics$Bias[match(adj, metrics$Pipeline)]),
                 empse = metrics$EmpSE[match(adj, metrics$Pipeline)],
                 rmse = metrics$RMSE[match(adj, metrics$Pipeline)])
    for (mt in names(vals)) {
      tt <- rr_tiers(stats::setNames(vals[[mt]], adj), rr_differ_matrix(pairs, mt, adj))
      tiers[[mt]] <- cbind(Metric = mt, tt, n_common = length(C), stringsAsFactors = FALSE)
    }
    pairs$n_common <- length(C)
  }
  pairs <- rr_align(pairs, setdiff(RR_COLS$pairs, c("Status", "Inputs_Complete", "Scenario")))
  pairs$Scenario <- rep(s, nrow(pairs))
  pairs$Inputs_Complete <- rep(inp_complete, nrow(pairs))
  tiers <- rr_rbind(tiers, setdiff(RR_COLS$tiers, c("Status", "Inputs_Complete", "Scenario")))
  tiers$Scenario <- rep(s, nrow(tiers))
  tiers$Inputs_Complete <- rep(inp_complete, nrow(tiers))

  # -- spread S (PD4) ---------------------------------------------------------------------
  spread <- data.frame(Scenario = s, n_common = length(C), Bias_crude = bias_crude, Pipeline_Rmax = NA_character_,
                       Pipeline_Rmin = NA_character_, S = NA_real_, S_MCSE = NA_real_, PCBR_min = NA_real_,
                       PCBR_max = NA_real_, ABR_min = NA_real_, ABR_max = NA_real_, n_sign_change = NA_integer_,
                       n_sign_change_resolved = NA_integer_, Sign_Change_Pipelines = NA_character_,
                       n_adjusted = length(adj), stringsAsFactors = FALSE)
  if (has_crude && length(adj)) {
    sp <- rr_spread(E[adj], E[[crude_lab]], truth)
    for (k in names(sp)) spread[[k]] <- sp[[k]]
    # ABR range and the sign changes (PCBR > 100), for the footer sentence
    ia <- match(adj, metrics$Pipeline)
    ab <- metrics$ABR[ia]
    if (any(is.finite(ab))) { spread$ABR_min <- min(ab[is.finite(ab)]); spread$ABR_max <- max(ab[is.finite(ab)]) }
    sg <- metrics$Sign_Change[ia] %in% TRUE
    spread$n_sign_change <- sum(sg)
    spread$n_sign_change_resolved <- sum(metrics$Sign_Change_Resolved[ia] %in% TRUE)
    spread$Sign_Change_Pipelines <- paste(adj[sg], collapse = "; ")
  }

  # -- categories (PD6) and point accuracy (section 7) -----------------------------------------
  ma <- metrics[metrics$Role == "adjusted", , drop = FALSE]
  cats <- ma[, intersect(RR_COLS$categories, names(ma)), drop = FALSE]
  if (nrow(ma)) {
    cats$Category <- rr_category(ma$Cov_Own, ma$Cov_Own_MCSE, ma$RelErr_ModSE_pct, ma$RelErr_ModSE_MCSE)
    cats$Category_Wald <- rr_category(ma$Cov_Wald, ma$Cov_Wald_MCSE, ma$RelErr_ModSE_pct, ma$RelErr_ModSE_MCSE)
    cats$Category_type6 <- rr_category(ma$Cov_Own_type6, ma$Cov_Own_type6_MCSE, ma$RelErr_ModSE_pct,
                                       ma$RelErr_ModSE_MCSE)
    cats$Cov_MCSE_Zero <- (ma$Cov_Own_MCSE %in% 0) | (ma$Cov_Wald_MCSE %in% 0) | (ma$Cov_Own_type6_MCSE %in% 0)
    cats$FiniteB_Mark <- rr_finiteb_mark(ma$CI_Type, cats$Category, ma$Cov_Own, ma$Cov_Own_MCSE,
                                         ma$RelErr_ModSE_pct, ma$RelErr_ModSE_MCSE, cats$Category_type6)
    cats$Attribution <- rr_attribution(cats$Category, ma$Cov_Own, ma$Cov_Own_MCSE, ma$RelErr_ModSE_pct,
                                       ma$RelErr_ModSE_MCSE, ma$Cov_BE_Own, ma$Cov_BE_Own_MCSE)
    # the paired differences beside the labels: a "bias" label rests on a threshold crossing, and a
    # FiniteB_Mark on type-6 coverage; each difference with its paired MCSE says how large the
    # bias-eliminated (or quantile-convention) contribution is
    for (kk in c("Cov_BE_Diff", "Cov_BE_Diff_MCSE", "Cov_type6_Diff", "Cov_type6_Diff_MCSE")) {
      cats[[kk]] <- vapply(ma$Pipeline, function(p) .or(as.numeric(pdc[[p]][[kk]]), NA_real_), numeric(1), USE.NAMES = FALSE)
    }
    med <- .med(ma$RMSE)
    cats$r <- abs(ma$Bias) / abs(bias_crude)
    cats$r_MCSE <- ma$PCBR_MCSE / 100
    cats$q <- ma$RMSE / med
    cats$q_MCSE <- ma$RMSE_MCSE / med
    cats$Median_Adjusted_RMSE <- med
    cats$Point_Accuracy <- rr_point_accuracy(cats$r, cats$q)
    cats$Point_Borderline <- rr_point_borderline(cats$r, cats$r_MCSE, cats$q, cats$q_MCSE)
  }
  cats <- rr_align(cats, setdiff(RR_COLS$categories, c("Status", "Inputs_Complete")))
  cats$Scenario <- rep(s, nrow(cats))
  cats$Inputs_Complete <- rep(inp_complete, nrow(cats))

  # -- own sets (SA5): included pipelines, and incomplete pipelines separately ----------------
  own_row <- function(pr) {
    is_boot <- pr$CI_Type == "percentile-bootstrap"
    d <- pipe_rows(pr$Pipeline)
    b <- rr_block(d, truth, cs[[pr$Method_Family]]$boot, is_boot, n_boot)
    qc <- rr_q1_counts(all_p(pr$Pipeline), is_boot, n_boot)
    as.data.frame(c(key(pr), list(n_own = b$n), b[set_cols], list(n_own_Q1 = b$n_Q1), b[q_cols],
                    list(Q1_n_flagged_own = b$n_flagged),
                    qc[c("Q1_n_flagged_all", "Q1_min_successful", "Q1_failed_draws_pct", "Q1_sum_boot_errors")],
                    list(Median_Time_sec = b$Median_Time_sec, n_resumed_own = b$n_resumed)),
                  stringsAsFactors = FALSE, optional = TRUE)
  }
  own <- lapply(seq_len(nrow(inc_p)), function(k) own_row(inc_p[k, ]))
  crude_own <- pipe_rows(crude_lab)$Data_ID
  if (!is.null(orc) && "Crude (unadjusted)" %in% inc_p$Pipeline) {
    for (k in 1:2) {
      pr <- RR_REFERENCE_ROWS[k, ]
      est <- orc[[c("oracle_gcomp", "oracle_iptw")[k]]][match(sort(crude_own), orc$rep)]
      est <- est[!is.na(est)]
      n <- length(est)
      row <- c(key(pr), list(n_own = n))
      if (n) {
        e <- est - truth
        row <- c(row, list(Bias = mean(est) - truth, Bias_MCSE = stats::sd(est) / sqrt(n), EmpSE = stats::sd(est),
                           EmpSE_MCSE = stats::sd(est) / sqrt(2 * (n - 1)), RMSE = sqrt(mean(e^2)),
                           RMSE_MCSE = rr_rmse_mcse(e)))
      }
      own[[length(own) + 1]] <- as.data.frame(row, stringsAsFactors = FALSE, optional = TRUE)
    }
  }
  own <- rr_rbind(own, setdiff(RR_COLS$own_set, c("Status", "Inputs_Complete")))
  own$Inputs_Complete <- ct$Nothing_Left_To_Run[match(own$Method_Family, ct$Method_Family)]
  own$Inputs_Complete[own$Method_Family == "dgp"] <- ct$Nothing_Left_To_Run[ct$Method_Family == "crude"]

  out_p <- RR_PIPELINES[!RR_PIPELINES$Method_Family %in% inc_m, , drop = FALSE]
  inc_tab <- lapply(seq_len(nrow(out_p)), function(k) {
    pr <- out_p[k, ]
    r <- own_row(pr)
    cr <- ct[ct$Method_Family == pr$Method_Family, ]
    r$Cell_Done <- cr$Done; r$Cell_Expected <- cr$Expected; r$Cell_Missing <- cr$Missing
    r$Cell_Nothing_Left_To_Run <- cr$Nothing_Left_To_Run
    r$Absent <- nrow(all_p(pr$Pipeline)) == 0
    r
  })
  incomplete <- rr_rbind(inc_tab, setdiff(RR_COLS$incomplete_own_set, c("Status", "Inputs_Complete")))
  incomplete$Inputs_Complete <- rep(FALSE, nrow(incomplete))

  # -- SA7: the 2025 HAL specification, on C when HAL is in C, else on HAL's own complete set -----
  hal_in_C <- "hal" %in% inc_m
  sa7 <- rr_sa7(fin, s, truth, C, hal_in_C,
                inputs_complete = if (hal_in_C) inp_complete else isTRUE(ct$Nothing_Left_To_Run[ct$Method_Family == "hal"]))

  # -- PS diagnostics -----------------------------------------------------------------------
  ps_one <- function(model, ids, set_label) {
    pm <- RR_PS_MODELS[RR_PS_MODELS$PS_model == model, ]
    pd <- cs[[pm$Method_Family]]$psdiag
    x <- if (is.null(pd)) NULL else pd[pd$PS_model == model & pd$Data_ID %in% ids, , drop = FALSE]
    if (is.null(x)) x <- data.frame(Data_ID = integer(0))
    nb <- RR$n_rep_size
    b <- 5 / (sqrt(nb) * log(nb))
    mw <- .col(x, "max_weight"); et <- .col(x, "ess_treated"); ec <- .col(x, "ess_control")
    fl_lo <- .col(x, "frac_at_lower"); fl_hi <- .col(x, "frac_at_upper")
    r <- data.frame(Scenario = s, Set = set_label, PS_model = model, Pipelines = pm$Pipelines,
                    Truncation = pm$Truncation, n = length(unique(x$Data_ID)),
                    n_missing = length(setdiff(ids, x$Data_ID)),
                    median_max_weight = .med(mw),
                    p90_max_weight = if (length(mw) && any(!is.na(mw))) unname(stats::quantile(mw, 0.9, na.rm = TRUE)) else NA_real_,
                    max_max_weight = if (length(mw) && any(!is.na(mw))) max(mw, na.rm = TRUE) else NA_real_,
                    median_min_ess = .med(pmin(et, ec)), median_ess_treated = .med(et), median_ess_control = .med(ec),
                    mean_frac_at_lower = .mean(fl_lo), mean_frac_at_upper = .mean(fl_hi),
                    pct_reps_any_at_bound = if (nrow(x)) 100 * mean((fl_lo + fl_hi) > 0) else NA_real_,
                    median_min = .med(.col(x, "min")), median_min_among_treated = .med(.col(x, "min_among_treated")),
                    median_max_among_control = .med(.col(x, "max_among_control")),
                    median_frac_raw_below_bound = .med(.col(x, "frac_raw_below_bound")),
                    median_frac_raw_above_bound = .med(.col(x, "frac_raw_above_bound")),
                    stringsAsFactors = FALSE)
    if (model == "hal_g") {
      mwe <- pmin(mw, 1 / b)
      r$median_max_weight_eff <- .med(mwe)
      r$max_max_weight_eff <- if (length(mwe) && any(!is.na(mwe))) max(mwe, na.rm = TRUE) else NA_real_
      r$mean_frac_bounded_eff <- .mean(fl_lo + fl_hi)
      # replicates where the bound changed at least one weight (a treated g1W < b or a control
      # g1W > 1 - b), exactly those with max_weight > 1/b
      r$pct_reps_capped_eff <- if (length(mw) && any(!is.na(mw))) 100 * mean(mw[!is.na(mw)] > 1 / b) else NA_real_
      # the effective ESS only from a COMPLETE file (hal_effective_psdiag.R status) covering every
      # replicate of the set: a PARTIAL, renamed or subset file never passes silently
      he <- inp$hal_eff
      r$n_eff <- 0L
      use <- FALSE
      if (!is.null(he)) {
        he <- he[he$scenario == s & he$Data_ID %in% ids, , drop = FALSE]
        r$n_eff <- length(unique(he$Data_ID))
        use <- rr_hal_eff_status(inp$hal_eff) %in% RR_HAL_EFF_OK && length(ids) > 0 && all(ids %in% he$Data_ID)
      }
      if (use) {
        r$median_min_ess_eff <- .med(pmin(he$ess_treated_eff, he$ess_control_eff))
        r$median_ess_treated_eff <- .med(he$ess_treated_eff)
        r$median_ess_control_eff <- .med(he$ess_control_eff)
        r$Eff_ESS_Source <- "results/hal_effective_psdiag.rds"
      } else r$Eff_ESS_Source <- "not available"
    }
    r
  }
  ps_inc <- RR_PS_MODELS$PS_model[RR_PS_MODELS$Method_Family %in% inc_m]
  psd <- rr_rbind(lapply(ps_inc, ps_one, ids = C, set_label = "common"),
                  setdiff(RR_COLS$psdiag_summary, c("Status", "Inputs_Complete")))
  psd$Inputs_Complete <- rep(inp_complete, nrow(psd))
  ps_out <- RR_PS_MODELS$PS_model[!RR_PS_MODELS$Method_Family %in% inc_m]
  psd_inc <- rr_rbind(lapply(ps_out, function(model) {
    fam <- RR_PS_MODELS$Method_Family[RR_PS_MODELS$PS_model == model]
    ps_one(model, sort(unique(.or(cs[[fam]]$psdiag$Data_ID, integer(0)))), "own (incomplete cell)")
  }), setdiff(RR_COLS$psdiag_summary, c("Status", "Inputs_Complete")))
  psd_inc$Inputs_Complete <- rep(FALSE, nrow(psd_inc))

  # -- pipeline-level completeness -----------------------------------------------------------
  pl <- do.call(rbind, lapply(seq_len(nrow(RR_PIPELINES)), function(k) {
    pr <- RR_PIPELINES[k, ]
    ar <- all_p(pr$Pipeline)
    cr <- ct[ct$Method_Family == pr$Method_Family, ]
    data.frame(Level = "pipeline", Scenario = s, Method_Family = pr$Method_Family, Pipeline = pr$Pipeline,
               Expected = inp$n_sim, Rows = nrow(ar), N_Finite = sum(is.finite(ar$Estimate) & is.finite(ar$SE)),
               N_Error_Col = if ("Error" %in% names(ar)) sum(!is.na(ar$Error)) else 0L,
               N_Common = if (pr$Method_Family %in% inc_m) length(C) else NA_integer_,
               In_Common_Set = pr$Method_Family %in% inc_m,
               Q1_Flagged_All = if (pr$CI_Type == "percentile-bootstrap") sum(rr_q1_flag(ar, n_boot)) else NA_integer_,
               Absent = nrow(ar) == 0, Nothing_Left_To_Run = cr$Nothing_Left_To_Run,
               Inputs_Complete = cr$Nothing_Left_To_Run, stringsAsFactors = FALSE)
  }))

  und <- pairs[is.na(pairs$Differ), , drop = FALSE]
  list(scenario = s, truth = truth, C = C, included_methods = inc_m, inputs_complete = inp_complete,
       metrics = metrics, pairs = pairs, tiers = tiers, spread = cbind(spread, Inputs_Complete = inp_complete),
       categories = cats, own_set = own, incomplete_own_set = incomplete, psdiag = psd, psdiag_incomplete = psd_inc,
       sa7_hal2025 = sa7, pipelines = pl, duplicated_rows = dup_txt,
       pairs_undetermined = if (nrow(und)) paste0(s, ":", und$Metric, ":", und$Pipeline_a, "|", und$Pipeline_b) else character(0))
}

# ---- denominators ----------------------------------------------------------

rr_denominators <- function(sc, n_sim) {
  out <- list()
  add <- function(s, p, role, metric, set, n, ic) {
    out[[length(out) + 1]] <<- data.frame(Scenario = s, Pipeline = p, Role = role, Metric = metric, Set = set,
                                          n = n, n_expected = n_sim, Inputs_Complete = ic, stringsAsFactors = FALSE)
  }
  for (x in sc) {
    m <- x$metrics
    for (i in seq_len(nrow(m))) {
      if (m$Role[i] == "reference-floor") next
      p <- m$Pipeline[i]; role <- m$Role[i]; ic <- m$Inputs_Complete[i]
      mets <- if (role == "reference-oracle") c("Bias", "EmpSE", "RMSE") else
        c("Bias", "EmpSE", "RMSE", if (role == "adjusted") c("PCBR", "ABR"), "Reject_Null_Wald_pct")
      for (k in mets) add(x$scenario, p, role, k, "common", m$n_common[i], ic)
      if (role == "reference-oracle") next
      for (k in c("ModSE", "RelErr_ModSE_pct", "Cov_Own", "Cov_Wald", "Cov_BE_Own", "Cov_BE_Wald")) {
        add(x$scenario, p, role, k, "Q1-reduced", m$n_Q1[i], ic)
      }
      if (m$CI_Type[i] %in% "percentile-bootstrap") add(x$scenario, p, role, "Cov_Own_type6", "Q1-reduced with draws", m$n_type6[i], ic)
    }
    o <- rbind(rr_align(x$own_set, c("Pipeline", "Role", "n_own", "Inputs_Complete")),
               rr_align(x$incomplete_own_set, c("Pipeline", "Role", "n_own", "Inputs_Complete")))
    for (i in seq_len(nrow(o))) add(x$scenario, o$Pipeline[i], o$Role[i], "own-set metrics", "own", o$n_own[i], o$Inputs_Complete[i])
    pl <- x$pipelines
    for (i in seq_len(nrow(pl))) {
      role <- RR_PIPELINES$Role[match(pl$Pipeline[i], RR_PIPELINES$Pipeline)]
      add(x$scenario, pl$Pipeline[i], role, "rows", "rows", pl$Rows[i], pl$Inputs_Complete[i])
      add(x$scenario, pl$Pipeline[i], role, "finite", "finite", pl$N_Finite[i], pl$Inputs_Complete[i])
      if (!is.na(pl$Q1_Flagged_All[i])) add(x$scenario, pl$Pipeline[i], role, "Q1_flagged", "rows", pl$Q1_Flagged_All[i], pl$Inputs_Complete[i])
    }
    s7 <- x$sa7_hal2025
    for (i in seq_len(NROW(s7))) {
      add(x$scenario, s7$Pipeline[i], "adjusted", "SA7 (current and 2025 specification)", paste("sa7", s7$Set[i]),
          s7$n[i], s7$Inputs_Complete[i])
    }
  }
  rr_rbind(out, setdiff(RR_COLS$denominators, "Status"))
}

# ---- reproduction of 05_summarize.R and the cross-check ------------------------------------

# performance.csv exactly as 05_summarize.R computes it (lines 75-142): within each
# scenario C intersects the finite Data_IDs of every pipeline PRESENT (OALR_COMMON=
# global: across scenarios); a pipeline without finite rows is left out (05 stops,
# or leaves it out under OALR_ALLOW_MISSING).
rr_reproduce_05 <- function(inp, scenarios = inp$scenarios, global = FALSE) {
  all_rows <- list()
  for (s in scenarios) {
    rows <- rr_bind(lapply(inp$cells[[s]], `[[`, "rows"))
    if (is.null(rows)) next
    ok <- is.finite(rows$Estimate) & is.finite(rows$SE)
    all_rows[[s]] <- rows[ok, , drop = FALSE]
  }
  if (!length(all_rows)) return(NULL)
  common <- lapply(all_rows, function(r) Reduce(intersect, split(r$Data_ID, r$Method)))
  if (global) {
    g <- Reduce(intersect, common)
    common <- lapply(common, function(x) g)
  }
  out <- list()
  for (s in names(all_rows)) {
    rows <- all_rows[[s]]
    truth <- unique(rows$True_RD)
    if (length(truth) != 1) stop("scenario ", s, ": inconsistent True_RD values", call. = FALSE)
    fl <- inp$design[[s]]$dgp$floor
    ids_by_method <- split(rows$Data_ID, rows$Method)
    boots <- Filter(Negate(is.null), lapply(inp$cells[[s]], `[[`, "boot"))
    for (m in names(ids_by_method)) {
      d <- rows[rows$Method == m & rows$Data_ID %in% common[[s]], , drop = FALSE]
      d <- d[order(d$Data_ID), , drop = FALSE]
      p <- rr_ref("perf")(d$Estimate, d$SE, d$CI.Lower, d$CI.Upper, d$Wald.Lower, d$Wald.Upper, truth)
      cov6 <- NA_real_
      if (all(d$CI.Type == "percentile-bootstrap")) {
        fam <- sub("_.*$", "", d$Method_ID[1])
        bl <- boots[[fam]]
        if (!is.null(bl)) cov6 <- rr_type6(d$Data_ID, bl, truth)$cov
      }
      out[[paste(s, m)]] <- cbind(Scenario = s, Method = m, CI_Type = paste(unique(d$CI.Type), collapse = "/"),
                                  n_rep_all = length(ids_by_method[[m]]), p, Cov_Own_type6 = cov6,
                                  Floor_gcomp = .or(fl$bias_gcomp, NA_real_), Floor_iptw = .or(fl$bias_iptw, NA_real_),
                                  Floor_aipw = .or(fl$bias_aipw, NA_real_),
                                  Median_Time_sec = stats::median(d$Computation_Time_sec, na.rm = TRUE),
                                  stringsAsFactors = FALSE)
    }
  }
  res <- do.call(rbind, out)
  rownames(res) <- NULL
  res
}

# Compare a reproduced table with performance.csv (or .rds): every shared column,
# |a - b| <= tol * max(1, |b|); NA/NaN match only NA/NaN. Returns ok, details.
rr_crosscheck <- function(rep, ref, tol = 1e-12) {
  det <- character(0)
  kr <- paste(rep$Scenario, rep$Method, sep = " | ")
  kf <- paste(ref$Scenario, ref$Method, sep = " | ")
  if (length(setdiff(kf, kr))) det <- c(det, paste("rows only in the summary file:", paste(setdiff(kf, kr), collapse = "; ")))
  if (length(setdiff(kr, kf))) det <- c(det, paste("rows only in the reproduction:", paste(setdiff(kr, kf), collapse = "; ")))
  if (anyDuplicated(kf)) det <- c(det, "duplicated Scenario x Method rows in the summary file")
  both <- intersect(kf, kr)
  i <- match(both, kr); j <- match(both, kf)
  maxd <- 0
  if (length(both) && "CI_Type" %in% names(ref)) {
    bad <- rep$CI_Type[i] != ref$CI_Type[j]
    if (any(bad)) det <- c(det, paste("CI_Type differs:", paste(both[bad], collapse = "; ")))
  }
  for (k in RR_SHARED_COLS) {
    if (!k %in% names(ref)) { det <- c(det, paste("column missing from the summary file:", k)); next }
    a <- suppressWarnings(as.numeric(rep[[k]][i])); b <- suppressWarnings(as.numeric(ref[[k]][j]))
    na_a <- is.na(a); na_b <- is.na(b)
    d <- abs(a - b)
    bad <- (na_a != na_b) | (!na_a & !na_b & d > tol * pmax(1, abs(b)))
    if (any(!na_a & !na_b)) maxd <- max(maxd, d[!na_a & !na_b])
    if (any(bad)) {
      det <- c(det, sprintf("%s differs (%d row(s); first: %s, layer %s, file %s)", k, sum(bad), both[bad][1],
                            format(a[bad][1], digits = 17), format(b[bad][1], digits = 17)))
    }
  }
  list(ok = !length(det), max_abs_diff = maxd, details = det)
}

# When the layer's C equals 05's C in a scenario, the layer's own columns must equal
# the reproduction (internal consistency; a failure is a bug, not a data problem).
rr_internal_check <- function(sc, repro05, tol = 1e-12) {
  det <- character(0)
  if (is.null(repro05)) return(det)
  map <- c(n_common = "n_rep", n_rep_all = "n_rep_all", Truth = "Truth", Bias = "Bias", Bias_MCSE = "Bias_MCSE",
           EmpSE = "EmpSE", EmpSE_MCSE = "EmpSE_MCSE", RMSE = "RMSE", ModSE_all = "ModSE",
           RelErr_ModSE_pct_all = "RelErr_ModSE_pct", RelErr_ModSE_MCSE_all = "RelErr_ModSE_MCSE",
           Cov_Own_all = "Cov_Own", Cov_Own_MCSE_all = "Cov_Own_MCSE", Cov_Wald_all = "Cov_Wald",
           Cov_Wald_MCSE_all = "Cov_Wald_MCSE", Bound_At_Truth_pct = "Bound_At_Truth_pct",
           Exactly_Truth_pct = "Exactly_Truth_pct", Reject_Null_Wald_pct = "Reject_Null_Wald_pct",
           Cov_Own_type6_all = "Cov_Own_type6", Floor_gcomp = "Floor_gcomp", Floor_iptw = "Floor_iptw",
           Floor_aipw = "Floor_aipw", Median_Time_sec = "Median_Time_sec")
  for (x in sc) {
    r <- repro05[repro05$Scenario == x$scenario, , drop = FALSE]
    if (!nrow(r) || !setequal(r$Method, x$metrics$Pipeline[x$metrics$Role %in% c("adjusted", "reference-crude")])) next
    if (!all(r$n_rep == length(x$C))) next
    m <- x$metrics[match(r$Method, x$metrics$Pipeline), , drop = FALSE]
    for (k in names(map)) {
      a <- as.numeric(m[[k]]); b <- as.numeric(r[[map[[k]]]])
      bad <- (is.na(a) != is.na(b)) | (!is.na(a) & !is.na(b) & abs(a - b) > tol * pmax(1, abs(b)))
      if (any(bad)) det <- c(det, sprintf("%s: metrics$%s differs from the 05_summarize.R reproduction", x$scenario, k))
    }
  }
  det
}

# ---- bootstrap quality -----------------------------------------------

# The layer's own boot_quality-style counts over all rows, per scenario x bootstrap pipeline
rr_boot_counts <- function(inp, n_boot = RR$n_boot) {
  out <- list()
  bp <- RR_PIPELINES[RR_PIPELINES$CI_Type == "percentile-bootstrap", ]
  for (s in inp$scenarios) for (k in seq_len(nrow(bp))) {
    rows <- inp$cells[[s]][[bp$Method_Family[k]]]$rows
    if (is.null(rows)) next
    r <- rows[rows$Method == bp$Pipeline[k], , drop = FALSE]
    if (!nrow(r)) next
    qc <- rr_q1_counts(r, TRUE, n_boot)
    out[[length(out) + 1]] <- data.frame(scenario = s, method = bp$Method_Family[k], pipeline = bp$Pipeline[k],
                                         n_reps = nrow(r), n_flagged = qc$Q1_n_flagged_all,
                                         min_successful = qc$Q1_min_successful,
                                         failed_draws_pct = round(qc$Q1_failed_draws_pct, 3),
                                         sum_boot_errors = qc$Q1_sum_boot_errors,
                                         flagged_ids = paste(sort(r$Data_ID[rr_q1_flag(r, n_boot)]), collapse = ","),
                                         stringsAsFactors = FALSE)
  }
  rr_bind(out)
}

rr_boot_quality_check <- function(inp, cells_tab, n_boot = RR$n_boot) {
  bq <- inp$summary$boot_quality
  if (is.null(bq)) return(list(present = FALSE, matches = NA, details = "results/summary/boot_quality.csv absent"))
  own <- rr_boot_counts(inp, n_boot)
  det <- character(0)
  bp <- RR_PIPELINES[RR_PIPELINES$CI_Type == "percentile-bootstrap", ]
  for (s in inp$scenarios) for (k in seq_len(nrow(bp))) {
    lab <- sprintf("%s/%s %s", bp$Method_Family[k], s, bp$Pipeline[k])
    b <- bq[bq$scenario == s & bq$method == bp$Method_Family[k] & bq$pipeline %in% bp$Pipeline[k], , drop = FALSE]
    o <- if (is.null(own)) NULL else own[own$scenario == s & own$pipeline == bp$Pipeline[k], , drop = FALSE]
    done <- cells_tab$Done[cells_tab$Scenario == s & cells_tab$Method_Family == bp$Method_Family[k]]
    if (nrow(b) != 1) { det <- c(det, paste(lab, "has no boot_quality.csv row")); next }
    if (!isTRUE(b$n_reps == done)) det <- c(det, sprintf("%s n_reps %s != done %s", lab, b$n_reps, done))
    if (!isTRUE(b$n_unreadable == 0)) det <- c(det, paste(lab, "n_unreadable > 0"))
    if (!isTRUE(as.logical(b$reduced) == FALSE)) det <- c(det, paste(lab, "reduced"))
    if (!identical(as.character(b$n_boot), as.character(n_boot))) det <- c(det, paste(lab, "n_boot", b$n_boot))
    if (!identical(as.character(b$min_required), as.character(rr_need_ok(n_boot)))) det <- c(det, paste(lab, "min_required", b$min_required))
    if (is.null(o) || nrow(o) != 1) { det <- c(det, paste(lab, "has no rows in the layer's files")); next }
    for (f in c("n_reps", "n_flagged", "min_successful", "failed_draws_pct", "sum_boot_errors")) {
      x <- suppressWarnings(as.numeric(b[[f]])); y <- as.numeric(o[[f]])
      if (!isTRUE(all.equal(x, y, tolerance = 1e-9)) && !(is.na(x) && is.na(y))) {
        det <- c(det, sprintf("%s %s: boot_quality.csv %s, layer %s", lab, f, b[[f]], o[[f]]))
      }
    }
  }
  em <- bq[bq$scenario == "empirical", , drop = FALSE]
  for (m in c("oal", "glider", "hal")) if (!m %in% em$method) det <- c(det, paste("no empirical boot_quality row for", m))
  list(present = TRUE, matches = !length(det), details = det)
}

# ---- design checks ---------------------------------------------

# Parse dgp_report.txt: per scenario, expected crude bias and the screening floor
rr_parse_dgp_report <- function(lines) {
  if (is.null(lines)) return(NULL)
  out <- list(); cur <- NA_character_
  num <- "([-+]?[0-9.]+)"
  for (ln in lines) {
    h <- regmatches(ln, regexec("^== (\\S+) \\(", ln))[[1]]
    if (length(h)) { cur <- h[2]; out[[cur]] <- c(crude_bias = NA, gcomp = NA, iptw = NA, aipw = NA); next }
    if (is.na(cur)) next
    cb <- regmatches(ln, regexec(paste0("expected crude \\(confounding\\) bias = ", num), ln))[[1]]
    if (length(cb)) out[[cur]]["crude_bias"] <- as.numeric(cb[2])
    fl <- regmatches(ln, regexec(paste0("^\\s*bias floor after screening.*: g-comp ", num, ", IPTW ", num, ", AIPW ", num), ln))[[1]]
    if (length(fl)) out[[cur]][c("gcomp", "iptw", "aipw")] <- as.numeric(fl[2:4])
  }
  out
}

rr_design_check <- function(inp) {
  gate <- character(0); rep <- character(0); cons <- character(0)
  gated <- character(0)
  cr <- inp$dgp_check_report
  if (!is.null(cr)) {
    st <- which(grepl("^Current gate status", cr))
    if (length(st)) {
      blk <- cr[seq(st[1] + 1, length(cr))]
      end <- which(!nzchar(trimws(blk)))
      if (length(end)) blk <- blk[seq_len(end[1] - 1)]
      hit <- regmatches(blk, regexec("^\\s+(\\S+)\\s+gated\\s*$", blk))
      gated <- vapply(Filter(length, hit), `[`, "", 2)
    }
  }
  pr <- rr_parse_dgp_report(inp$dgp_report)
  if (is.null(inp$dgp_check_report)) gate <- c(gate, "dgp_check_report.txt absent")
  if (is.null(inp$dgp_report)) rep <- c(rep, "dgp_report.txt absent")
  for (s in inp$scenarios) {
    dz <- inp$design[[s]]
    if (is.null(dz$gate)) gate <- c(gate, paste0("GATE_PASSED_", s, " absent"))
    else if (!identical(unname(dz$gate["manifest_md5"]), dz$manifest_md5)) gate <- c(gate, paste0(s, ": manifest.rds md5 differs from GATE_PASSED"))
    if (!is.null(inp$dgp_check_report) && !s %in% gated) gate <- c(gate, paste0(s, " not 'gated' in dgp_check_report.txt"))
    if (is.null(dz$dgp)) gate <- c(gate, paste0("dgp_", s, ".rds absent"))
    if (is.null(dz$oracle)) gate <- c(gate, paste0("oracle_", s, ".rds absent"))
    if (is.null(dz$manifest)) gate <- c(gate, paste0(s, " manifest.rds absent"))
    # dgp_report.txt against the design values (to the digits shown) and against dgp_<s>.rds
    if (!is.null(pr)) {
      v <- pr[[s]]
      exp <- RR$design_notes[[s]]
      if (is.null(v) || anyNA(v)) rep <- c(rep, paste0(s, ": values not found in dgp_report.txt"))
      else {
        bad <- names(exp)[abs(round(v[names(exp)], RR$design_digits) - exp) > 1e-9]
        if (length(bad)) rep <- c(rep, sprintf("%s: %s", s, paste(sprintf("%s report %s vs notes %s", bad, v[bad], exp[bad]), collapse = ", ")))
        if (!is.null(dz$dgp)) {
          rv <- c(crude_bias = .or(dz$dgp$expected$crude_bias, NA), gcomp = .or(dz$dgp$floor$bias_gcomp, NA),
                  iptw = .or(dz$dgp$floor$bias_iptw, NA), aipw = .or(dz$dgp$floor$bias_aipw, NA))
          badr <- names(rv)[!((abs(rv - v[names(rv)]) <= 5.000001e-6) %in% TRUE)]
          if (length(badr)) rep <- c(rep, sprintf("%s: dgp_%s.rds differs from dgp_report.txt (%s)", s, s, paste(badr, collapse = ",")))
        }
      }
    }
    # crude Estimate == oracle$crude == manifest$crude_RD, by replicate
    cr_rows <- inp$cells[[s]]$crude$rows
    if (!is.null(cr_rows) && !is.null(dz$oracle) && !is.null(dz$manifest)) {
      i <- match(cr_rows$Data_ID, dz$oracle$rep); j <- match(cr_rows$Data_ID, dz$manifest$rep)
      ok <- !is.na(i) & !is.na(j) & abs(cr_rows$Estimate - dz$oracle$crude[i]) <= 1e-12 &
        abs(cr_rows$Estimate - dz$manifest$crude_RD[j]) <= 1e-12
      if (!all(ok %in% TRUE)) cons <- c(cons, sprintf("%s: %d crude row(s) differ from oracle/manifest crude RD", s, sum(!ok %in% TRUE)))
    }
  }
  list(gate_ok = !length(gate), gate = gate, report_ok = !length(rep), report = rep, crude_ok = !length(cons),
       crude = cons)
}

# ---- empirical -----------------------------------------------------------------

rr_empirical_table <- function(inp, n_boot = RR$n_boot) {
  emp <- inp$empirical
  per <- emp$per_method
  have <- names(per)[!vapply(per, is.null, logical(1))]
  reasons <- character(0)
  src <- if (!is.null(emp$time_records) && !is.null(emp$combined_df)) "time_records" else
    if (!is.null(emp$time_records_partial) && !is.null(emp$combined_df_partial)) "time_records_PARTIAL" else
      if (length(have)) "per-method rds" else "absent"
  if (src == "time_records") { cd <- emp$combined_df; tr <- emp$time_records }
  else if (src == "time_records_PARTIAL") { cd <- emp$combined_df_partial; tr <- emp$time_records_partial }
  else if (src == "per-method rds") {
    rows <- rr_bind(lapply(have, function(m) {
      r <- per[[m]]$rows
      r$Resumed <- isTRUE(per[[m]]$meta$resumed)
      r$cpus <- as.character(.scalar(per[[m]]$meta$cpus))
      r
    }))
    est_t <- .col(rows, "Estimator_Time_sec"); pipe_t <- .col(rows, "Pipeline_Time_sec")
    cd <- rows[, intersect(c("Method", "Method_ID", "Estimate", "SE", "CI.Lower", "CI.Upper", "CI.Type", "Wald.Lower",
                             "Wald.Upper"), names(rows)), drop = FALSE]
    tr <- data.frame(Method = rows$Method,
                     Computation_Time_sec = ifelse(is.na(est_t), rows$Computation_Time_sec, est_t),
                     Pipeline_Time_sec = ifelse(is.na(pipe_t), rows$Computation_Time_sec, pipe_t),
                     Resumed = rows$Resumed, cpus = rows$cpus, stringsAsFactors = FALSE)
    reasons <- c(reasons, "built from results/empirical/<method>.rds (06_time_records.R outputs absent)")
  } else { cd <- NULL; tr <- NULL; reasons <- c(reasons, "no empirical result") }
  # validity of each per-method result (the run_empirical.R --check rules checkable here)
  valid <- stats::setNames(rep(NA, length(inp$methods)), inp$methods)
  for (m in have) {
    mt <- per[[m]]$meta; r <- per[[m]]$rows
    eq <- if (!is.null(inp$equivalence)) inp$equivalence[m] else NA
    why <- c(if (!identical(mt$method, m)) "method",
             if (is.na(eq) || !identical(mt$code_md5, unname(eq))) "code_md5 differs from EQUIVALENCE_PASSED",
             if (!identical(as.integer(mt$n_boot), as.integer(n_boot))) "n_boot",
             if (!isFALSE(mt$reduced)) "reduced settings",
             if (!identical(as.integer(mt$seed), RR$emp_seed)) "seed",
             if (!isTRUE(mt$hal_unpenalize_A) || !isTRUE(mt$tmle_target_gwt)) "settings flags",
             if (!all(is.finite(r$Estimate) & is.finite(r$SE))) "non-finite estimate or SE")
    # 06_time_records.R outputs must carry exactly this method's per-method result
    if (!is.null(cd) && src != "per-method rds") {
      for (k in seq_len(nrow(r))) {
        h <- which(cd$Method == r$Method[k])
        same <- length(h) == 1 && all(vapply(c("Estimate", "SE", "CI.Lower", "CI.Upper"), function(f) {
          a <- suppressWarnings(as.numeric(.col(cd, f)[h])); b <- suppressWarnings(as.numeric(.col(r, f)[k]))
          isTRUE(length(a) == 1 && ((is.na(a) && is.na(b)) || isTRUE(abs(a - b) <= 1e-12 * max(1, abs(b)))))
        }, logical(1)))
        if (!same) why <- c(why, sprintf("combined_df%s.rds differs from %s.rds for %s", if (src == "time_records_PARTIAL") "_PARTIAL" else "", m, r$Method[k]))
      }
    }
    valid[m] <- !length(why)
    if (length(why)) reasons <- c(reasons, sprintf("%s: %s", m, paste(why, collapse = ", ")))
  }
  # 06_time_records.R removes the *_PARTIAL files on a complete run and leaves the complete files
  # on a partial run, so both sets present means the complete set is older than the PARTIAL one
  stale_complete <- src == "time_records" && (!is.null(emp$time_records_partial) || !is.null(emp$combined_df_partial))
  if (stale_complete) reasons <- c(reasons, "time_records_PARTIAL.rds/combined_df_PARTIAL.rds exist beside the complete outputs (a later partial run of 06_time_records.R; the complete set may be stale)")
  tab <-RR_PIPELINES[order(RR_PIPELINES$Pipeline_Order), c("Pipeline", "Method_ID", "Method_Family", "Role", "CI_Type")]
  i <- if (is.null(cd)) rep(NA_integer_, nrow(tab)) else match(tab$Pipeline, cd$Method)
  j <- if (is.null(tr)) rep(NA_integer_, nrow(tab)) else match(tab$Pipeline, tr$Method)
  g <- function(df, idx, k) if (is.null(df) || !k %in% names(df)) rep(NA, length(idx)) else df[[k]][idx]
  tab$Estimate <- g(cd, i, "Estimate"); tab$SE <- g(cd, i, "SE")
  tab$CI_Type <- ifelse(is.na(i), tab$CI_Type, g(cd, i, "CI.Type"))
  for (k in c("CI.Lower", "CI.Upper", "Wald.Lower", "Wald.Upper")) tab[[k]] <- g(cd, i, k)
  tab$Computation_Time_sec <- g(tr, j, "Computation_Time_sec"); tab$Pipeline_Time_sec <- g(tr, j, "Pipeline_Time_sec")
  tab$Resumed <- g(tr, j, "Resumed"); tab$cpus <- as.character(g(tr, j, "cpus"))
  tab$host <- unname(vapply(tab$Method_Family, function(m) if (is.null(per[[m]])) NA_character_ else per[[m]]$host, ""))
  est_c <- tab$Estimate[tab$Pipeline == "Crude (unadjusted)"]
  tab$Diff_From_Crude <- tab$Estimate - est_c
  tab$Pct_Diff_From_Crude <- 100 * tab$Diff_From_Crude / est_c
  # N_Successful_Boots: boot_quality.csv empirical rows, else the per-method rows
  bq <- inp$summary$boot_quality
  isb <- tab$CI_Type %in% "percentile-bootstrap" | RR_PIPELINES$CI_Type[match(tab$Pipeline, RR_PIPELINES$Pipeline)] == "percentile-bootstrap"
  tab$N_Successful_Boots <- NA_real_
  for (k in which(isb)) {
    b <- if (is.null(bq)) NULL else bq[bq$scenario == "empirical" & bq$pipeline %in% tab$Pipeline[k], , drop = FALSE]
    if (!is.null(b) && nrow(b) == 1) tab$N_Successful_Boots[k] <- as.numeric(b$min_successful)
    else {
      r <- per[[tab$Method_Family[k]]]$rows
      if (!is.null(r) && "N_Successful_Boots" %in% names(r)) tab$N_Successful_Boots[k] <- r$N_Successful_Boots[r$Method == tab$Pipeline[k]][1]
    }
  }
  tab$Q1_Flag <- ifelse(isb, is.na(tab$N_Successful_Boots) | tab$N_Successful_Boots < rr_need_ok(n_boot), NA)
  tab$Q1_Flag[isb & is.na(tab$Estimate)] <- NA
  tab$Compute_Tier <- rr_compute_tier(tab$Pipeline_Time_sec)
  tab$Tier_Borderline <- rr_tier_borderline(tab$Pipeline_Time_sec)
  tab$Source <- ifelse(is.na(tab$Estimate), "absent", src)
  absent_m <- unique(tab$Method_Family[is.na(tab$Estimate)])
  if (length(absent_m) && src != "absent") reasons <- c(reasons, paste("no result for:", paste(absent_m, collapse = ", ")))
  ok_m <- vapply(tab$Method_Family, function(m) isTRUE(valid[m]) || (src == "time_records" && is.na(valid[m]) && !is.null(cd)), logical(1))
  tab$Inputs_Complete <- !is.na(tab$Estimate) & ok_m
  all11 <- all(!is.na(tab$Estimate)) && all(!is.na(tab$Pipeline_Time_sec))
  status <- switch(src,
                   time_records = if (all11 && !any(valid %in% FALSE) && !stale_complete) "FINAL" else "INTERIM",
                   time_records_PARTIAL = if (!any(valid %in% FALSE)) "PARTIAL" else "INTERIM",
                   `per-method rds` = "INTERIM",
                   absent = "ABSENT")
  if (src == "time_records" && !all11) reasons <- c(reasons, "time_records.rds/combined_df.rds do not cover all 11 pipelines")
  if (src == "time_records_PARTIAL") reasons <- c(reasons, "from the *_PARTIAL outputs of 06_time_records.R (PD9 empirical clause)")
  tab$Status <- status
  adj <- tab$Role == "adjusted" & !is.na(tab$Diff_From_Crude)
  rng <- function(x) if (any(adj)) paste(format(range(x[adj]), digits = 6), collapse = ",") else ""
  list(table = rr_align(tab, RR_COLS$empirical), status = status, reasons = reasons, source = src,
       diff_range = rng(tab$Diff_From_Crude), pct_diff_range = rng(tab$Pct_Diff_From_Crude))
}

# ---- status (FINAL needs every cell complete with no failure) ------

# FINAL needs every check below. With accept_recorded_failures, failed rows, error markers
# (known deterministic failures) and collect exits 4/5 are not INTERIM reasons; when any of
# them is present the status is FINAL_RECORDED_FAILURES, never plain FINAL.
rr_decide_status <- function(inp, cells_tab, design, bq_check, repro, n_sim = inp$n_sim,
                             accept_recorded_failures = FALSE, common_rule = "all") {
  r <- character(0)
  rec <- character(0)   # recorded failures accepted under the flag
  if (inp$route != "combined") r <- c(r, "source is a raw snapshot, not the final collect")
  if (!identical(as.integer(n_sim), RR$n_sim) && !isTRUE(getOption("rr.allow_test_nsim")) &&
      !nzchar(Sys.getenv("RR_ALLOW_TEST_NSIM"))) {
    r <- c(r, sprintf("n_sim = %d, not the production %d (test runs only)", as.integer(n_sim), RR$n_sim))
  }
  if (repro$status %in% c("MISMATCH", "MISMATCH_INTERIM")) r <- c(r, paste0("reproduction check ", repro$status, ": ", repro$detail))
  if (!identical(common_rule, "all")) {
    r <- c(r, sprintf("common-set rule '%s' is the PD9 fallback; a FALLBACK report needs a completed collect for the selected common set", common_rule))
  }
  ct <- cells_tab
  lab <- paste0(ct$Method_Family, "/", ct$Scenario)
  inc <- !((ct$Missing == 0) %in% TRUE) | !((ct$Error == ct$Error_Known) %in% TRUE)
  if (any(inc)) r <- c(r, paste0("incomplete cells (done/expected): ", paste(sprintf("%s %d/%d", lab[inc], ct$Done[inc], ct$Expected[inc]), collapse = ", ")))
  fr <- ct$Row_Error_Reps > 0
  if (any(fr %in% TRUE)) {
    x <- paste0("failed rows (replicates): ", paste(sprintf("%s %d", lab[fr %in% TRUE], ct$Row_Error_Reps[fr %in% TRUE]), collapse = ", "))
    if (accept_recorded_failures) rec <- c(rec, x) else r <- c(r, x)
  }
  em <- (ct$Error > 0) %in% TRUE
  if (any(em)) {
    x <- paste0("error markers: ", paste(sprintf("%s %d (known %s)", lab[em], ct$Error[em], ct$Error_Known[em]), collapse = ", "))
    if (accept_recorded_failures) rec <- c(rec, x) else r <- c(r, x)
  }
  wm <- ct$Warn_Markers > 0
  if (any(wm %in% TRUE)) {
    x <- paste0("warn markers (failed rows saved): ", paste(sprintf("%s %d", lab[wm %in% TRUE], ct$Warn_Markers[wm %in% TRUE]), collapse = ", "))
    if (accept_recorded_failures) rec <- c(rec, x) else r <- c(r, x)
  }
  ww <- !is.na(ct$Warnings) & nzchar(ct$Warnings) & ct$Present
  if (any(ww)) r <- c(r, paste0("cell warnings: ", paste(sprintf("%s: %s", lab[ww], ct$Warnings[ww]), collapse = " | ")))
  sp <- nzchar(ct$Structure_Problems)
  if (any(sp)) r <- c(r, paste0("cell structure: ", paste(sprintf("%s: %s", lab[sp], ct$Structure_Problems[sp]), collapse = " | ")))
  # the collect verdict (when present on any route; required on the combined route)
  cr <- inp$collect$result
  final_exits <- if (accept_recorded_failures) c("0", "4", "5") else "0"   # 4/5 then give FINAL_RECORDED_FAILURES
  if (is.null(cr)) {
    r <- c(r, if (inp$route == "combined") "no results/combined/collect_result.txt (no final collect verdict)" else
      "no final collect outputs (collect_result.txt, performance.csv, boot_quality.csv)")
  } else {
    if (!isTRUE(cr["exit"] %in% final_exits)) {
      r <- c(r, sprintf("the last collect ended exit %s (%s)%s", cr["exit"], cr["verdict"],
                        if (!accept_recorded_failures && isTRUE(cr["exit"] %in% c("4", "5"))) "; failed rows or deterministic failures are not accepted as final without --accept-recorded-failures" else ""))
    } else if (isTRUE(cr["exit"] %in% c("4", "5"))) {
      rec <- c(rec, sprintf("collect exit %s (%s)", cr["exit"], cr["verdict"]))
    }
    if (!all(inp$methods %in% .csv_set(cr["methods"]))) r <- c(r, paste("the last collect covered only the methods", cr["methods"]))
    if (!setequal(.csv_set(cr["scenarios"]), inp$scenarios)) r <- c(r, paste("the last collect expected the scenarios", cr["scenarios"]))
    if (!identical(as.integer(cr["n_sim"]), as.integer(n_sim))) r <- c(r, sprintf("collect n_sim %s, expected %d", cr["n_sim"], n_sim))
  }
  if (inp$route == "combined") {
    st <- inp$collect$status
    if (is.null(st)) r <- c(r, "no results/combined/collect_status.csv")
    else {
      # Exactly one collect_status.csv row for each expected cell
      nrow_cell <- vapply(seq_len(nrow(ct)), function(i) sum(st$method == ct$Method_Family[i] & st$scenario == ct$Scenario[i]), 0L)
      if (any(nrow_cell != 1)) {
        r <- c(r, paste0("collect_status.csv rows per cell not exactly 1: ", paste(sprintf("%s %d", lab[nrow_cell != 1], nrow_cell[nrow_cell != 1]), collapse = ", ")))
      }
    }
    ns <- ct$Source != "collect_status.csv"
    if (any(ns)) r <- c(r, paste0("cells not read from an in-scope collect_status.csv row (error and warning cross-checks lost): ", paste(lab[ns], collapse = ", ")))
    sm <- inp$summary
    if (is.null(sm$perf)) r <- c(r, "results/summary/performance.csv absent (no FINAL 05_summarize.R summary)")
    else {
      info <- sm$info
      if (is.null(info)) r <- c(r, "results/summary/performance_info.txt absent")
      else {
        if (!identical(unname(info["summary"]), "FINAL")) r <- c(r, paste("performance_info.txt summary =", info["summary"]))
        if (!identical(unname(info["common_set"]), "per scenario")) r <- c(r, paste("05_summarize.R common set:", info["common_set"]))
        if (!identical(unname(info["OALR_ALLOW_MISSING"]), "")) r <- c(r, paste("05_summarize.R ran with OALR_ALLOW_MISSING =", info["OALR_ALLOW_MISSING"]))
        if (!identical(unname(info["pipelines_left_out"]), "")) r <- c(r, paste("05_summarize.R left out:", info["pipelines_left_out"]))
        if (!is.null(cr)) {
          ck <- names(cr)
          bad <- ck[!vapply(ck, function(k) identical(unname(info[paste0("collect_", k)]), unname(cr[k])), logical(1))]
          if (length(bad)) r <- c(r, paste("performance_info.txt and collect_result.txt come from different collects:", paste(bad, collapse = ",")))
        }
      }
      badc <- intersect(c("Campaign_Complete", "Common_Set", "Allow_Missing"), names(sm$perf))
      if (length(badc)) r <- c(r, paste("performance.csv has non-final column(s):", paste(badc, collapse = ",")))
      if (!setequal(unique(sm$perf$Scenario), inp$scenarios)) r <- c(r, "performance.csv does not cover exactly the three scenarios")
    }
  }
  if (!isTRUE(bq_check$present)) { if (inp$route == "combined") r <- c(r, bq_check$details) }
  else if (!isTRUE(bq_check$matches)) r <- c(r, paste0("boot_quality.csv: ", paste(bq_check$details, collapse = "; ")))
  if (!design$gate_ok) r <- c(r, paste0("gate: ", paste(design$gate, collapse = "; ")))
  if (!design$report_ok) r <- c(r, paste0("dgp_report: ", paste(design$report, collapse = "; ")))
  if (!design$crude_ok) r <- c(r, paste0("crude/oracle/manifest: ", paste(design$crude, collapse = "; ")))
  status <- if (length(r)) "INTERIM" else if (length(rec)) RR_STATUS_RF else "FINAL"
  list(status = status, reasons = r, recorded_failures = rec)
}

# ---- the whole report -------------------------------------------------------------------------

# Build every table in memory (no file is written). Stops when performance.csv
# exists and a shared metric does not reproduce it within 1e-12 (relative to max(1, |value|)).
rr_build <- function(inp, accept_recorded_failures = FALSE, common_rule = "all", tol = 1e-12) {
  exclude <- if (grepl("^exclude:", common_rule)) .csv_set(sub("^exclude:", "", common_rule)) else character(0)
  if (length(setdiff(exclude, inp$methods))) stop("unknown method(s) in --common-set: ", paste(setdiff(exclude, inp$methods), collapse = ","), call. = FALSE)
  if (!identical(common_rule, "all") && !length(exclude)) stop("--common-set must be 'all' or 'exclude:<methods>'", call. = FALSE)
  cells <- rr_cell_table(inp)
  sc <- lapply(stats::setNames(nm = inp$scenarios), function(s) rr_scenario(inp, s, cells, exclude))

  # reproduction of 05_summarize.R and the cross-check against the summary files
  sm <- inp$summary
  repro <- list(status = "NOT_RUN", detail = "no results/summary/performance.csv", table = NULL, max_abs_diff = NA)
  ref <- sm$perf
  if (!is.null(ref)) {
    glob <- "Common_Set" %in% names(ref) && any(ref$Common_Set %in% "global")
    tab <- rr_reproduce_05(inp, intersect(inp$scenarios, unique(ref$Scenario)), global = glob)
    chk <- rr_crosscheck(tab, ref, tol)
    if (!is.null(sm$perf_rds)) {
      chk2 <- rr_crosscheck(tab, sm$perf_rds, tol)
      chk$ok <- chk$ok && chk2$ok
      chk$details <- c(chk$details, if (length(chk2$details)) paste("performance.rds:", chk2$details))
    }
    if (!chk$ok && inp$route == "combined") {
      stop("reproduction check FAILED: results/summary/performance.csv does not match the layer's recomputation ",
           "from the ", inp$route, " files beyond ", tol, ":\n  ", paste(chk$details, collapse = "\n  "),
           "\nThe files read are not the ones that were summarized; nothing was written.", call. = FALSE)
    }
    # raw route (never FINAL): a summary that predates the raw files (e.g. after retry_reps.sh) is
    # recorded as MISMATCH, an INTERIM reason, instead of stopping the interim report
    repro <- if (chk$ok) {
      list(status = "PASS", detail = sprintf("max_abs_diff=%.3g", chk$max_abs_diff), table = tab,
           max_abs_diff = chk$max_abs_diff)
    } else {
      list(status = "MISMATCH", detail = paste("performance.csv does not match the raw files (an older summary?):",
                                               paste(chk$details, collapse = " | ")),
           table = tab, max_abs_diff = chk$max_abs_diff)
    }
  } else if (!is.null(sm$perf_interim)) {
    ri <- sm$perf_interim
    glob <- "Common_Set" %in% names(ri) && any(ri$Common_Set %in% "global")
    tab <- rr_reproduce_05(inp, intersect(inp$scenarios, unique(ri$Scenario)), global = glob)
    chk <- rr_crosscheck(tab, ri, tol)
    repro <- list(status = if (chk$ok) "PASS_INTERIM" else "MISMATCH_INTERIM",
                  detail = if (chk$ok) sprintf("performance_INTERIM.csv; max_abs_diff=%.3g", chk$max_abs_diff) else
                    paste("performance_INTERIM.csv (not stopped; an interim summary may predate these files):",
                          paste(chk$details, collapse = " | ")),
                  table = tab, max_abs_diff = chk$max_abs_diff)
  }
  repro05_all <- rr_reproduce_05(inp)
  internal <- rr_internal_check(sc, repro05_all, tol)
  if (length(internal)) stop("internal consistency check failed (a bug in the layer):\n  ", paste(internal, collapse = "\n  "), call. = FALSE)

  design <- rr_design_check(inp)
  bqc <- rr_boot_quality_check(inp, cells)
  dec <- rr_decide_status(inp, cells, design, bqc, repro, accept_recorded_failures = accept_recorded_failures,
                          common_rule = common_rule)
  emp <- rr_empirical_table(inp)
  status <- dec$status

  stamp <- function(df, cols) {
    df <- rr_align(df, cols)
    df$Status <- rep(status, nrow(df))
    df
  }
  pick <- function(k) rr_rbind(lapply(sc, `[[`, k), RR_COLS[[switch(k, psdiag = , psdiag_incomplete = "psdiag_summary", k)]])
  cell_rows <- cells
  cell_rows$Level <- "cell"
  cell_rows$Inputs_Complete <- cell_rows$Nothing_Left_To_Run
  cell_rows$In_Common_Set <- vapply(seq_len(nrow(cell_rows)), function(i) {
    cell_rows$Method_Family[i] %in% sc[[cell_rows$Scenario[i]]]$included_methods
  }, logical(1))
  completeness <- rr_rbind(list(cell_rows, rr_rbind(lapply(sc, `[[`, "pipelines"), RR_COLS$completeness)),
                           RR_COLS$completeness)
  tables <- list(
    metrics = stamp(pick("metrics"), RR_COLS$metrics),
    spread = stamp(pick("spread"), RR_COLS$spread),
    denominators = stamp(rr_denominators(sc, inp$n_sim), RR_COLS$denominators),
    own_set = stamp(pick("own_set"), RR_COLS$own_set),
    incomplete_own_set = stamp(pick("incomplete_own_set"), RR_COLS$incomplete_own_set),
    categories = stamp(pick("categories"), RR_COLS$categories),
    tiers = stamp(pick("tiers"), RR_COLS$tiers),
    pairs = stamp(pick("pairs"), RR_COLS$pairs),
    psdiag_summary = stamp(pick("psdiag"), RR_COLS$psdiag_summary),
    incomplete_psdiag = stamp(pick("psdiag_incomplete"), RR_COLS$psdiag_summary),
    sa7_hal2025 = stamp(pick("sa7_hal2025"), RR_COLS$sa7_hal2025),
    completeness = stamp(completeness, RR_COLS$completeness))
  if (!is.null(repro$table)) {
    rt <- repro$table
    rt$Inputs_Complete <- vapply(rt$Scenario, function(s) sc[[s]]$inputs_complete, logical(1))
    tables$reproduction <- stamp(rt, RR_COLS$reproduction)
  }
  q1 <- tables$metrics[!is.na(tables$metrics$Q1_n_flagged_all) & tables$metrics$Q1_n_flagged_all > 0, ]
  list(status = status, reasons = dec$reasons, recorded_failures = dec$recorded_failures, tables = tables,
       empirical = emp, cells = cells, scenarios = sc,
       repro = repro, design = design, boot_quality = bqc, common_rule = common_rule,
       accept_recorded_failures = accept_recorded_failures,
       q1_flagged = paste(sprintf("%s:%s:%d", q1$Scenario, q1$Pipeline, q1$Q1_n_flagged_all), collapse = ","),
       zero_draw_rows = rr_zero_draw_rows(inp),
       pairs_undetermined = unlist(lapply(sc, `[[`, "pairs_undetermined"), use.names = FALSE),
       duplicated_rows = paste(Filter(nzchar, vapply(sc, function(x) if (nzchar(x$duplicated_rows)) paste0(x$scenario, ":", x$duplicated_rows) else "", "")), collapse = ";"))
}

# Bootstrap rows with fewer than 2 successful draws (or none recorded) and no finite SE.
# They are failed rows: the 05_summarize.R finite-SE rule wins over Q1, so the replicate
# leaves C for every pipeline (its estimate does not stay in Bias/EmpSE/RMSE as a Q1-flagged
# row's would). Listed separately in report_info (zero_draw_rows=).
rr_zero_draw_rows <- function(inp) {
  out <- character(0)
  for (s in inp$scenarios) for (m in inp$methods) {
    rows <- inp$cells[[s]][[m]]$rows
    if (is.null(rows) || !nrow(rows)) next
    ns <- .col(rows, "N_Successful_Boots")
    z <- rows$CI.Type %in% "percentile-bootstrap" & (is.na(ns) | ns < 2) & !is.finite(rows$SE)
    if (any(z)) for (p in unique(rows$Method[z])) {
      out <- c(out, sprintf("%s:%s:%s", s, p, .ids_txt(rows$Data_ID[z & rows$Method == p])))
    }
  }
  paste(out, collapse = ";")
}

# ---- writing -----------------------------------------------------------------------------------

rr_suffix <- function(status) switch(status, FINAL = "", FINAL_RECORDED_FAILURES = "_RECORDED_FAILURES",
                                    PARTIAL = "_PARTIAL", FALLBACK = "_FALLBACK", "_INTERIM")

rr_layer_commit <- function(lib_dir) {
  git <- Sys.which("git")
  if (!nzchar(git)) return("unknown (git not found)")
  h <- tryCatch(suppressWarnings(system2(git, c("-C", shQuote(lib_dir), "rev-parse", "HEAD"), stdout = TRUE, stderr = FALSE)),
                error = function(e) character(0))
  if (!length(h) || !is.null(attr(h, "status"))) return("unknown (not a git checkout)")
  dirty <- tryCatch(suppressWarnings(system2(git, c("-C", shQuote(lib_dir), "status", "--porcelain", "--", "."), stdout = TRUE, stderr = FALSE)),
                    error = function(e) "?")
  if (length(dirty)) paste0("uncommitted (HEAD ", h[1], ")") else h[1]
}

rr_info_lines <- function(res, inp, out_dir, files, lib_dir = NULL, now = Sys.time()) {
  cr <- .or(inp$collect$result, character(0))
  info <- .or(inp$summary$info, character(0))
  g <- function(x, k) if (k %in% names(x)) unname(x[[k]]) else ""
  ct <- res$cells
  lab <- paste0(ct$Method_Family, "/", ct$Scenario)
  sizes <- paste(sprintf("%s:%d", names(res$scenarios), vapply(res$scenarios, function(x) length(x$C), 1L)), collapse = ",")
  cmeth <- paste(sprintf("%s:%s", names(res$scenarios), vapply(res$scenarios, function(x) paste(x$included_methods, collapse = "+"), "")), collapse = ",")
  pl <- res$tables$completeness[res$tables$completeness$Level == "pipeline", ]
  absent <- pl[pl$Absent %in% TRUE, ]
  fr <- ct[(ct$Row_Error_Reps > 0) %in% TRUE, ]
  dt <- ct[(ct$Error > 0) %in% TRUE, ]
  emp <- res$empirical
  s7 <- res$tables$sa7_hal2025
  s7 <- if (is.null(s7)) NULL else s7[!duplicated(s7$Scenario), , drop = FALSE]
  c(paste0("report=", res$status),
    paste0("reasons=", paste(res$reasons, collapse = "; ")),
    paste0("route=", inp$route),
    paste0("root=", inp$root),
    paste0("out=", normalizePath(out_dir, winslash = "/", mustWork = FALSE)),
    paste0("accept_recorded_failures=", res$accept_recorded_failures),
    paste0("recorded_failures=", paste(res$recorded_failures, collapse = "; ")),
    paste0("collect_exit=", g(cr, "exit")), paste0("collect_verdict=", g(cr, "verdict")),
    paste0("collect_methods=", g(cr, "methods")), paste0("collect_scenarios=", g(cr, "scenarios")),
    paste0("collect_time=", g(cr, "time")), paste0("n_sim=", inp$n_sim),
    paste0("summary=", g(info, "summary")), paste0("summary_common_set=", g(info, "common_set")),
    paste0("summary_allow_missing=", g(info, "OALR_ALLOW_MISSING")),
    paste0("summary_pipelines_left_out=", g(info, "pipelines_left_out")),
    paste0("reproduction_check=", res$repro$status, "; ", res$repro$detail),
    paste0("boot_quality=", if (isTRUE(res$boot_quality$present)) "PRESENT" else "ABSENT"),
    paste0("boot_quality_matches=", if (isTRUE(res$boot_quality$present)) res$boot_quality$matches else ""),
    paste0("q1_flagged_rows=", res$q1_flagged),
    paste0("common_set_rule=", res$common_rule),
    paste0("common_set_methods=", cmeth),
    paste0("common_set_sizes=", sizes),
    paste0("cells_done=", paste(sprintf("%s:%d/%d", lab, ct$Done, ct$Expected), collapse = ",")),
    paste0("cells_incomplete=", paste(lab[!ct$Nothing_Left_To_Run], collapse = ",")),
    paste0("pipelines_absent=", paste(sprintf("%s:%s", absent$Scenario, absent$Pipeline), collapse = ",")),
    paste0("failed_rows=", paste(sprintf("%s:%d(%s)", lab[(ct$Row_Error_Reps > 0) %in% TRUE], fr$Row_Error_Reps, fr$Row_Error_IDs), collapse = ",")),
    paste0("deterministic_failures=", paste(sprintf("%s:%s/%s", paste0(dt$Method_Family, "/", dt$Scenario), dt$Error_Known, dt$Error), collapse = ",")),
    paste0("zero_draw_rows=", .or(res$zero_draw_rows, "")),
    paste0("duplicated_rows=", .or(res$duplicated_rows, "")),
    paste0("pairs_undetermined=", length(res$pairs_undetermined),
           if (length(res$pairs_undetermined)) paste0(" (", paste(res$pairs_undetermined, collapse = ","), ")") else ""),
    paste0("gate_check=", if (res$design$gate_ok) "PASS" else paste0("FAIL (", paste(res$design$gate, collapse = "; "), ")")),
    paste0("dgp_report_check=", if (res$design$report_ok) "PASS" else paste0("MISMATCH (", paste(res$design$report, collapse = "; "), ")")),
    paste0("crude_oracle_manifest_check=", if (res$design$crude_ok) "PASS" else paste0("FAIL (", paste(res$design$crude, collapse = "; "), ")")),
    paste0("empirical=", emp$status), paste0("empirical_source=", emp$source),
    paste0("empirical_reasons=", paste(emp$reasons, collapse = "; ")),
    paste0("empirical_diff_range=", emp$diff_range), paste0("empirical_pct_diff_range=", emp$pct_diff_range),
    paste0("sa7_hal2025_sets=", if (is.null(s7) || !nrow(s7)) "" else
      paste(sprintf("%s:%s:%d/%d", s7$Scenario, s7$Set, s7$n, s7$n_base), collapse = ",")),
    paste0("hal_eff_ess=", if (is.null(inp$hal_eff)) "ABSENT" else "PRESENT"),
    paste0("hal_eff_status=", rr_hal_eff_status(inp$hal_eff)),
    paste0("reference_05_summarize_md5=", .or(.rr$md5[["scripts/05_summarize.R"]], "")),
    paste0("reference_md5_all=", paste(sprintf("%s:%s", names(.rr$md5), .rr$md5), collapse = ",")),
    paste0("perf_lines=", paste(attr(rr_ref("perf"), "lines"), collapse = "-")),
    paste0("layer_commit=", if (is.null(lib_dir)) "unknown" else rr_layer_commit(lib_dir)),
    paste0("layer_md5=", if (is.null(lib_dir)) "" else {
      lf <- c("report_lib.R", "build_report.R", "rmd_loaders.R")
      paste(sprintf("%s:%s", lf, unname(tools::md5sum(file.path(lib_dir, lf)))), collapse = ",")
    }),
    paste0("R=", R.version.string),
    paste0("superseded=", .or(res$superseded, "")),
    paste0("files=", paste(files, collapse = ",")),
    paste0("written=", format(now, "%Y-%m-%d %H:%M:%S %Z")),
    paste0("written_epoch=", sprintf("%.3f", as.numeric(now))))
}

# Write the tables, suffixed by status (rr_suffix). Unsuffixed tables are written only by a
# FINAL report, and a non-FINAL report never writes or deletes them. The newest verdict
# wins: before writing, every OTHER report_info*.txt that could be read as final (the
# unsuffixed one, or _RECORDED_FAILURES) is renamed to report_info*_SUPERSEDED.txt, so
# an older FINAL can never shadow a newer INTERIM (the readers also compare written_epoch).
# A FINAL or FINAL_RECORDED_FAILURES report removes stale *_INTERIM files (and FINAL also
# stale *_RECORDED_FAILURES ones). The empirical table follows its own status (FINAL:
# unsuffixed, even in a non-FINAL report). report_info is written last.
rr_write_outputs <- function(res, inp, out_dir, lib_dir = NULL) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  sfx <- rr_suffix(res$status)
  final_like_info <- c(FINAL = "report_info.txt", FINAL_RECORDED_FAILURES = "report_info_RECORDED_FAILURES.txt")
  sup <- character(0)
  for (k in names(final_like_info)) {
    f <- file.path(out_dir, final_like_info[[k]])
    if (k != res$status && file.exists(f)) {
      to <- sub("[.]txt$", "_SUPERSEDED.txt", f)
      old <- rr_kv_safe(f)
      if (!file.rename(f, to)) stop("could not rename ", f, " to ", basename(to), call. = FALSE)
      sup <- c(sup, sprintf("%s -> %s (report=%s, written=%s)", basename(f), basename(to), .or(old["report"], "?"),
                            .or(old["written"], "?")))
    }
  }
  res$superseded <- paste(sup, collapse = "; ")
  files <- character(0)
  for (k in names(res$tables)) {
    f <- paste0(k, sfx, ".csv")
    utils::write.csv(res$tables[[k]], file.path(out_dir, f), row.names = FALSE)
    files <- c(files, f)
  }
  esfx <- rr_suffix(res$empirical$status)
  fe <- paste0("empirical", esfx, ".csv")
  utils::write.csv(res$empirical$table, file.path(out_dir, fe), row.names = FALSE)
  files <- c(files, fe)
  stale_sfx <- switch(res$status, FINAL = c("_INTERIM", "_RECORDED_FAILURES"), FINAL_RECORDED_FAILURES = "_INTERIM", character(0))
  for (x in stale_sfx) {
    stale <- file.path(out_dir, c(paste0(names(res$tables), x, ".csv"), paste0("report_info", x, ".txt")))
    unlink(stale[file.exists(stale)])
  }
  if (res$empirical$status == "FINAL") unlink(file.path(out_dir, c("empirical_INTERIM.csv", "empirical_PARTIAL.csv")))
  fi <- paste0("report_info", sfx, ".txt")
  writeLines(rr_info_lines(res, inp, out_dir, c(files, fi), lib_dir), file.path(out_dir, fi))
  invisible(c(files, fi))
}

rr_kv_safe <- function(f) tryCatch(kv_read(f), error = function(e) character(0))

# Which report in out_dir is current. Candidates: report_info.txt saying report=FINAL,
# report_info_RECORDED_FAILURES.txt saying report=FINAL_RECORDED_FAILURES, and
# report_info_INTERIM.txt / _FALLBACK.txt (a suffixed file is never FINAL, whatever it says).
# The newest written_epoch (else written=) wins; a tie, or a missing stamp on a non-final
# candidate, goes to the more conservative status. Returns status, suffix and info (NULL
# status when there is no report).
rr_report_status <- function(out_dir) {
  cand <- list(); rank <- c(INTERIM = 4, FALLBACK = 3, FINAL_RECORDED_FAILURES = 2, FINAL = 1)
  add <- function(sfx, must) {
    f <- file.path(out_dir, paste0("report_info", sfx, ".txt"))
    if (!file.exists(f)) return()
    kv <- rr_kv_safe(f)
    st <- unname(kv["report"])
    st <- if (!is.null(must)) { if (identical(st, must)) must else NA_character_ } else
      if (!is.na(st) && st == "FALLBACK" && sfx == "_FALLBACK") "FALLBACK" else "INTERIM"
    if (is.na(st)) return()
    t <- suppressWarnings(as.numeric(kv["written_epoch"]))
    if (is.na(t)) t <- suppressWarnings(as.numeric(as.POSIXct(substr(.or(unname(kv["written"]), ""), 1, 19),
                                                              format = "%Y-%m-%d %H:%M:%S")))
    if (is.na(t)) t <- if (st %in% RR_FINAL_LIKE) -Inf else Inf
    cand[[length(cand) + 1]] <<- list(status = st, suffix = sfx, info = kv, time = t, rank = rank[[st]])
  }
  add("", "FINAL"); add("_RECORDED_FAILURES", RR_STATUS_RF); add("_INTERIM", NULL); add("_FALLBACK", NULL)
  if (!length(cand)) return(list(status = NULL, suffix = NA_character_, info = character(0)))
  tm <- vapply(cand, `[[`, 0, "time"); rk <- vapply(cand, `[[`, 0, "rank")
  best <- cand[[order(-tm, -rk)[1]]]
  best[c("status", "suffix", "info")]
}

# ---- for the manuscript and SI chunks ------------------------------------------------------------

# The caption rule. The manuscript and SI chunks use rmd_caption() of rmd_loaders.R, which
# applies the same prefixes (RR_INTERIM_PREFIX, RR_RF_PREFIX; tests/test_rmd_loaders.R).
report_caption <- function(text, status) {
  if (identical(status, "FINAL")) text else if (identical(status, RR_STATUS_RF)) paste0(RR_RF_PREFIX, text) else
    paste0(RR_INTERIM_PREFIX, text)
}
rr_report_caption <- report_caption

# Read one layer table of the current report (rr_report_status: the newest verdict). A
# FINAL table is returned as is; a FINAL_RECORDED_FAILURES table only with
# recorded_failures = TRUE (or interim = TRUE); an INTERIM table only with interim = TRUE.
# Never silent: attr(, "status") is the report status, for report_caption().
rr_read_table <- function(out_dir, name, interim = FALSE, recorded_failures = FALSE) {
  rs <- rr_report_status(out_dir)
  st <- rs$status
  if (is.null(st)) stop("no report in ", out_dir, " (no report_info*.txt)", call. = FALSE)
  ok <- st == "FINAL" || (st == RR_STATUS_RF && (recorded_failures || interim)) || interim
  if (!ok) stop("no FINAL ", name, " table in ", out_dir, " (the current report is ", st, "); ",
                if (st == RR_STATUS_RF) "pass recorded_failures = TRUE" else "pass interim = TRUE",
                " to read it, and caption it with report_caption()", call. = FALSE)
  f <- file.path(out_dir, paste0(name, rs$suffix, ".csv"))
  if (!file.exists(f)) stop("no ", basename(f), " in ", out_dir, call. = FALSE)
  d <- utils::read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
  attr(d, "status") <- st
  d
}
