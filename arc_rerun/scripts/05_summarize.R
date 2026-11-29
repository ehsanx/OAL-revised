# =============================================================================
# 05_summarize.R -- performance of every pipeline on a common replicate set.
#
#   Rscript scripts/05_summarize.R [scenarios]
#   OALR_COMMON=global   intersect replicate IDs across ALL scenarios, as the
#                        2025 manuscript did (default: within each scenario)
#   OALR_ALLOW_MISSING=1 continue when a pipeline has no usable rows (it is then
#                        left out); it does not change which replicates are used
#
# Writes results/summary/performance.csv and performance.rds, one row per
# scenario x pipeline, but only when the summary is FINAL: the last
# 04_collect.R ended 0, 4 or 5 (nothing left to run; it records this in
# results/combined/collect_result.txt), it covered every method and every gated
# scenario, and its expected scenarios are exactly the ones summarized here (a
# collect and a summary scoped to one subset stay INTERIM). Otherwise the same
# table goes to performance_INTERIM.csv/.rds, with Campaign_Complete = FALSE as
# its first column, and performance.csv is left as it was. A final summary
# removes the INTERIM files. A non-default mode adds a column (Common_Set =
# "global"; Allow_Missing = TRUE); <file>_info.txt records the mode, the
# collect verdict and why a summary is interim. Exit status 3: the last
# collect was final but this summary is not (e.g. a scenario or method subset),
# so performance.csv was not refreshed; rerun both scripts without arguments.
# Every row carries Monte Carlo standard errors (MCSE; Morris, White &
# Crowther 2019, Table 6). Three questions are kept
# separate:
#   bias          mean(Estimate) - truth, and RMSE
#   variability   empirical SD of the estimates (EmpSE)
#   SE accuracy   ModSE / EmpSE with ModSE = sqrt(mean(SE^2)) (RelErr_ModSE_pct)
# and coverage of BOTH intervals: the pipeline's own (Cov_Own) and Wald
# (Cov_Wald). For bootstrap pipelines Cov_Own_type6 recomputes the percentile
# interval from the saved draws with quantile type 6: with B = 200 the default
# type-7 interval has a nominal level of about 94%, which would otherwise be
# read as under-coverage of the method. An interval covers when
# lower <= truth <= upper; Bound_At_Truth_pct shows how often a bound sits
# exactly at the truth (relevant to a degenerate estimator). Floor_* columns
# repeat the screening bias floor from the DGP (data/dgp/dgp_report.txt).
# =============================================================================

source("R/setup.R")
cfg <- CFG
args <- commandArgs(trailingOnly = TRUE)
scen_names <- if (length(args) >= 1) strsplit(args[1], ",")[[1]] else cfg$scenario_names
comb_dir <- file.path(cfg$results_dir, "combined")
out_dir <- file.path(cfg$results_dir, "summary")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
global_common <- identical(Sys.getenv("OALR_COMMON"), "global")
allow_missing <- nzchar(Sys.getenv("OALR_ALLOW_MISSING"))

perf <- function(est, se, lo, hi, wlo, whi, truth) {
  n <- length(est)
  b <- mean(est) - truth
  emp <- sd(est)
  mod <- sqrt(mean(se^2))
  cov_own <- mean(lo <= truth & truth <= hi)
  cov_w <- mean(wlo <= truth & truth <= whi)
  data.frame(
    n_rep = n, Truth = truth,
    Bias = b, Bias_MCSE = emp / sqrt(n),
    EmpSE = emp, EmpSE_MCSE = emp / sqrt(2 * (n - 1)),
    RMSE = sqrt(mean((est - truth)^2)),
    ModSE = mod,
    RelErr_ModSE_pct = 100 * (mod / emp - 1),
    RelErr_ModSE_MCSE = 100 * (mod / emp) * sqrt(var(se^2) / (4 * n * mod^4) + 1 / (2 * (n - 1))),
    Cov_Own = 100 * cov_own, Cov_Own_MCSE = 100 * sqrt(cov_own * (1 - cov_own) / n),
    Cov_Wald = 100 * cov_w, Cov_Wald_MCSE = 100 * sqrt(cov_w * (1 - cov_w) / n),
    Bound_At_Truth_pct = 100 * mean(lo == truth | hi == truth),
    Exactly_Truth_pct = 100 * mean(est == truth),
    Reject_Null_Wald_pct = 100 * mean(wlo > 0 | whi < 0)
  )
}

# ---- load ---------------------------------------------------------------------
all_rows <- list()
dropped <- character(0)   # pipelines left out under OALR_ALLOW_MISSING
for (s in scen_names) {
  files <- list.files(comb_dir, pattern = sprintf("^[a-z]+_%s[.]rds$", s), full.names = TRUE)
  if (!length(files)) next
  rows <- bind_rows_fill(lapply(files, readRDS))
  ok <- is.finite(rows$Estimate) & is.finite(rows$SE)
  tb <- table(rows$Method, ok)
  for (m in rownames(tb)) {
    n_bad <- if ("FALSE" %in% colnames(tb)) tb[m, "FALSE"] else 0
    if (n_bad > 0) log_msg(s, ": ", m, " has ", n_bad, " row(s) with a non-finite estimate or SE (excluded)")
  }
  no_rows <- rownames(tb)[if ("TRUE" %in% colnames(tb)) tb[, "TRUE"] == 0 else rep(TRUE, nrow(tb))]
  if (length(no_rows) && !allow_missing) {
    stop("scenario ", s, ": no usable rows for ", paste(no_rows, collapse = ", "),
         ". Investigate, or set OALR_ALLOW_MISSING=1 to summarize without them.", call. = FALSE)
  }
  if (length(no_rows)) dropped <- c(dropped, paste0(s, ": ", no_rows))
  all_rows[[s]] <- rows[ok, ]
}
if (!length(all_rows)) stop("nothing to summarize in ", comb_dir)

common_by_scen <- lapply(all_rows, function(r) Reduce(intersect, split(r$Data_ID, r$Method)))
if (global_common) {
  g <- Reduce(intersect, common_by_scen)
  common_by_scen <- lapply(common_by_scen, function(x) g)
  log_msg("global common replicate set across scenarios: ", length(g))
}

# ---- metrics -------------------------------------------------------------------
out <- list()
for (s in names(all_rows)) {
  rows <- all_rows[[s]]
  truth <- unique(rows$True_RD)
  if (length(truth) != 1) stop("scenario ", s, ": inconsistent True_RD values")
  common <- common_by_scen[[s]]
  dgp <- tryCatch(read_dgp(cfg, s), error = function(e) NULL)
  fl <- if (!is.null(dgp)) dgp$floor else NULL
  ids_by_method <- split(rows$Data_ID, rows$Method)
  log_msg(s, ": ", length(ids_by_method), " pipelines; common replicate set = ", length(common))
  boot_files <- list.files(comb_dir, pattern = sprintf("^[a-z]+_%s_boot[.]rds$", s), full.names = TRUE)
  boots <- setNames(lapply(boot_files, readRDS), sub(sprintf("_%s_boot[.]rds$", s), "", basename(boot_files)))
  for (m in names(ids_by_method)) {
    d <- rows[rows$Method == m & rows$Data_ID %in% common, ]
    d <- d[order(d$Data_ID), ]
    p <- perf(d$Estimate, d$SE, d$CI.Lower, d$CI.Upper, d$Wald.Lower, d$Wald.Upper, truth)
    # type-6 percentile coverage from the saved bootstrap draws
    cov6 <- NA_real_
    if (all(d$CI.Type == "percentile-bootstrap")) {
      fam <- sub("_.*$", "", d$Method_ID[1])
      bl <- boots[[fam]]
      if (!is.null(bl)) {
        cv <- vapply(as.character(d$Data_ID), function(id) {
          x <- bl[[id]]; x <- x[!is.na(x)]
          if (length(x) < 2) return(NA)
          q <- stats::quantile(x, c(0.025, 0.975), type = 6, names = FALSE)
          q[1] <= truth && truth <= q[2]
        }, logical(1))
        cov6 <- 100 * mean(cv, na.rm = TRUE)
      }
    }
    out[[paste(s, m)]] <- cbind(Scenario = s, Method = m, CI_Type = paste(unique(d$CI.Type), collapse = "/"),
                                n_rep_all = length(ids_by_method[[m]]), p,
                                Cov_Own_type6 = cov6,
                                Floor_gcomp = if (!is.null(fl$bias_gcomp)) fl$bias_gcomp else NA_real_,
                                Floor_iptw = if (!is.null(fl$bias_iptw)) fl$bias_iptw else NA_real_,
                                Floor_aipw = if (!is.null(fl$bias_aipw)) fl$bias_aipw else NA_real_,
                                Median_Time_sec = median(d$Computation_Time_sec, na.rm = TRUE))
  }
}
res <- do.call(rbind, out)
rownames(res) <- NULL

# ---- final or interim (the verdict of the last 04_collect.R) --------------------
cr_file <- file.path(comb_dir, "collect_result.txt")
cr <- if (file.exists(cr_file)) readLines(cr_file, warn = FALSE) else character(0)
cr <- setNames(sub("^[^=]*=", "", cr), sub("=.*$", "", cr))
csv_set <- function(k) if (is.na(cr[k]) || !nzchar(cr[k])) character(0) else strsplit(cr[[k]], ",")[[1]]
collect_final <- isTRUE(cr["exit"] %in% c("0", "4", "5"))
gated_out <- setdiff(sub("^GATE_PASSED_", "", list.files(cfg$dgp_dir, pattern = "^GATE_PASSED_")), csv_set("scenarios"))
why <- if (!length(cr)) {
  "no collect verdict (04_collect.R has not run since this change, is running, or failed)"
} else if (!collect_final) {
  sprintf("the last collect exited %s (%s)", cr["exit"], cr["verdict"])
} else {
  c(if (!all(cfg$methods %in% csv_set("methods"))) {
      paste("the last collect covered only the methods", paste(csv_set("methods"), collapse = ","))
    },
    if (length(gated_out)) paste("the last collect did not cover the gated scenario(s)", paste(gated_out, collapse = ",")),
    if (!setequal(names(all_rows), csv_set("scenarios"))) {
      sprintf("scenarios summarized (%s) differ from those the last collect expected (%s)",
              paste(names(all_rows), collapse = ","), paste(csv_set("scenarios"), collapse = ","))
    })
}
final <- !length(why)
if (global_common) res$Common_Set <- "global"
if (allow_missing) res$Allow_Missing <- TRUE
base <- if (final) "performance" else "performance_INTERIM"
if (!final) res <- cbind(Campaign_Complete = FALSE, res)
out_csv <- file.path(out_dir, paste0(base, ".csv"))
write.csv(res, out_csv, row.names = FALSE)
saveRDS(res, file.path(out_dir, paste0(base, ".rds")))
writeLines(c(paste0("summary=", if (final) "FINAL" else "INTERIM"),
             paste0("why_interim=", paste(why, collapse = "; ")),
             paste0("scenarios=", paste(names(all_rows), collapse = ",")),
             paste0("common_set=", if (global_common) "global (OALR_COMMON=global)" else "per scenario"),
             paste0("OALR_ALLOW_MISSING=", Sys.getenv("OALR_ALLOW_MISSING")),
             paste0("pipelines_left_out=", paste(dropped, collapse = "; ")),
             if (length(cr)) paste0("collect_", names(cr), "=", cr),
             paste0("written=", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"))),
           file.path(out_dir, paste0(base, "_info.txt")))
print(res[, c("Scenario", "Method", "n_rep", "Bias", "EmpSE", "RMSE", "RelErr_ModSE_pct", "Cov_Own", "Cov_Wald")], digits = 3)
if (length(dropped)) log_msg("OALR_ALLOW_MISSING: left out (no usable rows): ", paste(dropped, collapse = "; "))
if (final) {
  unlink(file.path(out_dir, paste0("performance_INTERIM", c(".csv", ".rds", "_info.txt"))))
  log_msg("wrote ", out_csv)
} else {
  log_msg("wrote ", out_csv, " -- INTERIM, not the final table: ", paste(why, collapse = "; "))
  if (file.exists(file.path(out_dir, "performance.csv"))) {
    log_msg("results/summary/performance.csv (an earlier final summary) left unchanged")
  }
  if (collect_final) {
    log_msg("the last collect was final, but this summary is not: run 04_collect.R and 05_summarize.R without arguments")
    quit(status = 3)
  }
}
