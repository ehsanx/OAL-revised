# =============================================================================
# supp_report.R -- supplementary saved-result summaries.
#
#   Rscript paper_draft/rerun_report/supp_report.R <root> [--arc <dir>]
#
#   <root>   the FINAL bring-back root (results/, data/, report/). The script refuses
#            unless <root>/report/report_info.txt says report=FINAL and empirical=FINAL
#            and no other (non-superseded) report_info*.txt sits beside it.
#   --arc    the frozen bundle (default ../../arc_rerun from this folder); read only:
#            report_lib.R's rr_init() checks the md5 of the frozen reference files and
#            loads perf() from scripts/05_summarize.R without running anything.
#
# Writes ONLY into <root>/report_supp/ (created; its own files are overwritten on a
# rerun): the supplementary report CSVs and supp_info.txt (provenance: time, root,
# md5 of this script, md5 of every input file read, one line per output file).
#
# Nothing is refit, resampled or simulated. Inputs are the saved estimates
# (results/combined/<m>_<s>.rds), the saved bootstrap draws (_boot.rds), the saved
# PS diagnostics (_psdiag.rds, results/hal_effective_psdiag.rds), the DGP files and
# manifests, results/empirical/*, results/summary/boot_quality.csv and the FINAL
# report tables in <root>/report/ (never modified).
#
# See the repository README for the report workflow.
# Every output row carries Status (FINAL) and Source (input files).
# Exit status: 0 written; 1 refused or error.
# =============================================================================

options(stringsAsFactors = FALSE, warn = 1)

local({
  args_all <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", args_all[grepl("^--file=", args_all)])
  here <- if (length(f)) dirname(normalizePath(f[1], winslash = "/")) else normalizePath(".", winslash = "/")
  assign(".sr_here", here, envir = globalenv())
  assign(".sr_self", if (length(f)) normalizePath(f[1], winslash = "/") else file.path(here, "supp_report.R"),
         envir = globalenv())
})

die <- function(...) {
  cat("supp_report: ", ..., "\n", sep = "")
  quit(save = "no", status = 1)
}

args <- commandArgs(trailingOnly = TRUE)
arc <- file.path(.sr_here, "..", "..", "arc_rerun")
pos <- character(0)
i <- 1L
while (i <= length(args)) {
  if (args[i] == "--arc") {
    if (i + 1L > length(args)) die("--arc needs a value")
    arc <- args[i + 1L]; i <- i + 2L
  } else if (grepl("^--", args[i])) die("unknown option ", args[i])
  else { pos <- c(pos, args[i]); i <- i + 1L }
}
if (length(pos) != 1) die("usage: Rscript supp_report.R <root> [--arc <dir>]")
if (!dir.exists(pos[1])) die("no such folder: ", pos[1])
root <- normalizePath(pos[1], winslash = "/", mustWork = TRUE)
arc <- normalizePath(arc, winslash = "/", mustWork = FALSE)
if (!dir.exists(arc)) die("frozen bundle not found: ", arc)
repo <- normalizePath(file.path(.sr_here, "..", ".."), winslash = "/", mustWork = TRUE)
out_dir <- file.path(root, "report_supp")

# ---- input tracking (every file read is recorded; md5s go to supp_info.txt) -----------------

.inp <- new.env()
.inp$files <- character(0)
use <- function(...) {
  p <- normalizePath(file.path(...), winslash = "/", mustWork = FALSE)
  if (!file.exists(p)) die("required input missing: ", p)
  .inp$files <- union(.inp$files, p)
  p
}
rel <- function(p) {
  p <- normalizePath(p, winslash = "/", mustWork = FALSE)
  if (startsWith(p, paste0(root, "/"))) substring(p, nchar(root) + 2L)
  else if (startsWith(p, paste0(repo, "/"))) paste0("OAL/", substring(p, nchar(repo) + 2L))
  else p
}
rds <- function(...) readRDS(use(...))
csv <- function(..., colClasses = NA) utils::read.csv(use(...), stringsAsFactors = FALSE, colClasses = colClasses)

# ---- the reporting library (read-only use of the frozen bundle) -----------------------------

source(use(.sr_here, "report_lib.R"))
for (f in names(RR$ref_md5)) use(arc, f)
rr_init(arc)

# ---- refuse unless the report is FINAL ---------------------------------------------------

rdir <- file.path(root, "report")
info <- kv_read(use(rdir, "report_info.txt"))
if (!identical(unname(info["report"]), "FINAL")) die("report/report_info.txt has report=", info["report"], ", not FINAL: refused")
if (!identical(unname(info["empirical"]), "FINAL")) die("report/report_info.txt has empirical=", info["empirical"], ", not FINAL: refused")
rivals <- setdiff(list.files(rdir, pattern = "^report_info.*[.]txt$"), "report_info.txt")
rivals <- rivals[!grepl("_SUPERSEDED[.]txt$", rivals)]
if (length(rivals)) die("other report_info files beside report_info.txt (", paste(rivals, collapse = ", "), "): refused")

rp <- function(name) {
  d <- csv(rdir, paste0(name, ".csv"))
  if (!nrow(d) || !all(d$Status == "FINAL")) die("report/", name, ".csv has rows that are not FINAL: refused")
  d
}
met <- rp("metrics"); cats <- rp("categories"); tiers <- rp("tiers"); pairs <- rp("pairs")
psd <- rp("psdiag_summary"); emp <- rp("empirical"); own <- rp("own_set"); sa7 <- rp("sa7_hal2025")
spread <- rp("spread")
pairs$Differ <- as.logical(pairs$Differ)

SRC_REPORT <- function(...) paste0("report/", c(...), ".csv")

# ---- constants -------------------------------------------------------------------------------

SC <- RR$scenarios
METHODS <- RR$methods
ALL11 <- RR_PIPELINES$Pipeline
ADJ <- RR_PIPELINES$Pipeline[RR_PIPELINES$Role == "adjusted"]
CRUDE <- "Crude (unadjusted)"
DISP <- c("LASSO_IPTW (deviance)" = "Screen-IPTW (dev)", "LASSO_IPTW (mse)" = "Screen-IPTW (MSE)",
          "LASSO_TMLE (deviance)" = "Screen-TMLE (dev)", "LASSO_TMLE (mse)" = "Screen-TMLE (MSE)",
          "TMLE (CV-LASSO)" = "CV-LASSO-TMLE", "C-TMLE1 (Collaborative)" = "Collab-LASSO-TMLE",
          "OAL_IPTW" = "OAL-IPTW", "GLiDeR" = "GLiDeR-AIPW", "HAL_GCOMP" = "HAL-Gcomp", "HAL_TMLE" = "HAL-TMLE",
          "Crude (unadjusted)" = "Crude")
disp <- function(p) unname(ifelse(p %in% names(DISP), DISP[p], p))
I_DEV <- "LASSO_IPTW (deviance)"; I_MSE <- "LASSO_IPTW (mse)"
T_DEV <- "LASSO_TMLE (deviance)"; T_MSE <- "LASSO_TMLE (mse)"
CV <- "TMLE (CV-LASSO)"; COLLAB <- "C-TMLE1 (Collaborative)"
OAL <- "OAL_IPTW"; GLI <- "GLiDeR"; HG <- "HAL_GCOMP"; HT <- "HAL_TMLE"
TMLE5 <- c(T_DEV, T_MSE, CV, COLLAB, HT)
IPTW3 <- c(I_DEV, I_MSE, OAL)
BOOT <- data.frame(method = c("oal", "glider", "hal"), Pipeline = c(OAL, GLI, HG))
NEED_OK <- rr_need_ok(RR$n_boot)            # 180 of 200 (check_boot_quality.R need_ok)
CUTS <- RR$tier_cuts                       # 60 s, 3600 s
Z <- stats::qnorm(0.975)

f_ <- function(x, d = 3) ifelse(is.na(x), "NA", formatC(x, format = "f", digits = d))
# d significant digits, keeping significant trailing zeros (flag "#": -0.0020, 0.00200, -34.30); the bare
# trailing point "#" leaves on a whole number ("-34.", "1.e+02") is dropped, and an exact zero prints as "0".
g_ <- function(x, d = 3) {
  out <- trimws(formatC(signif(x, d), format = "g", digits = d, flag = "#"))
  out <- sub("\\.(e|$)", "\\1", out)
  out[!is.na(x) & x == 0] <- "0"
  ifelse(is.na(x), "NA", out)
}
maxdiff <- function(a, b) {
  both_na <- is.na(a) & is.na(b)
  one_na <- xor(is.na(a), is.na(b))
  if (any(one_na)) return(Inf)
  if (all(both_na)) return(0)
  max(abs(a[!both_na] - b[!both_na]))
}

# Find the line of a fixed string in a file (for file:line citations); dies if absent.
cite <- function(file, pattern, label = basename(file)) {
  x <- readLines(use(file), warn = FALSE)
  k <- which(grepl(pattern, x, fixed = TRUE))
  if (!length(k)) die("citation pattern not found in ", file, ": ", pattern)
  paste0(label, ":", k[1])
}

# ---- load saved rows, design files and manifests per scenario --------------------------------

ROWS <- list(); C <- list(); TRUTH <- list(); DGP <- list(); MAN <- list()
for (s in SC) {
  r <- rr_bind(lapply(METHODS, function(m) rds(root, "results", "combined", sprintf("%s_%s.rds", m, s))))
  ROWS[[s]] <- r
  d <- rds(root, "data", "dgp", paste0("dgp_", s, ".rds"))
  DGP[[s]] <- list(floor = d$floor, expected = d$expected, scenario = d$scenario, truth = d$truth)
  rm(d)
  MAN[[s]] <- rds(root, "data", "sim", s, "manifest.rds")
  tr <- unique(r$True_RD)
  if (length(tr) != 1 || abs(tr - DGP[[s]]$truth$RD) > 1e-12) die(s, ": True_RD not unique or differs from the DGP truth")
  TRUTH[[s]] <- tr
  fin <- r[is.finite(r$Estimate) & is.finite(r$SE), , drop = FALSE]
  if (!all(ALL11 %in% fin$Method)) die(s, ": a pipeline has no finite rows")
  if (anyDuplicated(paste(fin$Method, fin$Data_ID))) die(s, ": duplicated finite rows")
  C[[s]] <- sort(Reduce(intersect, lapply(ALL11, function(p) fin$Data_ID[fin$Method == p])))
  nc <- unique(met$n_common[met$Scenario == s & met$Role == "adjusted"])
  if (!identical(as.integer(nc), length(C[[s]]))) die(s, ": recomputed common set (", length(C[[s]]), ") differs from report/metrics.csv n_common (", nc, ")")
}
SRC_COMB <- "results/combined/{crude,lasso,cclasso,oal,glider,hal}_{higher,lowerExp,lowerOut}.rds"
SRC_BOOT <- "results/combined/{oal,glider,hal}_{higher,lowerExp,lowerOut}_boot.rds"

prow <- function(s, p, set = NULL) {
  r <- ROWS[[s]]
  d <- r[r$Method == p & is.finite(r$Estimate) & is.finite(r$SE), , drop = FALSE]
  if (!is.null(set)) d <- d[d$Data_ID %in% set, , drop = FALSE]
  d[order(d$Data_ID), , drop = FALSE]
}
mv <- function(s, p, col) {
  v <- met[met$Scenario == s & met$Pipeline == p, col]
  if (length(v) != 1) die("metrics.csv: no unique row for ", s, " / ", p)
  v
}
cv <- function(s, p, col) {
  v <- cats[cats$Scenario == s & cats$Pipeline == p, col]
  if (length(v) != 1) die("categories.csv: no unique row for ", s, " / ", p)
  v
}

# ---- saved bootstrap draws: successful draws per replicate (one file at a time) ----------------

BOOTN <- list()
T6 <- list()   # SA2: type-6 coverage recomputed from the saved draws, Q1-flagged rows excluded and kept
for (s in SC) for (k in seq_len(nrow(BOOT))) {
  b <- rds(root, "results", "combined", sprintf("%s_%s_boot.rds", BOOT$method[k], s))
  BOOTN[[s]][[BOOT$method[k]]] <- vapply(b, function(x) sum(!is.na(x)), integer(1))
  dq <- prow(s, BOOT$Pipeline[k], C[[s]])
  qp <- setdiff(C[[s]], dq$Data_ID[rr_q1_flag(dq)])          # Q_p: C minus this pipeline's Q1-flagged rows (PD5)
  t_ex <- rr_type6(qp, b, TRUTH[[s]]); t_all <- rr_type6(C[[s]], b, TRUTH[[s]])
  T6[[s]][[BOOT$method[k]]] <- c(n_q = length(qp), n_ex = t_ex$n, cov_ex = t_ex$cov, n_all = t_all$n, cov_all = t_all$cov)
  rm(b, dq)
}

# ---- check the pairs.csv Stat definitions against metrics.csv ------------------

stat_err <- c(abs_bias = 0, empse = 0, rmse = 0)
for (k in seq_len(nrow(pairs))) {
  s <- pairs$Scenario[k]; a <- pairs$Pipeline_a[k]; b <- pairs$Pipeline_b[k]; m <- pairs$Metric[k]
  ref <- switch(m,
                abs_bias = abs(mv(s, a, "Bias")) - abs(mv(s, b, "Bias")),
                empse = log(mv(s, a, "EmpSE") / mv(s, b, "EmpSE")),
                rmse = mv(s, a, "RMSE")^2 - mv(s, b, "RMSE")^2)
  stat_err[m] <- max(stat_err[m], abs(pairs$Stat[k] - ref))
}
if (any(stat_err > 1e-9)) die("pairs.csv Stat does not match its definition: ", paste(names(stat_err), stat_err, collapse = ", "))

pair_get <- function(s, metric, a, b) {
  P <- pairs[pairs$Scenario == s & pairs$Metric == metric, , drop = FALSE]
  i <- which(P$Pipeline_a == a & P$Pipeline_b == b)
  if (length(i) == 1) return(list(stat = P$Stat[i], mcse = P$MCSE[i], differ = isTRUE(P$Differ[i])))
  i <- which(P$Pipeline_a == b & P$Pipeline_b == a)
  if (length(i) == 1) return(list(stat = -P$Stat[i], mcse = P$MCSE[i], differ = isTRUE(P$Differ[i])))
  die("pairs.csv: no pair ", a, " / ", b, " in ", s, " ", metric)
}
lowerP <- function(s, metric, a, b) { x <- pair_get(s, metric, a, b); x$differ && x$stat < 0 }   # a lower than b
higherP <- function(s, metric, a, b) { x <- pair_get(s, metric, a, b); x$differ && x$stat > 0 }  # a higher than b
notworse <- function(s, metric, a, b) !higherP(s, metric, a, b)
pdesc <- function(s, metric, a, b) {
  x <- pair_get(s, metric, a, b)
  lab <- c(abs_bias = "d|Bias|", empse = "logEmpSE ratio", rmse = "dMSE")[metric]
  sprintf("%s %s-%s %s (MCSE %s)%s", lab, disp(a), disp(b), g_(x$stat, 3), g_(x$mcse, 2),
          if (x$differ) " differ" else " n.d.")
}
tier_of <- function(s, metric, p) tiers$Tier[tiers$Scenario == s & tiers$Metric == metric & tiers$Pipeline == p]
tier_members <- function(s, metric, k) tiers$Pipeline[tiers$Scenario == s & tiers$Metric == metric & tiers$Tier == k]
calib <- function(s, p, col) identical(cv(s, p, col), "Calibrated")
cal_all <- function(p, col) all(vapply(SC, function(s) calib(s, p, col), logical(1)))

# runtimes: single-core empirical (time_records.rds)
trec <- rds(root, "results", "empirical", "time_records.rds")
comp25 <- stats::setNames(trec$Computation_Time_sec, trec$Method)     # 2025 definition (SA9; C6, C7, C12)
pipet <- stats::setNames(trec$Pipeline_Time_sec, trec$Method)        # Table 5 definition (section 7)
if (!all(ALL11 %in% names(pipet))) die("time_records.rds does not cover all 11 pipelines")
chk <- emp$Pipeline_Time_sec - pipet[emp$Pipeline]
if (any(abs(chk) > 1e-9)) die("report/empirical.csv Pipeline_Time_sec differs from time_records.rds")
tier25 <- stats::setNames(rr_compute_tier(comp25), names(comp25))
tierP <- stats::setNames(rr_compute_tier(pipet), names(pipet))
if (!all(tierP[emp$Pipeline] == emp$Compute_Tier)) die("report/empirical.csv Compute_Tier differs from the recomputed tier")

OUT <- list()
put <- function(name, df, sources) {
  df <- as.data.frame(df, stringsAsFactors = FALSE)
  df$Status <- "FINAL"
  df$Source <- paste(unique(sources), collapse = "; ")
  df <- df[, c("Status", setdiff(names(df), c("Status", "Source")), "Source"), drop = FALSE]
  rownames(df) <- NULL
  OUT[[name]] <<- df
}

# =============================================================================
# 1. sensitivity_coincide.csv: SA1 (Q1 strict), SA2 (type-6, Q1 exclusion), the PD5 Q1-reduced
#    set, SA4 (global common set), SA5 (own set), and the Q1 bootstrap-quality counts
# =============================================================================

KEYM <- c("Bias", "EmpSE", "RMSE", "RelErr_ModSE_pct", "Cov_Own", "Cov_Wald")
set_metrics <- function(s, sets) {   # sets: named list pipeline -> Data_IDs (or one vector for all)
  do.call(rbind, lapply(ALL11, function(p) {
    st <- if (is.list(sets)) sets[[p]] else sets
    d <- prow(s, p, st)
    b <- rr_block(d, TRUTH[[s]], NULL, FALSE)
    data.frame(Pipeline = p, n = b$n, Bias = b$Bias, EmpSE = b$EmpSE, RMSE = b$RMSE,
               RelErr_ModSE_pct = b$RelErr_ModSE_pct, Cov_Own = b$Cov_Own, Cov_Wald = b$Cov_Wald)
  }))
}
cmp_main <- function(s, x, ref = met) {
  rf <- ref[ref$Scenario == s, , drop = FALSE]
  rf <- rf[match(x$Pipeline, rf$Pipeline), , drop = FALSE]
  vapply(KEYM, function(k) maxdiff(x[[k]], rf[[k]]), numeric(1))
}

# Q1 flags from the rows and from the saved draws
q1_rows <- list(); q1_draws <- list()
for (s in SC) {
  r <- ROWS[[s]]
  fl <- rr_q1_flag(r)
  q1_rows[[s]] <- sort(unique(r$Data_ID[fl]))
  q1_draws[[s]] <- sort(unique(as.integer(unlist(lapply(BOOTN[[s]], function(v) names(v)[v < NEED_OK])))))
}
own_sets <- lapply(stats::setNames(nm = SC), function(s) {
  lapply(stats::setNames(nm = ALL11), function(p) prow(s, p)$Data_ID)
})
G <- sort(Reduce(intersect, C))     # SA4: complete in every scenario for every pipeline (05_summarize.R l. 96-98)

sens <- list()
for (s in SC) {
  # control: the main common set recomputed from the saved rows must reproduce report/metrics.csv
  x0 <- set_metrics(s, C[[s]])
  d0 <- cmp_main(s, x0)
  sens[[length(sens) + 1]] <- data.frame(
    Sensitivity = "Control: main common set C recomputed", Scenario = s,
    Set_Definition = "finite Estimate and SE for all 11 pipelines (PD5; 05_summarize.R line 95)",
    n_set = length(C[[s]]), n_main = length(C[[s]]), Set_Identical_To_Main = TRUE,
    n_pipelines = length(ALL11), t(d0), MaxAbsDiff_All = max(d0),
    Coincides = TRUE,
    Reading = "control: recomputation on C reproduces report/metrics.csv",
    check.names = FALSE)
  # SA1
  s1 <- setdiff(C[[s]], union(q1_rows[[s]], q1_draws[[s]]))
  x1 <- set_metrics(s, s1); d1 <- cmp_main(s, x1)
  id1 <- identical(as.integer(s1), as.integer(C[[s]]))
  sens[[length(sens) + 1]] <- data.frame(
    Sensitivity = "SA1 Q1 strict", Scenario = s,
    Set_Definition = sprintf("C minus replicates with a Q1-flagged bootstrap row (< %d of %d draws): %d flagged by the rows, %d by the saved draws",
                             NEED_OK, RR$n_boot, length(intersect(C[[s]], q1_rows[[s]])), length(intersect(C[[s]], q1_draws[[s]]))),
    n_set = length(s1), n_main = length(C[[s]]), Set_Identical_To_Main = id1,
    n_pipelines = length(ALL11), t(d1), MaxAbsDiff_All = max(d1),
    Coincides = id1,
    Reading = if (id1) "coincides with the main analysis (no Q1-flagged row): reported as such, not as an independent check" else "differs from the main analysis",
    check.names = FALSE)
  # SA4
  x4 <- set_metrics(s, G); d4 <- cmp_main(s, x4)
  id4 <- identical(as.integer(G), as.integer(C[[s]]))
  sens[[length(sens) + 1]] <- data.frame(
    Sensitivity = "SA4 global common set", Scenario = s,
    Set_Definition = "Data_IDs with a finite Estimate and SE for every pipeline in every scenario (OALR_COMMON=global, the 2025 rule)",
    n_set = length(G), n_main = length(C[[s]]), Set_Identical_To_Main = id4,
    n_pipelines = length(ALL11), t(d4), MaxAbsDiff_All = max(d4),
    Coincides = id4,
    Reading = if (id4) "coincides with the main analysis (no failed row in any scenario): reported as such, not as an independent check" else "differs from the main analysis",
    check.names = FALSE)
  # SA5: own sets, recomputed from the rows and compared with report/own_set.csv and metrics.csv
  x5 <- set_metrics(s, own_sets[[s]])
  d5 <- cmp_main(s, x5)
  d5own <- cmp_main(s, x5, own[own$Role %in% c("adjusted", "reference-crude"), , drop = FALSE])
  ow <- own[own$Scenario == s & own$Pipeline %in% ALL11, , drop = FALSE]
  d5file <- vapply(KEYM, function(k) maxdiff(ow[[k]], met[met$Scenario == s, ][match(ow$Pipeline, met$Pipeline[met$Scenario == s]), k]), numeric(1))
  id5 <- all(vapply(ALL11, function(p) identical(as.integer(sort(own_sets[[s]][[p]])), as.integer(C[[s]])), logical(1)))
  sens[[length(sens) + 1]] <- data.frame(
    Sensitivity = "SA5 own set", Scenario = s,
    Set_Definition = sprintf("each pipeline on all its finite replicates (report/own_set.csv; n_own %s); own_set.csv vs recomputation max diff %s",
                             paste(unique(ow$n_own), collapse = "/"), g_(max(d5own), 2)),
    n_set = min(lengths(own_sets[[s]])), n_main = length(C[[s]]), Set_Identical_To_Main = id5,
    n_pipelines = length(ALL11), t(pmax(d5, d5file)), MaxAbsDiff_All = max(c(d5, d5file)),
    Coincides = id5,
    Reading = if (id5) "coincides with the main analysis (every own set equals C): reported as such, not as an independent check" else "differs from the main analysis",
    check.names = FALSE)
}
sens <- do.call(rbind, sens)
names(sens) <- sub("^(Bias|EmpSE|RMSE|RelErr_ModSE_pct|Cov_Own|Cov_Wald)$", "MaxAbsDiff_\\1", names(sens))
k_w <- match("MaxAbsDiff_Cov_Wald", names(sens))
sens$MaxAbsDiff_Cov_Own_type6 <- NA_real_
sens <- sens[, c(names(sens)[seq_len(k_w)], "MaxAbsDiff_Cov_Own_type6", setdiff(names(sens)[-seq_len(k_w)], "MaxAbsDiff_Cov_Own_type6"))]
srow <- function(vals) {
  r <- sens[1, , drop = FALSE]; r[1, ] <- NA
  for (k in names(vals)) r[[k]] <- vals[[k]]
  r
}
# SA2 (exclusion clause) and the PD5 Q1 split: the Q1-reduced columns of report/metrics.csv against
# their unreduced (*_all, flagged rows kept) columns; SA2 also recomputed from the saved draws (T6)
extra <- list()
for (s in SC) {
  n_c <- length(C[[s]])
  ms <- met[met$Scenario == s & met$Pipeline %in% ALL11, , drop = FALSE]
  bp <- ms[match(BOOT$Pipeline, ms$Pipeline), , drop = FALSE]
  t6 <- do.call(rbind, T6[[s]])[match(BOOT$method, names(T6[[s]])), , drop = FALSE]
  if (any(abs(t6[, "cov_ex"] - bp$Cov_Own_type6) > 1e-9) || any(t6[, "n_ex"] != bp$n_type6) ||
      any(abs(t6[, "cov_all"] - bp$Cov_Own_type6_all) > 1e-9))
    die("SA2: type-6 coverage recomputed from the saved draws differs from report/metrics.csv in ", s)
  d2 <- max(maxdiff(bp$Cov_Own_type6, bp$Cov_Own_type6_all), maxdiff(t6[, "cov_ex"], t6[, "cov_all"]))
  id2 <- all(t6[, "n_q"] == n_c) && all(bp$n_type6 == n_c) && all(bp$n_Q1 == n_c) &&
    all(t6[, "n_all"] == n_c) && isTRUE(sum(bp$Q1_n_flagged_common) == 0)
  extra[[length(extra) + 1]] <- srow(list(
    Sensitivity = "SA2 type-6 coverage, Q1 exclusion", Scenario = s,
    Set_Definition = sprintf(paste("type-6 percentile coverage of %s on C minus each pipeline's Q1-flagged rows, with its own denominator:",
                                   "n_type6 %s, n_Q1 %s, n_common %d; Q1-flagged rows in C %d; recomputed from the saved draws",
                                   "(agrees with report/metrics.csv Cov_Own_type6 and Cov_Own_type6_all)"),
                             paste(disp(BOOT$Pipeline), collapse = ", "), paste(bp$n_type6, collapse = "/"),
                             paste(bp$n_Q1, collapse = "/"), n_c, sum(bp$Q1_n_flagged_common)),
    n_set = min(t6[, "n_ex"]), n_main = n_c, Set_Identical_To_Main = id2, n_pipelines = nrow(bp),
    MaxAbsDiff_Cov_Own_type6 = d2, MaxAbsDiff_All = d2, Coincides = id2,
    Reading = if (id2) paste("coincides: no Q1-flagged row, so the exclusion removes nothing and type-6 coverage is computed on C",
                             "(equal to its flagged-kept value); the type-6 coverage values themselves remain the SA2 result")
              else "differs: Q1-flagged rows removed"))
  dq1 <- c(EmpSE = maxdiff(ms$EmpSE_Q1, ms$EmpSE), RelErr = maxdiff(ms$RelErr_ModSE_pct, ms$RelErr_ModSE_pct_all),
           Own = maxdiff(ms$Cov_Own, ms$Cov_Own_all), Wald = maxdiff(ms$Cov_Wald, ms$Cov_Wald_all))
  dmod <- maxdiff(ms$ModSE, ms$ModSE_all)
  id5q <- isTRUE(all(ms$n_Q1 == n_c)) && isTRUE(sum(ms$Q1_n_flagged_common, na.rm = TRUE) == 0)
  extra[[length(extra) + 1]] <- srow(list(
    Sensitivity = "PD5 Q1-reduced set (SE accuracy, coverage)", Scenario = s,
    Set_Definition = sprintf(paste("per pipeline, C minus its Q1-flagged rows (PD5): the set of ModSE, RelErr_ModSE_pct, EmpSE_Q1,",
                                   "Cov_Own, Cov_Wald and the bias-eliminated coverage (SA3); n_Q1 %s over the %d pipelines, n_common %d;",
                                   "compared with the unreduced columns (EmpSE, *_all); max |ModSE - ModSE_all| %s.",
                                   "Bias, EmpSE and RMSE always use C (not affected)"),
                             paste(unique(ms$n_Q1), collapse = "/"), nrow(ms), n_c, trimws(g_(dmod, 2))),
    n_set = min(ms$n_Q1), n_main = n_c, Set_Identical_To_Main = id5q, n_pipelines = nrow(ms),
    MaxAbsDiff_EmpSE = dq1[["EmpSE"]], MaxAbsDiff_RelErr_ModSE_pct = dq1[["RelErr"]],
    MaxAbsDiff_Cov_Own = dq1[["Own"]], MaxAbsDiff_Cov_Wald = dq1[["Wald"]], MaxAbsDiff_All = max(dq1, dmod),
    Coincides = id5q,
    Reading = if (id5q) "coincides: no Q1-flagged row, so every Q1-reduced column equals its unreduced column (EmpSE_Q1 = EmpSE)"
              else "differs: Q1-flagged rows removed"))
}
sens <- rbind(sens, do.call(rbind, extra))
SENS_ORDER <- c("Control: main common set C recomputed", "PD5 Q1-reduced set (SE accuracy, coverage)", "SA1 Q1 strict",
                "SA2 type-6 coverage, Q1 exclusion", "SA4 global common set", "SA5 own set")
if (!all(sens$Sensitivity %in% SENS_ORDER)) die("sensitivity_coincide: unexpected row label")
sens <- sens[order(match(sens$Scenario, SC), match(sens$Sensitivity, SENS_ORDER)), , drop = FALSE]
# report/*.csv hold 15 significant digits, so a recomputation on the same set differs from them only
# at that precision; a real difference (a different set) would be orders of magnitude larger
sens$Diff_At_CSV_Precision <- sens$MaxAbsDiff_All < 1e-12
sens$n_boot_rows_checked <- NA_integer_; sens$n_boot_rows_below_180 <- NA_integer_
sens$min_successful_draws <- NA_real_; sens$n_boot_rows_checked_draws <- NA_integer_
sens$n_boot_rows_below_180_draws <- NA_integer_; sens$min_successful_draws_saved <- NA_real_

bq <- csv(root, "results", "summary", "boot_quality.csv",
          colClasses = c(flagged_ids = "character", n_boot = "character", min_required = "character"))
bq_sim <- bq[bq$scenario %in% SC, , drop = FALSE]
bq_emp <- bq[bq$scenario == "empirical", , drop = FALSE]
if (nrow(bq_sim) != 9 || nrow(bq_emp) != 3) die("boot_quality.csv: expected 9 simulation and 3 empirical rows")
sim_draw_counts <- unlist(lapply(SC, function(s) unlist(BOOTN[[s]])))
emp_draws <- vapply(c("oal", "glider", "hal"), function(m) {
  x <- rds(root, "results", "empirical", paste0(m, ".rds"))
  sum(!is.na(x$extras$boot_draws))
}, integer(1))
qrow <- function(lab, sub, nr, nf, mn, nd, nfd, mnd, note,
                 none = "no bootstrap row below 180 of 200 draws: the Q1 rule removes nothing") {
  r <- sens[1, , drop = FALSE]; r[1, ] <- NA
  r$Sensitivity <- lab; r$Scenario <- sub; r$Set_Definition <- note
  r$n_boot_rows_checked <- nr; r$n_boot_rows_below_180 <- nf; r$min_successful_draws <- mn
  r$n_boot_rows_checked_draws <- nd; r$n_boot_rows_below_180_draws <- nfd; r$min_successful_draws_saved <- mnd
  r$Coincides <- NA; r$Reading <- if (nf == 0 && nfd == 0) none else "Q1-flagged rows present"
  r
}
sens <- rbind(sens,
  qrow("Q1 bootstrap-quality check", "simulation (9 cells)", sum(bq_sim$n_reps), sum(bq_sim$n_flagged),
       min(as.numeric(bq_sim$min_successful)), length(sim_draw_counts), sum(sim_draw_counts < NEED_OK), min(sim_draw_counts),
       "boot_quality.csv rows (check_boot_quality.R all all --empirical) beside the counts from the saved draws (_boot.rds)",
       none = "no bootstrap row below 180 of 200 draws: the Q1 rule removes nothing (SA1, SA2 and the PD5 Q1-reduced set coincide with C)"),
  qrow("Q1 bootstrap-quality check", "empirical (3 rows)", sum(bq_emp$n_reps), sum(bq_emp$n_flagged),
       min(as.numeric(bq_emp$min_successful)), length(emp_draws), sum(emp_draws < NEED_OK), min(emp_draws),
       "boot_quality.csv empirical rows beside the saved draws in results/empirical/{oal,glider,hal}.rds",
       none = "no bootstrap row below 180 of 200 draws: no empirical interval is marked"),
  qrow("Q1 bootstrap-quality check", "all", sum(bq$n_reps), sum(bq$n_flagged), min(as.numeric(bq$min_successful)),
       length(sim_draw_counts) + length(emp_draws), sum(sim_draw_counts < NEED_OK) + sum(emp_draws < NEED_OK),
       min(c(sim_draw_counts, emp_draws)), "simulation + empirical",
       none = "no bootstrap row below 180 of 200 draws: nothing removed from the simulation sets, no empirical interval marked"))
put("sensitivity_coincide", sens,
    c(SRC_COMB, SRC_BOOT, SRC_REPORT("metrics", "own_set"), "results/summary/boot_quality.csv",
      "results/empirical/{oal,glider,hal}.rds"))

# =============================================================================
# 2. sa6_tmle_alt_target.csv (SA6)
# =============================================================================

gwt_ref <- paste(cite(file.path(arc, "R", "utils.R"), "run_tmle <- function(", "R/utils.R"),
                 cite(file.path(arc, "R", "utils.R"), "target.gwt = !gwt", "R/utils.R"),
                 cite(file.path(arc, "R", "utils.R"), "tmle_alt_cols <- function(", "R/utils.R"),
                 cite(file.path(arc, "config", "config.R"), "tmle_target_gwt = TRUE", "config/config.R"), sep = ", ")
sa6 <- list()
for (s in SC) for (p in TMLE5) {
  d <- prow(s, p, C[[s]])
  ok <- is.finite(d$TMLE_AltTarget_Estimate) & is.finite(d$TMLE_AltTarget_SE)
  dA <- d[ok, , drop = FALSE]
  n <- nrow(dA)
  ea <- dA$TMLE_AltTarget_Estimate; sa <- dA$TMLE_AltTarget_SE
  pa <- rr_ref("perf")(ea, sa, ea - Z * sa, ea + Z * sa, ea - Z * sa, ea + Z * sa, TRUTH[[s]])
  pp <- rr_ref("perf")(dA$Estimate, dA$SE, dA$Wald.Lower, dA$Wald.Upper, dA$Wald.Lower, dA$Wald.Upper, TRUTH[[s]])
  cov196 <- (ea - 1.96 * sa <= TRUTH[[s]]) & (TRUTH[[s]] <= ea + 1.96 * sa)
  covz <- (ea - Z * sa <= TRUTH[[s]]) & (TRUTH[[s]] <= ea + Z * sa)
  dd <- ea - dA$Estimate
  cat_alt <- rr_category(pa$Cov_Wald, pa$Cov_Wald_MCSE, pa$RelErr_ModSE_pct, pa$RelErr_ModSE_MCSE)
  cat_pri <- cv(s, p, "Category_Wald")
  cat_pri_re <- rr_category(pp$Cov_Wald, pp$Cov_Wald_MCSE, pp$RelErr_ModSE_pct, pp$RelErr_ModSE_MCSE)
  if (n == length(C[[s]]) && !identical(cat_pri, cat_pri_re)) die("SA6: primary Category_Wald not reproduced for ", s, " ", p)
  gw <- unique(d$TMLE_Target_GWT)
  sa6[[length(sa6) + 1]] <- data.frame(
    Scenario = s, Pipeline = p, Display_Name = disp(p), n_common = length(C[[s]]), n = n,
    n_alt_nonfinite = sum(!ok), Primary_Target_GWT = paste(gw, collapse = ","),
    Alt_Target_GWT = paste(!gw, collapse = ","),
    Alt_Bias = pa$Bias, Alt_Bias_MCSE = pa$Bias_MCSE, Alt_EmpSE = pa$EmpSE, Alt_EmpSE_MCSE = pa$EmpSE_MCSE,
    Alt_RMSE = pa$RMSE, Alt_RMSE_MCSE = rr_rmse_mcse(ea - TRUTH[[s]]), Alt_ModSE = pa$ModSE,
    Alt_RelErr_ModSE_pct = pa$RelErr_ModSE_pct, Alt_RelErr_ModSE_MCSE = pa$RelErr_ModSE_MCSE,
    Alt_Cov_Wald = pa$Cov_Wald, Alt_Cov_Wald_MCSE = pa$Cov_Wald_MCSE,
    Alt_Cov_Wald_1.96 = 100 * mean(cov196), n_cov_indicator_differs_1.96_vs_qnorm = sum(cov196 != covz),
    Primary_Bias = pp$Bias, Primary_Bias_MCSE = pp$Bias_MCSE, Primary_EmpSE = pp$EmpSE, Primary_RMSE = pp$RMSE,
    Primary_RelErr_ModSE_pct = pp$RelErr_ModSE_pct, Primary_Cov_Wald = pp$Cov_Wald,
    Diff_Bias_Alt_minus_Primary = mean(dd), Diff_Bias_MCSE = stats::sd(dd) / sqrt(n),
    Diff_Bias_Beyond_2MCSE = abs(mean(dd)) > 2 * stats::sd(dd) / sqrt(n),
    MaxAbs_Diff_Estimate = max(abs(dd)), Mean_Diff_SE_Alt_minus_Primary = mean(sa - dA$SE),
    Alt_Category_Wald = cat_alt, Primary_Category_Wald = cat_pri, Category_Same = identical(cat_alt, cat_pri),
    Explanation = paste0("TMLE_Target_GWT records the targeting of the primary estimate: TRUE = tmle(..., target.gwt = TRUE), ",
                         "the weighted-regression fluctuation (clever covariate as a weight; the tmle 2.0.1.1 default used in 2025). ",
                         "The alternative is a second tmle() call with target.gwt = FALSE (clever covariate as a covariate; tmle 2.1.1 default) ",
                         "on the same Q and g1W, run after the primary call; the RNG stream is preserved around it (with_preserved_rng), ",
                         "so it does not perturb later draws (", gwt_ref, "). Alternative Wald interval uses qnorm(0.975) as Wald.Lower/Upper do."),
    check.names = FALSE)
}
sa6 <- do.call(rbind, sa6)
put("sa6_tmle_alt_target", sa6,
    c("results/combined/{lasso,cclasso,hal}_{higher,lowerExp,lowerOut}.rds", SRC_REPORT("categories"),
      "OAL/arc_rerun/R/utils.R", "OAL/arc_rerun/config/config.R"))

# =============================================================================
# 3. sa8_floor_labs.csv (SA8)
# =============================================================================

sa8 <- do.call(rbind, lapply(SC, function(s) {
  fl <- DGP[[s]]$floor
  if (!is.null(fl$error)) die("dgp_", s, ".rds floor has an error: ", fl$error)
  data.frame(Scenario = s, Expected_Crude_Bias = DGP[[s]]$expected$crude_bias,
             Floor_gcomp = fl$bias_gcomp, Floor_iptw = fl$bias_iptw, Floor_aipw = fl$bias_aipw,
             Floor_labs_gcomp = fl$labs_bias_gcomp, Floor_labs_iptw = fl$labs_bias_iptw, Floor_labs_aipw = fl$labs_bias_aipw,
             Diff_labs_minus_main_gcomp = fl$labs_bias_gcomp - fl$bias_gcomp,
             Diff_labs_minus_main_iptw = fl$labs_bias_iptw - fl$bias_iptw,
             Diff_labs_minus_main_aipw = fl$labs_bias_aipw - fl$bias_aipw,
             n_proxies_kept = fl$n_proxies_kept, n_count_proxies_kept = fl$n_count_proxies_kept,
             n_count_proxies = fl$n_count_proxies,
             Floor_metrics_csv_match = isTRUE(abs(mv(s, "Floor g-computation", "Bias") - fl$bias_gcomp) < 1e-12 &&
                                                abs(mv(s, "Floor IPTW", "Bias") - fl$bias_iptw) < 1e-12 &&
                                                abs(mv(s, "Floor AIPW", "Bias") - fl$bias_aipw) < 1e-12),
             Definition = paste("Population-limit bias over the anchor of main-terms logistic working models on the investigator",
                                "covariates plus the proxies kept with probability >= 0.5 by the 20-row screen at n = 4,500",
                                "(arc_rerun/R/dgp.R dgp_floor); labs_*: the same with the six laboratory transforms l1-l6 added.",
                                "Exact design quantities; no MCSE."))
}))
put("sa8_floor_labs", sa8, c("data/dgp/dgp_{higher,lowerExp,lowerOut}.rds", SRC_REPORT("metrics")))

# =============================================================================
# 4. sa9_runtime_2025def.csv (SA9)
# =============================================================================

sa9 <- do.call(rbind, lapply(ALL11, function(p) {
  e <- emp[emp$Pipeline == p, ]
  sim <- vapply(SC, function(s) mv(s, p, "Median_Time_sec"), numeric(1))
  data.frame(Pipeline_Order = RR_PIPELINES$Pipeline_Order[RR_PIPELINES$Pipeline == p], Pipeline = p,
             Display_Name = disp(p), Role = RR_PIPELINES$Role[RR_PIPELINES$Pipeline == p],
             Pipeline_Time_sec = unname(pipet[p]), Tier_Pipeline = unname(tierP[p]),
             Borderline_Pipeline = rr_tier_borderline(unname(pipet[p])),
             Computation_Time_sec = unname(comp25[p]), Tier_2025def = unname(tier25[p]),
             Borderline_2025def = rr_tier_borderline(unname(comp25[p])),
             Tier_Changes = unname(tierP[p] != tier25[p]),
             Borderline_Changes = rr_tier_borderline(unname(pipet[p])) != rr_tier_borderline(unname(comp25[p])),
             Resumed = e$Resumed, cpus = e$cpus, host = e$host,
             Sim_Median_Time_sec_higher = sim[["higher"]], Sim_Median_Time_sec_lowerExp = sim[["lowerExp"]],
             Sim_Median_Time_sec_lowerOut = sim[["lowerOut"]],
             Note = paste("Tiers: fast < 60 s, moderate 60 s to < 1 h, slow >= 1 h; borderline within a factor of 2 of a cut.",
                          "Computation_Time_sec (2025 definition) omits the shared selection fits for the LASSO and C-TMLE rows.",
                          "Sim_Median_Time_sec: median Computation_Time_sec over the common set, up to 31 workers per node,",
                          "suite totals for lasso and cclasso; context only, not used for tiers."))
}))
put("sa9_runtime_2025def", sa9, c("results/empirical/time_records.rds", SRC_REPORT("empirical", "metrics")))

# =============================================================================
# 5. m11_oal_lambda.csv (M11)
# =============================================================================

cfg_file <- file.path(arc, "config", "config.R")
cl <- readLines(use(cfg_file), warn = FALSE)
gl <- grep("oal_lambda_grid\\s*=", cl, value = TRUE)
if (length(gl) != 1) die("config.R: oal_lambda_grid not found once")
rhs <- sub("^.*oal_lambda_grid\\s*=\\s*", "", sub("\\s*#.*$", "", gl))
rhs <- sub(",\\s*$", "", rhs)
ex <- parse(text = rhs)[[1]]
if (!is.call(ex) || !identical(as.character(ex[[1]]), "seq") || !all(vapply(as.list(ex)[-1], is.numeric, logical(1)) |
                                                                   vapply(as.list(ex)[-1], function(a) is.call(a) && identical(as.character(a[[1]]), "-") && is.numeric(a[[2]]), logical(1))))
  die("config.R: oal_lambda_grid is not a plain seq() of numbers: ", rhs)
GRID <- eval(ex, envir = baseenv())
oal_file <- file.path(arc, "R", "methods", "m_oal.R")
ref <- function(pat) cite(oal_file, pat, "R/methods/m_oal.R")
cite_grid <- paste0(cite(cfg_file, "oal_lambda_grid  =", "config/config.R"), "; used at ", ref("lambda_grid <- cfg$oal_lambda_grid"))
m11_run <- function(run, x) {
  le <- x$Lambda_Exponent
  cnt <- vapply(GRID, function(g) sum(abs(le - g) < 1e-9, na.rm = TRUE), integer(1))
  names(cnt) <- paste0("n_Lambda_Exponent_", sub("-", "m", formatC(GRID, format = "d")))
  off <- sum(!vapply(le, function(v) any(abs(v - GRID) < 1e-9), logical(1)))
  n <- nrow(x)
  fb <- x$N_Boot_Draws_With_Lambda_Fallback; bf <- x$N_Boot_Lambda_Failed
  data.frame(Run = run, n_reps = n,
             n_reps_N_Lambda_Failed_gt0 = sum(x$N_Lambda_Failed > 0), sum_N_Lambda_Failed = sum(x$N_Lambda_Failed),
             Lambda_Grid = paste(GRID, collapse = ","), t(cnt), n_off_grid = off,
             n_at_lower_edge = sum(abs(le - min(GRID)) < 1e-9), pct_at_lower_edge = 100 * mean(abs(le - min(GRID)) < 1e-9),
             n_at_upper_edge = sum(abs(le - max(GRID)) < 1e-9), pct_at_upper_edge = 100 * mean(abs(le - max(GRID)) < 1e-9),
             sum_N_Boot_Draws_With_Lambda_Fallback = sum(fb), median_N_Boot_Draws_With_Lambda_Fallback = stats::median(fb),
             max_N_Boot_Draws_With_Lambda_Fallback = max(fb),
             pct_boot_draws_with_fallback = 100 * sum(fb) / (n * RR$n_boot),
             n_reps_any_boot_fallback = sum(fb > 0),
             sum_N_Boot_Lambda_Failed = sum(bf), n_reps_any_boot_lambda_failed = sum(bf > 0),
             sum_N_Boot_Errors = sum(x$N_Boot_Errors), min_N_Successful_Boots = min(x$N_Successful_Boots),
             check.names = FALSE)
}
m11 <- list()
for (s in SC) {
  x <- prow(s, OAL, C[[s]])
  m11[[s]] <- m11_run(s, x)
}
eo <- rds(root, "results", "empirical", "oal.rds")$rows
m11[["empirical"]] <- m11_run("empirical", eo)
m11 <- do.call(rbind, m11)
m11$Set <- c(rep("common set C (all replicates)", length(SC)), "empirical run (1 fit)")
put("m11_oal_lambda", m11, c("results/combined/oal_{higher,lowerExp,lowerOut}.rds", "results/empirical/oal.rds",
                             "OAL/arc_rerun/config/config.R", "OAL/arc_rerun/R/methods/m_oal.R"))
m11c <- data.frame(
  Column = c("Lambda_Exponent", "N_Lambda_Failed", "N_Boot_Draws_With_Lambda_Fallback", "N_Boot_Lambda_Failed",
             "N_Boot_Errors", "Lambda_Grid", "n_at_lower_edge / n_at_upper_edge"),
  Meaning = c(paste0("The grid exponent l selected for the point fit by minimum weighted absolute mean difference (wAMD); ",
                     "the penalty is lambda = n^l and the adaptive-weight exponent is gamma = 2 (gamma_factor - l + 1)."),
              paste0("Point fit: the number of grid values at which the lqa fit failed; that value gets wAMD = Inf ",
                     "and the best remaining value is used (the 2026 robustness change). 0 = no fallback."),
              paste0("Bootstrap: the number of the 200 resamples whose selection had at least one failed grid value ",
                     "(a fallback draw). A resample whose fit failed at every value is an error (NA draw), not a fallback."),
              "Bootstrap: total failed grid values summed over the 200 resamples.",
              "Bootstrap: resamples that errored (NA draw).",
              "oal_lambda_grid in the run configuration.",
              "Replicates whose selected exponent is the smallest / largest grid value."),
  Code_Ref = c(paste(ref("optimal_lambda_val <- lambda_grid[which.min(wAMD_vec)]"), ref("Lambda_Exponent = point_results$lambda"),
                     ref("gamma_vals <- 2 * (gamma_factor - lambda_grid + 1)"), ref("lqa::adaptive.lasso(lambda = n^(lambda_grid[i])"), sep = "; "),
               paste(ref("n_lambda_failed <<- n_lambda_failed + 1L"), ref("N_Lambda_Failed = point_results$n_lambda_failed"), sep = "; "),
               paste(ref("stat_errors$draws_fallback <- stat_errors$draws_fallback + 1L"),
                     ref("N_Boot_Draws_With_Lambda_Fallback = stat_errors$draws_fallback"),
                     ref("if (all(!is.finite(wAMD_vec))) stop("), sep = "; "),
               paste(ref("stat_errors$lambda_failed <- stat_errors$lambda_failed + nf"),
                     ref("N_Boot_Lambda_Failed = stat_errors$lambda_failed"), sep = "; "),
               paste(ref("stat_errors$n <- stat_errors$n + 1L"), ref("N_Boot_Errors = stat_errors$n"), sep = "; "),
               cite_grid,
               cite_grid))
put("m11_oal_lambda_columns", m11c, c("OAL/arc_rerun/R/methods/m_oal.R", "OAL/arc_rerun/config/config.R"))

# =============================================================================
# 6. resumed_and_q1.csv
# =============================================================================

rq <- list()
for (s in SC) for (k in seq_len(nrow(BOOT))) {
  p <- BOOT$Pipeline[k]; m <- BOOT$method[k]
  r <- ROWS[[s]]; d <- r[r$Method == p, , drop = FALSE]
  rs <- d[!is.na(d$Boot_Resumed_From), , drop = FALSE]
  bn <- BOOTN[[s]][[m]]
  mism <- sum(bn[as.character(d$Data_ID)] != d$N_Successful_Boots, na.rm = TRUE) +
    sum(is.na(bn[as.character(d$Data_ID)]))
  rsb <- bn[as.character(rs$Data_ID)]
  b1 <- bq_sim[bq_sim$scenario == s & bq_sim$method == m, ]
  rq[[length(rq) + 1]] <- data.frame(
    Cell = paste0(m, "/", s), Scenario = s, Method_Family = m, Pipeline = p, n_reps = nrow(d),
    n_resumed = nrow(rs), n_resumed_in_common = sum(rs$Data_ID %in% C[[s]]),
    Resumed_Data_IDs = paste(rs$Data_ID, collapse = ","), Boot_Resumed_From_values = paste(rs$Boot_Resumed_From, collapse = ","),
    Resumed_min_saved_draws = if (nrow(rs)) min(rsb) else NA_real_,
    Q1_flagged_rows = sum(rr_q1_flag(d)), Q1_flagged_from_saved_draws = sum(bn < NEED_OK),
    min_N_Successful_Boots = min(d$N_Successful_Boots), min_saved_draws = min(bn),
    total_N_Boot_Errors = sum(d$N_Boot_Errors), n_N_Successful_Boots_ne_saved = mism,
    boot_quality_agrees = nrow(b1) == 1 && b1$n_flagged == sum(rr_q1_flag(d)) &&
      as.numeric(b1$min_successful) == min(d$N_Successful_Boots) && b1$sum_boot_errors == sum(d$N_Boot_Errors),
    metrics_n_resumed_common = mv(s, p, "n_resumed_common"))
}
for (m in BOOT$method) {
  x <- rds(root, "results", "empirical", paste0(m, ".rds"))
  p <- BOOT$Pipeline[BOOT$method == m]
  d <- x$rows[x$rows$Method == p, , drop = FALSE]
  nb <- sum(!is.na(x$extras$boot_draws))
  b1 <- bq_emp[bq_emp$method == m, ]
  rq[[length(rq) + 1]] <- data.frame(
    Cell = paste0(m, "/empirical"), Scenario = "empirical", Method_Family = m, Pipeline = p, n_reps = nrow(d),
    n_resumed = sum(!is.na(d$Boot_Resumed_From)), n_resumed_in_common = NA_integer_,
    Resumed_Data_IDs = "", Boot_Resumed_From_values = paste(d$Boot_Resumed_From[!is.na(d$Boot_Resumed_From)], collapse = ","),
    Resumed_min_saved_draws = NA_real_,
    Q1_flagged_rows = sum(rr_q1_flag(d)), Q1_flagged_from_saved_draws = sum(nb < NEED_OK),
    min_N_Successful_Boots = min(d$N_Successful_Boots), min_saved_draws = nb,
    total_N_Boot_Errors = sum(d$N_Boot_Errors), n_N_Successful_Boots_ne_saved = sum(d$N_Successful_Boots != nb),
    boot_quality_agrees = nrow(b1) == 1 && b1$n_flagged == sum(rr_q1_flag(d)) &&
      as.numeric(b1$min_successful) == min(d$N_Successful_Boots) && b1$sum_boot_errors == sum(d$N_Boot_Errors),
    metrics_n_resumed_common = NA_integer_)
}
rq <- do.call(rbind, rq)
rq$Note <- "Boot_Resumed_From = the draw at which an interrupted bootstrap resumed from its checkpoint with the saved RNG state (identical draws; arc_rerun/R/utils.R boot_loop); 201 = only the point fit redone"
put("resumed_and_q1", rq, c(SRC_COMB, SRC_BOOT, "results/summary/boot_quality.csv",
                            "results/empirical/{oal,glider,hal}.rds", SRC_REPORT("metrics")))

# =============================================================================
# 7. table5.csv (PD8)
# =============================================================================

worst <- function(v) c("A", "B", "C")[max(match(v, c("A", "B", "C")))]
t5 <- do.call(rbind, lapply(ADJ, function(p) {
  pa <- vapply(SC, function(s) cv(s, p, "Point_Accuracy"), character(1))
  pb <- vapply(SC, function(s) isTRUE(as.logical(cv(s, p, "Point_Borderline"))), logical(1))
  w <- worst(pa)
  e <- emp[emp$Pipeline == p, ]
  row <- data.frame(Pipeline_Order = RR_PIPELINES$Pipeline_Order[RR_PIPELINES$Pipeline == p], Pipeline = p,
                    Display_Name = disp(p), Own_Interval = RR_PIPELINES$CI_Type[RR_PIPELINES$Pipeline == p],
                    Point_Accuracy_Worst = w, Point_Borderline_Any = any(pb), Point_Borderline_At_Worst = any(pb[pa == w]))
  for (s in SC) {
    row[[paste0("Point_Accuracy_", s)]] <- pa[[s]]
    row[[paste0("Point_Borderline_", s)]] <- pb[[s]]
    row[[paste0("r_", s)]] <- cv(s, p, "r")
    row[[paste0("q_", s)]] <- cv(s, p, "q")
  }
  for (s in SC) {
    ct <- cv(s, p, "Category"); at <- cv(s, p, "Attribution"); fb <- isTRUE(as.logical(cv(s, p, "FiniteB_Mark")))
    row[[paste0("Category_", s)]] <- ct
    row[[paste0("Attribution_", s)]] <- at
    row[[paste0("FiniteB_Mark_", s)]] <- fb
    row[[paste0("Inference_Cell_", s)]] <- paste0(ct, if (!is.na(at)) paste0(" [", at, "]") else "",
                                                 if (fb) " [finite-B mark]" else "")
    row[[paste0("Category_Wald_", s)]] <- cv(s, p, "Category_Wald")
  }
  row$Compute_Tier <- e$Compute_Tier
  row$Tier_Borderline <- as.logical(e$Tier_Borderline)
  row$Pipeline_Time_sec <- e$Pipeline_Time_sec
  row$Computation_Time_sec_2025def <- e$Computation_Time_sec
  row$Tier_2025def <- unname(tier25[p])
  row
}))
put("table5", t5, c(SRC_REPORT("categories", "empirical"), "results/empirical/time_records.rds"))

# =============================================================================
# 8. claims.csv (label of record = Category_Wald)
# =============================================================================

CL <- list()
# note: the reading of the rule where its wording admits another, with the other reading's verdict;
# NA elsewhere. The claim table in supp_loaders.R (not used by the current SI) prints it as a note.
claim <- function(cl, part, c25, rule, verdict, own, ev, inputs, note = NA_character_) {
  CL[[length(CL) + 1]] <<- data.frame(Claim = cl, Part = part, Claim_2025 = c25, Rule = rule, Verdict = verdict,
                                      Verdict_Own = own, Evidence = ev, Reading_Note = note,
                                      Inputs = paste(inputs, collapse = "; "))
}
V <- function(ok) if (isTRUE(ok)) "held" else "changed"
per_s <- function(f) paste(vapply(SC, function(s) paste0(s, " ", f(s)), character(1)), collapse = "; ")
IN_M <- SRC_REPORT("metrics"); IN_C <- SRC_REPORT("categories"); IN_T <- SRC_REPORT("tiers")
IN_P <- SRC_REPORT("pairs"); IN_E <- c(SRC_REPORT("empirical"), "results/empirical/time_records.rds")

# C1 HAL G-computation
c25_1 <- "HAL G-computation: near-zero bias, concentrated estimates, near-unity coverage, RelErr 106-186%, smallest RMSE"
r1a <- vapply(SC, function(s) cv(s, HG, "r"), numeric(1))
claim("C1", "C1a", c25_1, "every scenario: |Bias| <= 0.10 |Bias_crude| (r)", V(all(r1a <= 0.10)), NA,
      per_s(function(s) paste0("r=", f_(r1a[[s]], 3))), IN_C)
t1e <- function(s, m) tier_members(s, m, 1)
ok1b <- all(vapply(SC, function(s) identical(t1e(s, "empse"), HG), logical(1)))
claim("C1", "C1b", c25_1, "every scenario: HAL_GCOMP alone in EmpSE tier 1 (PD7)", V(ok1b), NA,
      per_s(function(s) paste0("tier 1 = {", paste(disp(t1e(s, "empse")), collapse = ", "), "}")), IN_T)
cw <- vapply(SC, function(s) mv(s, HG, "Cov_Wald"), numeric(1)); co <- vapply(SC, function(s) mv(s, HG, "Cov_Own"), numeric(1))
claim("C1", "C1c", c25_1, "every scenario: Cov_Wald >= 99", V(all(cw >= 99)), V(all(co >= 99)),
      per_s(function(s) sprintf("Cov_Wald %s, Cov_Own %s", f_(cw[[s]], 1), f_(co[[s]], 1))), IN_M)
re <- vapply(SC, function(s) mv(s, HG, "RelErr_ModSE_pct"), numeric(1))
claim("C1", "C1d", c25_1, "every scenario: RelErr_ModSE_pct >= 100", V(all(re >= 100)), NA,
      per_s(function(s) sprintf("RelErr %s%% (MCSE %s)", f_(re[[s]], 1), f_(mv(s, HG, "RelErr_ModSE_MCSE"), 1))), IN_M)
ok1e <- all(vapply(SC, function(s) identical(t1e(s, "rmse"), HG), logical(1)))
claim("C1", "C1e", c25_1, "every scenario: HAL_GCOMP alone in RMSE tier 1 (PD7)", V(ok1e), NA,
      per_s(function(s) paste0("tier 1 = {", paste(disp(t1e(s, "rmse")), collapse = ", "), "}")), IN_T)

# C1 with the 2025 HAL specification (GCOMP_PenalizedA_Estimate), on C, HAL_GCOMP replaced (and added)
caveat <- paste("CAVEAT: under the null-only design an estimate of exactly 0 has zero error, so passing (a) or (b)",
                "reflects shrinkage to the null truth, not accuracy; uninformative about accuracy (SA7 supports only",
                "the zero-estimate attribution).")
r2025 <- c(); alone_sub <- c(); alone_add <- c(); zero_pct <- c(); t1sub <- list()
for (s in SC) {
  E <- lapply(stats::setNames(nm = ADJ), function(p) prow(s, p, C[[s]])$Estimate)
  # sanity: the PD7 pairs of report/pairs.csv are reproduced from the saved rows
  pr0 <- rr_pairs(E, TRUTH[[s]])
  P0 <- pairs[pairs$Scenario == s, ]
  key0 <- paste(pr0$Metric, pr0$Pipeline_a, pr0$Pipeline_b); keyP <- paste(P0$Metric, P0$Pipeline_a, P0$Pipeline_b)
  if (!identical(sort(key0), sort(keyP)) || max(abs(pr0$Stat - P0$Stat[match(key0, keyP)])) > 1e-12 ||
      !identical(pr0$Differ, P0$Differ[match(key0, keyP)])) die("rr_pairs on the saved rows does not reproduce report/pairs.csv in ", s)
  hg <- prow(s, HG, C[[s]])
  e25 <- hg$GCOMP_PenalizedA_Estimate
  if (!all(is.finite(e25))) die("2025-spec G-computation estimate not finite on C in ", s)
  bc <- mv(s, CRUDE, "Bias")
  r2025[s] <- abs(mean(e25) - TRUTH[[s]]) / abs(bc)
  if (abs(r2025[s] - abs(sa7$Spec2025_Bias[sa7$Scenario == s & sa7$Estimator == "G-computation"]) / abs(bc)) > 1e-12)
    die("2025-spec bias differs from report/sa7_hal2025.csv in ", s)
  zero_pct[s] <- 100 * mean(e25 == 0)
  Es <- E; names(Es)[names(Es) == HG] <- "HAL_GCOMP_2025spec"; Es[["HAL_GCOMP_2025spec"]] <- e25
  prs <- rr_pairs(Es, TRUTH[[s]])
  tts <- rr_tiers(vapply(Es, stats::sd, numeric(1)), rr_differ_matrix(prs, "empse", names(Es)))
  t1sub[[s]] <- tts$Pipeline[tts$Tier == 1]
  alone_sub[s] <- identical(t1sub[[s]], "HAL_GCOMP_2025spec")
  Ea <- c(E, list(HAL_GCOMP_2025spec = e25))
  pra <- rr_pairs(Ea, TRUTH[[s]])
  tta <- rr_tiers(vapply(Ea, stats::sd, numeric(1)), rr_differ_matrix(pra, "empse", names(Ea)))
  alone_add[s] <- identical(tta$Pipeline[tta$Tier == 1], "HAL_GCOMP_2025spec")
}
claim("C1", "C1a_2025spec", c25_1, "every scenario: |Bias_2025spec| <= 0.10 |Bias_crude| (r), on C", V(all(r2025 <= 0.10)), NA,
      paste(per_s(function(s) sprintf("r=%s (exact zeros %s%%)", f_(r2025[[s]], 3), f_(zero_pct[[s]], 1))), caveat, sep = ". "),
      c("results/combined/hal_{higher,lowerExp,lowerOut}.rds", SRC_REPORT("sa7_hal2025", "metrics")))
claim("C1", "C1b_2025spec", c25_1,
      "every scenario: the 2025-spec G-computation alone in EmpSE tier 1 (PD7), substituted for HAL_GCOMP among the 10 adjusted pipelines",
      V(all(alone_sub)), NA,
      paste(per_s(function(s) paste0("tier 1 = {", paste(disp(t1sub[[s]]), collapse = ", "), "}")),
            sprintf("same verdict with the 2025 spec added as an 11th pipeline: %s", V(all(alone_add))), caveat, sep = ". "),
      c("results/combined/{lasso,cclasso,oal,glider,hal}_{higher,lowerExp,lowerOut}.rds", IN_P),
      note = paste0("reading used, the submitted HAL-Gcomp specification replaces the revised one among the 10 adjusted ",
                    "pipelines: ", V(all(alone_sub)), "; other reading, it is added as an 11th pipeline: ", V(all(alone_add)), "."))

# C2
three <- c(OAL, GLI, HT)
okA <- all(vapply(three, cal_all, logical(1), col = "Category_Wald"))
others <- setdiff(ADJ, three)
okB <- all(!vapply(others, cal_all, logical(1), col = "Category_Wald"))
okAo <- all(vapply(three, cal_all, logical(1), col = "Category")); okBo <- all(!vapply(others, cal_all, logical(1), col = "Category"))
claim("C2", "C2", "OAL-IPTW, GLiDeR and HAL-TMLE best calibrated",
      "all three Calibrated (Wald) in every scenario; every other adjusted pipeline not Calibrated in at least one",
      V(okA && okB), V(okAo && okBo),
      paste0(paste(vapply(three, function(p) paste0(disp(p), ": ", per_s(function(s) cv(s, p, "Category_Wald"))), ""), collapse = " | "),
             " | other pipelines Calibrated (Wald) in every scenario: {",
             paste(disp(others[vapply(others, cal_all, logical(1), col = "Category_Wald")]), collapse = ", "), "}"), IN_C)

# C3
P3 <- c(T_DEV, T_MSE, COLLAB, CV)
c3 <- function(col, mc) {
  ev <- c(); ok <- TRUE
  for (p in P3) for (s in c("lowerExp", "lowerOut")) {
    x <- mv(s, p, col); m <- mv(s, p, mc); pass <- x >= 90 && x < 95 - 2 * m
    ok <- ok && pass
    ev <- c(ev, sprintf("%s %s %s (bound %s)%s", disp(p), s, f_(x, 1), f_(95 - 2 * m, 2), if (pass) "" else " FAIL"))
  }
  list(ok = ok, ev = paste(ev, collapse = "; "))
}
c3w <- c3("Cov_Wald", "Cov_Wald_MCSE"); c3o <- c3("Cov_Own", "Cov_Own_MCSE")
claim("C3", "C3", "LASSO-based TMLE pipelines under-cover modestly (91-93%) in the rare scenarios",
      "each of Screen-TMLE x2, Collab- and CV-LASSO-TMLE, in lowerExp and lowerOut: 90 <= Cov_Wald < 95 - 2 MCSE",
      V(c3w$ok), V(c3o$ok), c3w$ev, IN_M)

# C4
c4 <- function(covcol, mccol) {
  s <- "lowerExp"; ev <- c(); ok <- TRUE
  for (L in c(I_DEV, I_MSE)) {
    for (q in setdiff(ADJ, c(I_DEV, I_MSE))) for (mt in c("abs_bias", "empse")) {
      if (!higherP(s, mt, L, q)) { ok <- FALSE; ev <- c(ev, paste0("not above: ", pdesc(s, mt, L, q))) }
    }
    cw <- mv(s, L, covcol); m <- mv(s, L, mccol)
    if (!(cw > 95 + 2 * m)) { ok <- FALSE; ev <- c(ev, sprintf("%s %s %s not > %s", disp(L), covcol, f_(cw, 1), f_(95 + 2 * m, 2))) }
    else ev <- c(ev, sprintf("%s %s %s > %s", disp(L), covcol, f_(cw, 1), f_(95 + 2 * m, 2)))
    Tl <- if (L == I_DEV) T_DEV else T_MSE
    for (mt in c("abs_bias", "empse")) {
      if (!lowerP(s, mt, Tl, L)) { ok <- FALSE; ev <- c(ev, paste0("TMLE not lower: ", pdesc(s, mt, Tl, L))) }
      else ev <- c(ev, paste0("TMLE lower: ", pdesc(s, mt, Tl, L)))
    }
  }
  list(ok = ok, ev = paste(ev, collapse = "; "))
}
c4w <- c4("Cov_Wald", "Cov_Wald_MCSE"); c4o <- c4("Cov_Own", "Cov_Own_MCSE")
claim("C4", "C4", "Rare exposure: LASSO-IPTW largest bias and EmpSE, over-covers; TMLE removed both",
      "lowerExp: each Screen-IPTW row differs from and exceeds every adjusted pipeline other than the two Screen-IPTW rows on |Bias| and EmpSE (PD7); Cov_Wald > 95 + 2 MCSE; same-loss Screen-TMLE lower on both",
      V(c4w$ok), V(c4o$ok), c4w$ev, c(IN_P, IN_M))

# C5
ea <- emp[emp$Role == "adjusted", ]
r3 <- round(ea$Estimate, 3)
in5 <- r3 >= 0.070 - 1e-12 & r3 <= 0.085 + 1e-12
claim("C5", "C5", "Empirical: methods agreed, RD about 0.07-0.085",
      "every adjusted empirical estimate, rounded to 3 decimals, in [0.070, 0.085]", V(all(in5)), NA,
      paste0(paste(sprintf("%s %s", disp(ea$Pipeline), f_(r3, 3)), collapse = "; "),
             if (any(!in5)) paste0(" | outside: ", paste(disp(ea$Pipeline[!in5]), collapse = ", ")) else ""), SRC_REPORT("empirical"))

# C6
ct_adj <- comp25[ADJ]
claim("C6", "C6", "Runtime under 1 s to over 16 h, single core",
      "adjusted pipelines, Computation_Time_sec (2025 definition): minimum < 1 s and maximum > 16 h",
      V(min(ct_adj) < 1 && max(ct_adj) > 16 * 3600), NA,
      sprintf("min %s s (%s); max %s s = %s h (%s); Pipeline_Time_sec range %s s to %s h",
              f_(min(ct_adj), 3), disp(names(ct_adj)[which.min(ct_adj)]), f_(max(ct_adj), 1), f_(max(ct_adj) / 3600, 2),
              disp(names(ct_adj)[which.max(ct_adj)]), f_(min(pipet[ADJ]), 3), f_(max(pipet[ADJ]) / 3600, 2)), IN_E)

# C7
c7 <- function(col) {
  ca <- vapply(ADJ, cal_all, logical(1), col = col)
  fast_cal <- ADJ[ca & tier25[ADJ] == "fast"]; slow_cal <- ADJ[ca & tier25[ADJ] == "slow"]
  list(ok = !length(fast_cal) && length(slow_cal) > 0,
       ev = sprintf("Calibrated in every scenario: {%s}; fast-tier among them: {%s}; slow-tier among them: {%s}; tiers (2025 def): %s",
                    paste(disp(ADJ[ca]), collapse = ", "), paste(disp(fast_cal), collapse = ", "),
                    paste(disp(slow_cal), collapse = ", "),
                    paste(sprintf("%s %s", disp(ADJ), tier25[ADJ]), collapse = ", ")))
}
c7w <- c7("Category_Wald"); c7o <- c7("Category")
claim("C7", "C7", "Best-calibrated methods were the slowest",
      "no fast-tier adjusted pipeline Calibrated in every scenario; at least one slow-tier pipeline is (tiers from Computation_Time_sec)",
      V(c7w$ok), V(c7o$ok), c7w$ev, c(IN_C, IN_E))

# C8
nnc <- function(s, col) sum(!vapply(ADJ, function(p) calib(s, p, col), logical(1)))
c8a <- function(col) {
  n <- vapply(SC, nnc, numeric(1), col = col)
  list(ok = n[["lowerExp"]] > n[["higher"]] && n[["lowerExp"]] >= n[["lowerOut"]],
       ev = paste0("not Calibrated (", col, "): ", per_s(function(s) n[[s]])))
}
a8w <- c8a("Category_Wald"); a8o <- c8a("Category")
claim("C8", "C8a", "Rare exposure showed the largest gaps",
      "adjusted pipelines not Calibrated: more in lowerExp than higher, and at least as many as in lowerOut",
      V(a8w$ok), V(a8o$ok), paste(a8w$ev, "|", a8o$ev), IN_C)
lt <- max(tiers$Tier[tiers$Scenario == "lowerExp" & tiers$Metric == "empse"])
lm8 <- tier_members("lowerExp", "empse", lt)
claim("C8", "C8b", "Weighting pipelines destabilized under rare exposure",
      "at least one IPTW pipeline (Screen-IPTW x2, OAL-IPTW) in the last lowerExp EmpSE tier",
      V(any(IPTW3 %in% lm8)), NA, sprintf("last EmpSE tier (%d) = {%s}", lt, paste(disp(lm8), collapse = ", ")), IN_T)

# C9
c9 <- function(both = TRUE) {
  ok <- TRUE; ev <- c(); worse <- c()
  for (lp in list(c(T_DEV, I_DEV), c(T_MSE, I_MSE))) {
    Tl <- lp[1]; Il <- lp[2]
    nw <- vapply(SC, function(s) c(notworse(s, "abs_bias", Tl, Il), notworse(s, "empse", Tl, Il)), logical(2))
    nw_ok <- if (both) all(nw) else all(apply(nw, 2, any))
    lb <- any(vapply(SC, function(s) lowerP(s, "abs_bias", Tl, Il), logical(1)))
    le <- any(vapply(SC, function(s) lowerP(s, "empse", Tl, Il), logical(1)))
    ok <- ok && nw_ok && lb && le
    # loss-scenario cells where Screen-TMLE is worse (differs beyond 2 MCSE and is higher)
    worse <- c(worse, paste(c("|Bias|", "EmpSE")[row(nw)[!nw]], "at",
                            c(higher = "higher prevalence", lowerExp = "lower exposure prevalence",
                              lowerOut = "lower outcome prevalence")[SC[col(nw)[!nw]]]))
    ev <- c(ev, paste(vapply(SC, function(s) paste0(s, ": ", pdesc(s, "abs_bias", Tl, Il), ", ", pdesc(s, "empse", Tl, Il)), ""), collapse = "; "))
  }
  list(ok = ok, ev = paste(ev, collapse = " | "), worse = worse)
}
c9a <- c9(TRUE); c9b <- c9(FALSE)
c9_worse <- table(factor(c9a$worse, levels = unique(c9a$worse)))
claim("C9", "C9", "TMLE instead of IPTW consistently improved bias and precision",
      "both losses, every scenario: Screen-TMLE not worse than Screen-IPTW on |Bias| or EmpSE (PD7), and lower on each in at least one scenario",
      V(c9a$ok), NA,
      paste0(c9a$ev, " | reading 'not worse on at least one of |Bias|, EmpSE': ", V(c9b$ok)), IN_P,
      note = paste0("reading used, not worse on |Bias| and not worse on EmpSE (the submitted claim names both bias and ",
                    "precision): ", V(c9a$ok),
                    if (length(c9_worse)) paste0(", because Screen-TMLE was worse than Screen-IPTW on ",
                                                 paste(paste(names(c9_worse), ifelse(as.integer(c9_worse) == 2,
                                                                                     "with both CV criteria",
                                                                                     "with one CV criterion")),
                                                       collapse = " and on ")) else "",
                    "; other reading, not worse on at least one of the two: ", V(c9b$ok), "."))

# C10
c10 <- function(col) {
  sc_ok <- vapply(SC, function(s) {
    all(vapply(c(OAL, GLI), function(x) lowerP(s, "abs_bias", x, I_DEV) && lowerP(s, "abs_bias", x, I_MSE) && calib(s, x, col), logical(1))) &&
      !calib(s, I_DEV, col) && !calib(s, I_MSE, col)
  }, logical(1))
  list(ok = sum(sc_ok) >= 2, ev = paste0("scenarios meeting the rule: ", sum(sc_ok), " {", paste(SC[sc_ok], collapse = ", "), "}; ",
                                         per_s(function(s) paste(pdesc(s, "abs_bias", OAL, I_DEV), pdesc(s, "abs_bias", GLI, I_DEV), sep = ", "))))
}
c10w <- c10("Category_Wald"); c10o <- c10("Category")
claim("C10", "C10", "Targeted selection (OAL, GLiDeR) beat LASSO-IPTW on calibration and residual bias",
      "in 2+ scenarios: OAL-IPTW and GLiDeR-AIPW each lower |Bias| than both Screen-IPTW rows (PD7) and Calibrated; neither Screen-IPTW Calibrated",
      V(c10w$ok), V(c10o$ok), c10w$ev, c(IN_P, IN_C))

# C11
dom <- function(s, p, col) all(vapply(c("abs_bias", "empse", "rmse"), function(m) tier_of(s, m, p) == 1, logical(1))) && calib(s, p, col)
c11 <- function(col) {
  per <- vapply(SC, function(s) paste(disp(ADJ[vapply(ADJ, function(p) dom(s, p, col), logical(1))]), collapse = ","), "")
  all_s <- ADJ[vapply(ADJ, function(p) all(vapply(SC, function(s) dom(s, p, col), logical(1))), logical(1))]
  list(ok_i = !length(all_s), ok_ii = all(per == ""),
       ev = paste0("pipelines in tier 1 for |Bias|, EmpSE and RMSE and Calibrated: ", per_s(function(s) paste0("{", per[[s]], "}"))))
}
c11w <- c11("Category_Wald"); c11o <- c11("Category")
claim("C11", "C11", "No single method dominated every metric",
      "no adjusted pipeline in tier 1 for |Bias|, EmpSE and RMSE and Calibrated, in every scenario",
      V(c11w$ok_i), V(c11o$ok_i),
      paste0(c11w$ev, "; tier-1 sets: ", per_s(function(s) paste0("|Bias| {", paste(disp(tier_members(s, "abs_bias", 1)), collapse = ", "),
                                                                  "} EmpSE {", paste(disp(tier_members(s, "empse", 1)), collapse = ", "),
                                                                  "} RMSE {", paste(disp(tier_members(s, "rmse", 1)), collapse = ", "), "}")),
             "; stricter reading (in each scenario no pipeline dominates): ", V(c11w$ok_ii)), c(IN_T, IN_C),
      note = paste0("reading used, no pipeline meets the condition in all three scenarios: ", V(c11w$ok_i),
                    "; stricter reading, no pipeline meets it in any scenario: ", V(c11w$ok_ii), "."))

# C12
c25_12 <- "Table 5 and recommendations"
c12a <- function(col) all(vapply(c(OAL, GLI), function(p) all(vapply(SC, function(s) cv(s, p, "Point_Accuracy") == "A" && calib(s, p, col), logical(1))), logical(1)))
claim("C12", "C12a", paste(c25_12, "(a): OAL-IPTW, GLiDeR with compute"),
      "OAL-IPTW and GLiDeR-AIPW point accuracy A and Calibrated, every scenario", V(c12a("Category_Wald")), V(c12a("Category")),
      paste(vapply(c(OAL, GLI), function(p) paste0(disp(p), ": ", per_s(function(s) paste0(cv(s, p, "Point_Accuracy"), "/", cv(s, p, "Category_Wald")))), ""), collapse = " | "),
      IN_C)
c12b <- function(col) {
  ca <- ADJ[vapply(ADJ, cal_all, logical(1), col = col)]
  ord <- c(fast = 1, moderate = 2, slow = 3)
  ok <- HT %in% ca && ord[tier25[HT]] == min(ord[tier25[ca]])
  list(ok = ok, ev = sprintf("HAL-TMLE: %s; tier (2025 def) %s; Calibrated in every scenario: {%s}",
                             per_s(function(s) cv(s, HT, col)), tier25[HT], paste(disp(ca), collapse = ", ")))
}
b12w <- c12b("Category_Wald"); b12o <- c12b("Category")
claim("C12", "C12b", paste(c25_12, "(b): HAL-TMLE per unit compute"),
      "HAL-TMLE Calibrated in every scenario and in the fastest tier among pipelines Calibrated in every scenario",
      V(b12w$ok), V(b12o$ok), b12w$ev, c(IN_C, IN_E))
P12c <- c(CV, T_DEV, T_MSE)
c12c <- function(covcol) {
  ok <- all(vapply(P12c, function(p) tier25[p] == "fast" &&
                     all(vapply(SC, function(s) cv(s, p, "Point_Accuracy") %in% c("A", "B") && mv(s, p, covcol) >= 90, logical(1))), logical(1)))
  ev <- paste(vapply(P12c, function(p) sprintf("%s tier %s (%s s); %s", disp(p), tier25[p], f_(comp25[p], 3),
                                               per_s(function(s) paste0(cv(s, p, "Point_Accuracy"), ", ", covcol, " ", f_(mv(s, p, covcol), 1)))), ""),
              collapse = " | ")
  list(ok = ok, ev = ev)
}
c12cw <- c12c("Cov_Wald"); c12co <- c12c("Cov_Own")
claim("C12", "C12c", paste(c25_12, "(c): Standard TMLE, LASSO-TMLE as fast defaults"),
      "CV-LASSO-TMLE and Screen-TMLE x2: fast tier, point accuracy A or B and Cov_Wald >= 90, every scenario",
      V(c12cw$ok), V(c12co$ok), c12cw$ev, c(IN_C, IN_M, IN_E))
c12d <- function(col) {
  a <- all(vapply(c(I_DEV, I_MSE), function(p) cv("lowerExp", p, "Point_Accuracy") == "C", logical(1)))
  b <- !any(vapply(SC, function(s) calib(s, HG, col), logical(1)))
  list(ok = a && b, ev = sprintf("Screen-IPTW lowerExp point accuracy %s/%s; HAL-Gcomp %s",
                                 cv("lowerExp", I_DEV, "Point_Accuracy"), cv("lowerExp", I_MSE, "Point_Accuracy"),
                                 per_s(function(s) cv(s, HG, col))))
}
d12w <- c12d("Category_Wald"); d12o <- c12d("Category")
claim("C12", "C12d", paste(c25_12, "(d): LASSO-IPTW, HAL G-computation not recommended"),
      "both Screen-IPTW rows point accuracy C in lowerExp, and HAL-Gcomp Calibrated in no scenario",
      V(d12w$ok), V(d12o$ok), d12w$ev, IN_C)

# C13
claim("C13", "C13", "Contribution statements; advice to weigh metrics against compute", "not testable by the simulation",
      "not testable", NA, "rhetorical/contribution statements", character(0))

# C14
ok14a <- all(vapply(SC, function(s) notworse(s, "abs_bias", HT, HG), logical(1)))
claim("C14", "C14a", "Adding TMLE to HAL preserved low bias", "every scenario: HAL-TMLE not different from, or lower than, HAL-Gcomp on |Bias| (PD7)",
      V(ok14a), NA, per_s(function(s) pdesc(s, "abs_bias", HT, HG)), IN_P)
c14b <- function(col) {
  nc <- SC[!vapply(SC, function(s) calib(s, HG, col), logical(1))]
  ok <- length(nc) > 0 && all(vapply(nc, function(s) calib(s, HT, col), logical(1)))
  list(ok = ok, ev = paste0("HAL-Gcomp: ", per_s(function(s) cv(s, HG, col)), " | HAL-TMLE: ", per_s(function(s) cv(s, HT, col))))
}
b14w <- c14b("Category_Wald"); b14o <- c14b("Category")
claim("C14", "C14b", "Adding TMLE to HAL improved coverage and relative error",
      "HAL-Gcomp not Calibrated in at least one scenario, and HAL-TMLE Calibrated in every scenario where HAL-Gcomp is not",
      V(b14w$ok), V(b14o$ok), b14w$ev, IN_C)

# C15
c15 <- function(col) {
  ok <- TRUE; ev <- c()
  for (s in SC) for (pp in list(c(I_DEV, I_MSE), c(T_DEV, T_MSE))) {
    nd <- !vapply(c("abs_bias", "empse", "rmse"), function(m) pair_get(s, m, pp[1], pp[2])$differ, logical(1))
    sc <- identical(cv(s, pp[1], col), cv(s, pp[2], col))
    ok <- ok && all(nd) && sc
    ev <- c(ev, sprintf("%s %s vs %s: %s; %s", s, disp(pp[1]), disp(pp[2]),
                        if (all(nd)) "no PD7 difference" else paste("differ on", paste(c("|Bias|", "EmpSE", "RMSE")[!nd], collapse = ",")),
                        if (sc) paste("same category", cv(s, pp[1], col)) else paste("categories", cv(s, pp[1], col), "/", cv(s, pp[2], col))))
  }
  list(ok = ok, ev = paste(ev, collapse = "; "))
}
c15w <- c15("Category_Wald"); c15o <- c15("Category")
claim("C15", "C15", "The LASSO loss (deviance vs MSE) had negligible impact",
      "every scenario: dev and MSE rows of Screen-IPTW, and of Screen-TMLE, not different (PD7) on |Bias|, EmpSE, RMSE and in the same PD6 category",
      V(c15w$ok), V(c15o$ok), c15w$ev, c(IN_P, IN_C))

# C16
c16 <- function(col) {
  bad <- c()
  for (s in SC) {
    for (m in c("abs_bias", "empse", "rmse")) if (lowerP(s, m, COLLAB, CV)) bad <- c(bad, paste0(s, " lower ", pdesc(s, m, COLLAB, CV)))
    if (calib(s, COLLAB, col) && !calib(s, CV, col)) bad <- c(bad, sprintf("%s Collab Calibrated, CV %s", s, cv(s, CV, col)))
  }
  list(ok = !length(bad), ev = if (length(bad)) paste(bad, collapse = "; ") else "no scenario where Collab-LASSO-TMLE is lower or Calibrated where CV-LASSO-TMLE is not")
}
c16w <- c16("Category_Wald"); c16o <- c16("Category")
claim("C16", "C16", "C-TMLE gave no meaningful gain over Standard TMLE",
      "in no scenario is Collab-LASSO-TMLE lower than CV-LASSO-TMLE on |Bias|, EmpSE or RMSE (PD7), or Calibrated where CV-LASSO-TMLE is not",
      V(c16w$ok), V(c16o$ok), c16w$ev, c(IN_P, IN_C))

# C17
c17 <- function(col, mc) {
  cases <- c(); ok <- TRUE
  for (p in P3) for (s in c("lowerExp", "lowerOut")) {
    x <- mv(s, p, col); m <- mv(s, p, mc)
    if (x < 95 - 2 * m) {
      e <- mv(s, p, "RelErr_ModSE_pct"); em <- mv(s, p, "RelErr_ModSE_MCSE"); pass <- e < -2 * em
      ok <- ok && pass
      cases <- c(cases, sprintf("%s %s: cov %s, RelErr %s%% (2 MCSE %s)%s", disp(p), s, f_(x, 1), f_(e, 1), f_(2 * em, 1), if (pass) "" else " FAIL"))
    }
  }
  list(verdict = if (!length(cases)) "not testable" else V(ok), ev = if (length(cases)) paste(cases, collapse = "; ") else "no case")
}
c17w <- c17("Cov_Wald", "Cov_Wald_MCSE"); c17o <- c17("Cov_Own", "Cov_Own_MCSE")
claim("C17", "C17", "Under-coverage of the LASSO-based TMLE pipelines comes with negative relative error",
      "each C3 pipeline, lowerExp and lowerOut, where Cov_Wald < 95 - 2 MCSE: RelErr_ModSE_pct < -2 MCSE; not testable if no case",
      c17w$verdict, c17o$verdict, c17w$ev, IN_M)

# C18
c18 <- function(col) all(vapply(c(OAL, GLI), function(p) all(vapply(SC, function(s) cv(s, p, "Point_Accuracy") %in% c("A", "B") && calib(s, p, col), logical(1))), logical(1)))
claim("C18", "C18", "OAL-IPTW and GLiDeR stable across scenarios, coverage close to 95%",
      "every scenario: OAL-IPTW and GLiDeR-AIPW each point accuracy A or B and Calibrated", V(c18("Category_Wald")), V(c18("Category")),
      paste(vapply(c(OAL, GLI), function(p) paste0(disp(p), ": ", per_s(function(s) paste0(cv(s, p, "Point_Accuracy"), "/", cv(s, p, "Category_Wald")))), ""), collapse = " | "),
      IN_C)

# C19
ps_v <- function(s, model, col) psd[psd$Scenario == s & psd$PS_model == model, col]
ok19 <- all(vapply(SC, function(s) {
  mw_ok <- max(ps_v(s, "oal", "median_max_weight"), ps_v(s, "glider", "median_max_weight")) <=
    min(ps_v(s, "lasso_deviance", "median_max_weight"), ps_v(s, "lasso_mse", "median_max_weight"))
  ess_ok <- min(ps_v(s, "oal", "median_min_ess"), ps_v(s, "glider", "median_min_ess")) >=
    max(ps_v(s, "lasso_deviance", "median_min_ess"), ps_v(s, "lasso_mse", "median_min_ess"))
  mw_ok && ess_ok
}, logical(1)))
claim("C19", "C19", "OAL and GLiDeR stability reflects selection rather than truncation",
      paste("every scenario (common set, descriptive): median max_weight of the untruncated OAL and GLiDeR PS <= that of",
            "both truncated Screen PS models, and their median min(ESS treated, ESS control) >= that of both; share at the bound reported"),
      V(ok19), NA,
      per_s(function(s) sprintf("max weight OAL %s, GLiDeR %s vs Screen %s/%s; min ESS OAL %s, GLiDeR %s vs Screen %s/%s; Screen share at bound %s%%/%s%%",
                                f_(ps_v(s, "oal", "median_max_weight"), 1), f_(ps_v(s, "glider", "median_max_weight"), 1),
                                f_(ps_v(s, "lasso_deviance", "median_max_weight"), 1), f_(ps_v(s, "lasso_mse", "median_max_weight"), 1),
                                f_(ps_v(s, "oal", "median_min_ess"), 0), f_(ps_v(s, "glider", "median_min_ess"), 0),
                                f_(ps_v(s, "lasso_deviance", "median_min_ess"), 0), f_(ps_v(s, "lasso_mse", "median_min_ess"), 0),
                                f_(100 * (ps_v(s, "lasso_deviance", "mean_frac_at_lower") + ps_v(s, "lasso_deviance", "mean_frac_at_upper")), 3),
                                f_(100 * (ps_v(s, "lasso_mse", "mean_frac_at_lower") + ps_v(s, "lasso_mse", "mean_frac_at_upper")), 3))),
      SRC_REPORT("psdiag_summary"))

# C20
claim("C20", "C20", "Exposure model correctly specified, so the true PS lies in the fitted parametric class",
      "changed by design: no working model is correctly specified", "changed by design", NA,
      "design fact (bias floor, documented in arc_rerun/R/dgp.R); the passage is replaced, not tested", character(0))

claims <- do.call(rbind, CL)
put("claims", claims, c(SRC_REPORT("metrics", "categories", "tiers", "pairs", "psdiag_summary", "empirical", "sa7_hal2025"),
                        "results/empirical/time_records.rds", "results/combined/*_{higher,lowerExp,lowerOut}.rds (C1 2025 spec; pairs check)"))

# =============================================================================
# 9. what_this_adds.csv: FILL RULES and VERDICT RULES
# =============================================================================

W <- list()
wa <- function(item, s, contrast, verdict, ev, rule, inputs) {
  W[[length(W) + 1]] <<- data.frame(Item = item, Scenario = s, Contrast = contrast, Verdict = verdict, Evidence = ev,
                                    Rule = rule, Inputs = paste(inputs, collapse = "; "))
}
# Confirms 1
for (s in SC) {
  cons <- lowerP(s, "abs_bias", COLLAB, CV) && higherP(s, "empse", COLLAB, CV)
  ncons <- higherP(s, "abs_bias", COLLAB, CV) || lowerP(s, "empse", COLLAB, CV)
  wa("Confirms 1", s, "Collab-LASSO-TMLE vs CV-LASSO-TMLE",
     if (cons) "consistent" else if (ncons) "not consistent" else "no detectable difference",
     paste(pdesc(s, "abs_bias", COLLAB, CV), pdesc(s, "empse", COLLAB, CV), sep = "; "),
     "consistent: Collab lower |Bias| and higher EmpSE, each beyond 2 paired MCSEs; not consistent: either beyond 2 MCSEs in the opposite direction; else no detectable difference",
     IN_P)
}
# Confirms 2 (between-scenario: within-scenario facts only, no overall verdict)
for (lp in list(c(I_DEV, T_DEV, "dev"), c(I_MSE, T_MSE, "MSE"))) {
  pen <- c()
  for (s in c("lowerExp", "higher")) {
    hb <- higherP(s, "abs_bias", lp[1], lp[2]); he <- higherP(s, "empse", lp[1], lp[2])
    pen[s] <- hb || he
    wa("Confirms 2", s, sprintf("Screen-IPTW (%s) vs Screen-TMLE (%s), same PS", lp[3], lp[3]),
       sprintf("within-scenario: IPTW larger beyond 2 MCSE on %s", if (hb && he) "|Bias| and EmpSE" else if (hb) "|Bias| only" else if (he) "EmpSE only" else "neither"),
       paste(pdesc(s, "abs_bias", lp[1], lp[2]), pdesc(s, "empse", lp[1], lp[2]), sep = "; "),
       "within-scenario PD7 fact (the slot's verdict compares scenarios: see the summary row)", IN_P)
  }
  lit <- if (pen[["lowerExp"]] && !pen[["higher"]]) "consistent" else if (!pen[["lowerExp"]]) "not consistent" else "IPTW penalty not specific to lower exposure prevalence"
  wa("Confirms 2", "lowerExp vs higher", sprintf("Screen-IPTW (%s) vs Screen-TMLE (%s): summary", lp[3], lp[3]),
     "describe only (between-scenario contrast of independent replicate sets; no verdict)",
     sprintf("IPTW larger beyond 2 MCSE: lowerExp %s, higher %s. For information only, the skeleton's rule read literally would give: '%s'",
             pen[["lowerExp"]], pen[["higher"]], lit),
     "fill rule: between-scenario contrasts get no verdict unless an unpaired rule is added; the within-scenario verdicts stand", IN_P)
}
# Confirms 3
for (p in TMLE5) for (s in SC) {
  ct <- cv(s, p, "Category")
  wa("Confirms 3", s, disp(p), if (ct == "Anti-conservative") "consistent" else "not consistent",
     sprintf("PD6 %s (Cov_Own %s, MCSE %s; RelErr %s%%, MCSE %s)", ct, f_(mv(s, p, "Cov_Own"), 1), f_(mv(s, p, "Cov_Own_MCSE"), 2),
             f_(mv(s, p, "RelErr_ModSE_pct"), 1), f_(mv(s, p, "RelErr_ModSE_MCSE"), 1)),
     "consistent if PD6 Anti-conservative; not consistent if Calibrated or Conservative (comparison between designs: earlier libraries differ)",
     c(IN_C, IN_M))
}
# New 2
for (p in c(OAL, GLI, HG, HT)) for (s in SC) {
  wa("New 2", s, disp(p), "values only",
     sprintf("PCBR %s%% (MCSE %s); ABR %s%%; sign change %s; crude bias %s (MCSE %s); oracle g-comp bias %s (MCSE %s), oracle IPTW bias %s (MCSE %s)",
             f_(mv(s, p, "PCBR"), 1), f_(mv(s, p, "PCBR_MCSE"), 1), f_(mv(s, p, "ABR"), 1), mv(s, p, "Sign_Change"),
             g_(mv(s, CRUDE, "Bias"), 4), g_(mv(s, CRUDE, "Bias_MCSE"), 2),
             g_(mv(s, "Oracle g-computation", "Bias"), 2), g_(mv(s, "Oracle g-computation", "Bias_MCSE"), 2),
             g_(mv(s, "Oracle IPTW", "Bias"), 2), g_(mv(s, "Oracle IPTW", "Bias_MCSE"), 2)),
     "PCBR = 100 (1 - Bias/Bias_crude) with paired MCSE (PD4); crude and oracle rows are references (Bias with its MCSE, sd/sqrt(n); never subtracted, tiered or ranked)", IN_M)
}
# New 3: from the Table 5 cells (the slot's wording): each pipeline's worst point-accuracy category
# across scenarios (section 7, the Table 5 point-accuracy cell) and the per-scenario PD6 Category.
# The per-scenario point-accuracy reading (not a Table 5 cell) is given for information in the Evidence.
pa_w <- vapply(ADJ, function(p) worst(vapply(SC, function(s2) cv(s2, p, "Point_Accuracy"), "")), "")
if (!identical(unname(pa_w), t5$Point_Accuracy_Worst[match(ADJ, t5$Pipeline)]))
  die("New 3: worst point accuracy differs from table5.csv Point_Accuracy_Worst")
lst <- function(v) if (length(v)) paste(disp(v), collapse = ", ") else "none"
for (s in SC) {
  pa_s <- vapply(ADJ, function(p) cv(s, p, "Point_Accuracy"), "")
  ca <- vapply(ADJ, function(p) cv(s, p, "Category"), "")
  aNC <- ADJ[pa_w == "A" & ca != "Calibrated"]; cNA <- ADJ[ca == "Calibrated" & pa_w != "A"]
  aNCs <- ADJ[pa_s == "A" & ca != "Calibrated"]; cNAs <- ADJ[ca == "Calibrated" & pa_s != "A"]
  wa("New 3", s, "point accuracy A but not Calibrated; Calibrated but not A",
     sprintf("A not Calibrated: %d; Calibrated not A: %d", length(aNC), length(cNA)),
     sprintf(paste("Table 5 reading (worst point accuracy across scenarios): A not Calibrated: {%s}; Calibrated outside A: {%s}.",
                   "For information, per-scenario point accuracy (not a Table 5 cell): A not Calibrated %d {%s}; Calibrated outside A: {%s}"),
             lst(aNC), lst(cNA), length(aNCs), lst(aNCs), lst(cNAs)),
     "Table 5 cells: worst point accuracy across scenarios (section 7) and per-scenario PD6 Category (own interval)", IN_C)
}
# Extends 1 (between-scenario: describe only)
for (p in ADJ) {
  wa("Extends 1", "all", disp(p), "describe only (between-scenario)",
     per_s(function(s) sprintf("%s; tiers |Bias| %d, EmpSE %d, RMSE %d", cv(s, p, "Category"), tier_of(s, "abs_bias", p),
                               tier_of(s, "empse", p), tier_of(s, "rmse", p))),
     "per pipeline, PD6 category and PD7 tiers in each scenario", c(IN_C, IN_T))
}
# Extends 2
dirw <- function(s, m, a, b) { x <- pair_get(s, m, a, b); if (!x$differ) "n.d." else if (x$stat < 0) "first lower" else "first higher" }
for (s in SC) for (pp in list(c(I_DEV, T_DEV), c(I_MSE, T_MSE), c(HG, HT))) {
  wa("Extends 2", s, sprintf("%s vs %s", disp(pp[1]), disp(pp[2])),
     sprintf("|Bias| %s; EmpSE %s; RMSE %s", dirw(s, "abs_bias", pp[1], pp[2]), dirw(s, "empse", pp[1], pp[2]), dirw(s, "rmse", pp[1], pp[2])),
     sprintf("%s; %s; %s; PD6 %s / %s", pdesc(s, "abs_bias", pp[1], pp[2]), pdesc(s, "empse", pp[1], pp[2]), pdesc(s, "rmse", pp[1], pp[2]),
             cv(s, pp[1], "Category"), cv(s, pp[2], "Category")),
     "paired PD7 differences (beyond 2 MCSE) and PD6 categories; same PS model (Screen) or same outcome fit (HAL)", c(IN_P, IN_C))
}
# Extends 3
pt <- pipet[ADJ]
wa("Extends 3", "empirical", "runtime range and compute tiers (Pipeline_Time_sec, single core)",
   sprintf("range %s s (%s) to %s s = %s h (%s)", f_(min(pt), 1), disp(names(pt)[which.min(pt)]), f_(max(pt), 0),
           f_(max(pt) / 3600, 1), disp(names(pt)[which.max(pt)])),
   paste(vapply(c("fast", "moderate", "slow"), function(k) sprintf("%s: {%s}", k, paste(disp(ADJ[tierP[ADJ] == k]), collapse = ", ")), ""),
         collapse = "; ") |> paste0("; borderline: {", paste(disp(emp$Pipeline[emp$Role == "adjusted" & emp$Tier_Borderline %in% TRUE]), collapse = ", "), "}"),
   "section 7 tiers: fast < 60 s, moderate < 1 h, slow >= 1 h; borderline within a factor of 2", IN_E)
wtd <- do.call(rbind, W)
put("what_this_adds", wtd, c(SRC_REPORT("metrics", "categories", "tiers", "pairs", "empirical"), "results/empirical/time_records.rds"))

# =============================================================================
# 10. tableS8_realized.csv (SI Table S8, the 18 [NEW] cells)
# =============================================================================

si_file <- file.path(repo, "paper_draft", "supporting_information.Rmd")
si <- paste(readLines(use(si_file), warn = FALSE), collapse = "\n")
S8 <- c(r12 = "Candidate columns after dummy coding and the screen, median (range)",
        r13 = "Events per candidate column: exposure (smaller arm) and outcome (smaller class), median (range)",
        r17 = "Proxies passing the screen, realized median (range)",
        r18 = "Effective sample size, exposed / unexposed, median (IQR) across replicates",
        r19 = "Maximum weight, median (IQR)",
        r20 = "Share of scores at the bound 5/(sqrt(n) ln n), mean across replicates (Screen pipelines, CV-LASSO-TMLE, Collab-LASSO-TMLE; HAL-TMLE, note a)")
miss <- S8[!vapply(S8, function(x) grepl(x, si, fixed = TRUE), logical(1))]
if (length(miss)) die("SI Table S8 row label(s) not found in supporting_information.Rmd: ", paste(miss, collapse = " | "))
PSL <- c(lasso_deviance = "Screen (dev)", lasso_mse = "Screen (MSE)", standard = "CV-LASSO-TMLE",
         collaborative = "Collab-LASSO-TMLE", oal = "OAL-IPTW", glider = "GLiDeR-AIPW", hal_g = "HAL-TMLE")
PSFAM <- c(lasso_deviance = "lasso", lasso_mse = "lasso", standard = "cclasso", collaborative = "cclasso",
           oal = "oal", glider = "glider", hal_g = "hal")
SCORE <- c(lasso_deviance = "bounded (ps_trunc)", lasso_mse = "bounded (ps_trunc)", standard = "bounded (ps_trunc)",
           collaborative = "bounded (ps_trunc)", oal = "unbounded (no truncation)", glider = "unbounded (no truncation)",
           hal_g = "unbounded g1W (before the tmle() bound)")
fi <- function(x) {   # counts: no decimals when whole (a median of 1,000 values can end in .5)
  if (abs(x - round(x)) < 1e-9) formatC(x, format = "f", digits = 0, big.mark = ",") else formatC(x, format = "f", digits = 1, big.mark = ",")
}
q5 <- function(x) { q <- stats::quantile(x, c(0, .25, .5, .75, 1), names = FALSE); c(min = q[1], q1 = q[2], med = q[3], q3 = q[4], max = q[5]) }
gv <- function(v, k) if (!is.null(v) && k %in% names(v)) unname(v[[k]]) else NA_real_
s8 <- list()
s8row <- function(s, rn, model, quantity, value_text, v, v2 = NULL, extra = list()) {
  r <- data.frame(Scenario = s, Row_No = as.integer(sub("r", "", rn)), Row = S8[[rn]],
                  PS_model = model, PS_Label = if (is.na(model)) NA_character_ else if (model == "(cell)") "(combined cell)" else PSL[[model]],
                  Score_Used = if (is.na(model) || model == "(cell)") NA_character_ else SCORE[[model]],
                  Quantity = quantity, Value_Text = value_text,
                  Value_Median = gv(v, "med"), Value_Q1 = gv(v, "q1"), Value_Q3 = gv(v, "q3"), Value_Min = gv(v, "min"),
                  Value_Max = gv(v, "max"), Value_Mean = gv(v, "mean"),
                  Value2_Median = gv(v2, "med"), Value2_Q1 = gv(v2, "q1"), Value2_Q3 = gv(v2, "q3"), Value2_Min = gv(v2, "min"),
                  Value2_Max = gv(v2, "max"), n_reps = gv(v, "n"))
  for (k in names(extra)) r[[k]] <- extra[[k]]
  s8[[length(s8) + 1]] <<- r
}
for (s in SC) {
  l <- prow(s, I_DEV, C[[s]])
  ncol_ <- l$N_Investigator_Considered + l$N_Proxies_Considered
  o <- prow(s, OAL, C[[s]])
  if (!identical(as.numeric(ncol_), as.numeric(o$N_Specified_Cov_Considered + o$N_Proxies_Considered)))
    die("candidate columns differ between the lasso and OAL rows in ", s)
  v12 <- c(q5(ncol_), n = length(ncol_))
  s8row(s, "r12", NA, "investigator columns (N_Investigator_Considered) + proxies kept (N_Proxies_Considered)",
        sprintf("%s (%s-%s)", fi(v12[["med"]]), fi(v12[["min"]]), fi(v12[["max"]])), v12,
        extra = list(Investigator_Columns = paste(unique(l$N_Investigator_Considered), collapse = ",")))
  mf <- MAN[[s]][match(l$Data_ID, MAN[[s]]$rep), ]
  nA <- round(mf$n * mf$prev_A); nY <- round(mf$n * mf$prev_Y)
  if (any(abs(mf$n * mf$prev_A - nA) > 1e-6) || any(abs(mf$n * mf$prev_Y - nY) > 1e-6)) die("manifest prevalences are not integer counts in ", s)
  epvA <- pmin(nA, mf$n - nA) / ncol_; epvY <- pmin(nY, mf$n - nY) / ncol_
  vA <- c(q5(epvA), n = length(epvA)); vY <- q5(epvY)
  s8row(s, "r13", NA, "Value = exposure: min(exposed, unexposed) / candidate columns; Value2 = outcome: min(events, non-events) / candidate columns",
        sprintf("Exposure %s (%s-%s); outcome %s (%s-%s)", f_(vA[["med"]], 1), f_(vA[["min"]], 1), f_(vA[["max"]], 1),
                f_(vY[["med"]], 1), f_(vY[["min"]], 1), f_(vY[["max"]], 1)), vA, vY)
  v17 <- c(q5(l$N_Proxies_Considered), n = nrow(l))
  s8row(s, "r17", NA, "N_Proxies_Considered (proxies kept by the 20-row screen)",
        sprintf("%s (%s-%s) of 142", fi(v17[["med"]]), fi(v17[["min"]]), fi(v17[["max"]])), v17)
  cell18 <- c(); cell19 <- c(); cell20 <- c()
  heff <- rds(root, "results", "hal_effective_psdiag.rds")
  heff <- heff[heff$scenario == s & heff$Data_ID %in% C[[s]], , drop = FALSE]
  for (model in names(PSL)) {
    pd <- rds(root, "results", "combined", sprintf("%s_%s_psdiag.rds", PSFAM[[model]], s))
    x <- pd[pd$PS_model == model & pd$Data_ID %in% C[[s]], , drop = FALSE]
    rm(pd)
    if (nrow(x) != length(C[[s]])) die("psdiag ", model, " ", s, ": ", nrow(x), " rows on C")
    et <- c(q5(x$ess_treated), n = nrow(x)); ec <- q5(x$ess_control)
    if (abs(et[["med"]] - ps_v(s, model, "median_ess_treated")) > 1e-9 || abs(ec[["med"]] - ps_v(s, model, "median_ess_control")) > 1e-9)
      die("ESS medians differ from report/psdiag_summary.csv for ", model, " ", s)
    fe <- function(x) formatC(round(x), format = "d", big.mark = ",")   # ESS to whole subjects
    txt18 <- sprintf("%s %s (%s-%s) / %s (%s-%s)", PSL[[model]], fe(et[["med"]]), fe(et[["q1"]]), fe(et[["q3"]]),
                     fe(ec[["med"]]), fe(ec[["q1"]]), fe(ec[["q3"]]))
    ex18 <- list()
    if (model == "hal_g") {
      if (nrow(heff) != length(C[[s]])) die("hal_effective_psdiag.rds does not cover C in ", s)
      ex18 <- list(Eff_ESS_treated_Median = stats::median(heff$ess_treated_eff), Eff_ESS_control_Median = stats::median(heff$ess_control_eff),
                   Eff_Note = "post-bound (tmle() bound) effective values from results/hal_effective_psdiag.rds")
    }
    s8row(s, "r18", model, "Value = ESS exposed (Kish, within arm); Value2 = ESS unexposed", txt18, et, ec, ex18)
    cell18 <- c(cell18, txt18)
    mw <- c(q5(x$max_weight), n = nrow(x))
    if (abs(mw[["med"]] - ps_v(s, model, "median_max_weight")) > 1e-9) die("max weight median differs from psdiag_summary for ", model, " ", s)
    txt19 <- sprintf("%s %s (%s-%s)", PSL[[model]], f_(mw[["med"]], 1), f_(mw[["q1"]], 1), f_(mw[["q3"]], 1))
    ex19 <- if (model == "hal_g") list(Eff_MaxWeight_Median = stats::median(heff$max_weight_eff),
                                       Eff_Note = "post-bound maximum weight min(max_weight, 1/b)") else list()
    s8row(s, "r19", model, "maximum IPW weight in the replicate", txt19, mw, extra = ex19)
    cell19 <- c(cell19, txt19)
    if (model %in% c("lasso_deviance", "lasso_mse", "standard", "collaborative", "hal_g")) {
      sh <- x$frac_at_lower + x$frac_at_upper
      vs <- c(q5(100 * sh), n = nrow(x), mean = 100 * mean(sh))
      chk_sh <- 100 * (ps_v(s, model, "mean_frac_at_lower") + ps_v(s, model, "mean_frac_at_upper"))
      if (abs(vs[["mean"]] - chk_sh) > 1e-9) die("bound share differs from psdiag_summary for ", model, " ", s)
      txt20 <- sprintf("%s %s%%", PSL[[model]], f_(vs[["mean"]], 3))
      s8row(s, "r20", model, "share of subjects (%) whose score is at the bound (bounded) or outside [b, 1-b] (HAL); mean over replicates; Value_Median etc. are the replicate-level distribution",
            txt20, vs, extra = list(Pct_Reps_Any_At_Bound = 100 * mean(sh > 0)))
      cell20 <- c(cell20, txt20)
    }
  }
  s8row(s, "r18", "(cell)", "combined cell text", paste(cell18, collapse = "; "), c(min = NA, q1 = NA, med = NA, q3 = NA, max = NA))
  s8row(s, "r19", "(cell)", "combined cell text", paste(cell19, collapse = "; "), c(min = NA, q1 = NA, med = NA, q3 = NA, max = NA))
  s8row(s, "r20", "(cell)", "combined cell text", paste(cell20, collapse = "; "), c(min = NA, q1 = NA, med = NA, q3 = NA, max = NA))
}
s8 <- rr_bind(s8)
s8 <- s8[order(match(s8$Scenario, SC), s8$Row_No), , drop = FALSE]
put("tableS8_realized", s8,
    c("results/combined/{lasso,oal}_{higher,lowerExp,lowerOut}.rds", "data/sim/{higher,lowerExp,lowerOut}/manifest.rds",
      "results/combined/{lasso,cclasso,oal,glider,hal}_{higher,lowerExp,lowerOut}_psdiag.rds", "results/hal_effective_psdiag.rds",
      SRC_REPORT("psdiag_summary"), "OAL/paper_draft/supporting_information.Rmd (row labels)"))

# =============================================================================
# 11. design_extras.csv
# =============================================================================

mrange <- function(x, d) {
  f <- function(v) formatC(v, format = "f", digits = d, big.mark = ",")
  sprintf("%s (%s-%s)", f(mean(x)), f(min(x)), f(max(x)))
}
de <- do.call(rbind, lapply(SC, function(s) {
  m <- MAN[[s]]
  data.frame(Part = "a", Scenario = s, Replicates = nrow(m), n_per_replicate = paste(unique(m$n), collapse = ","),
             Target_Exposure_Prev = DGP[[s]]$scenario$exposure_prev, Target_Outcome_Prev = DGP[[s]]$scenario$outcome_prev,
             Expected_Crude_Bias = DGP[[s]]$expected$crude_bias,
             Exposure_Prev_pct_Text = mrange(100 * m$prev_A, 1), Outcome_Prev_pct_Text = mrange(100 * m$prev_Y, 1),
             Exposed_per_Dataset_Text = mrange(m$n * m$prev_A, 0), Events_per_Dataset_Text = mrange(m$n * m$prev_Y, 0),
             Exposure_Prev_Mean = mean(m$prev_A), Exposure_Prev_Min = min(m$prev_A), Exposure_Prev_Max = max(m$prev_A),
             Outcome_Prev_Mean = mean(m$prev_Y), Outcome_Prev_Min = min(m$prev_Y), Outcome_Prev_Max = max(m$prev_Y),
             Exposed_Mean = mean(m$n * m$prev_A), Exposed_Min = min(m$n * m$prev_A), Exposed_Max = max(m$n * m$prev_A),
             Events_Mean = mean(m$n * m$prev_Y), Events_Min = min(m$n * m$prev_Y), Events_Max = max(m$n * m$prev_Y),
             Crude_RD_Mean = mean(m$crude_RD),
             Note = "Table 2 realized columns, reproduced as the manuscript chunk computes them (mean (min-max) over replicates)")
}))
de_b <- de[1, , drop = FALSE]; de_b[1, ] <- NA
de_b$Part <- "b"; de_b$Scenario <- "all"
de_b$Note <- paste("NOT COMPUTED. The share of the expected crude bias carried by the proxy-burden count needs the per-row",
                   "simple.count of the anchor (the sum of the 94 selected count proxies), which data/dgp/dgp_<s>.rds does not",
                   "store: it holds the coefficients (coef_out_true['simple.count'], coef_exp_true['simple.count']) and only the",
                   "summed covariate linear predictors lp_a and lp_y, from which the count's contribution cannot be separated",
                   "(arc_rerun/R/dgp.R builds simple.count from the anchor file). Not approximated, per the rule.")
de <- rbind(de, de_b)
put("design_extras", de, c("data/sim/{higher,lowerExp,lowerOut}/manifest.rds", "data/dgp/dgp_{higher,lowerExp,lowerOut}.rds"))

# =============================================================================
# 12. empirical_extras.csv
# =============================================================================

cdf <- rds(root, "results", "empirical", "combined_df.rds")
ee <- do.call(rbind, lapply(ALL11, function(p) {
  e <- emp[emp$Pipeline == p, ]; k <- cdf[cdf$Method == p, ]
  if (nrow(k) != 1 || abs(k$Estimate - e$Estimate) > 1e-12 || abs(k$CI.Lower - e$CI.Lower) > 1e-12) die("empirical.csv differs from combined_df.rds for ", p)
  data.frame(Row_Type = "pipeline", Pipeline_Order = RR_PIPELINES$Pipeline_Order[RR_PIPELINES$Pipeline == p],
             Pipeline = p, Display_Name = disp(p), Role = e$Role, Estimate = e$Estimate, SE = e$SE, Own_Interval = e$CI_Type,
             Own_Lower = e$CI.Lower, Own_Upper = e$CI.Upper, Wald_Lower = e$Wald.Lower, Wald_Upper = e$Wald.Upper,
             Diff_From_Crude = e$Diff_From_Crude, Pct_Diff_From_Crude = e$Pct_Diff_From_Crude,
             N_Successful_Boots = e$N_Successful_Boots, Q1_Flag = e$Q1_Flag,
             Estimate_Round3 = round(e$Estimate, 3),
             In_C5_Band = if (e$Role == "adjusted") round(e$Estimate, 3) >= 0.070 - 1e-12 & round(e$Estimate, 3) <= 0.085 + 1e-12 else NA,
             Text = sprintf("%s %s (own %s to %s; Wald %s to %s)", disp(p), f_(e$Estimate, 4), f_(e$CI.Lower, 4), f_(e$CI.Upper, 4),
                            f_(e$Wald.Lower, 4), f_(e$Wald.Upper, 4)))
}))
adj_e <- ee[ee$Role == "adjusted", ]
rng_row <- function(lab, col) {
  r <- ee[1, , drop = FALSE]; r[1, ] <- NA
  r$Row_Type <- "range_adjusted"; r$Pipeline <- lab
  r$Estimate <- NA; r$Text <- sprintf("%s: %s (%s) to %s (%s)", lab, g_(min(adj_e[[col]]), 4), disp(adj_e$Pipeline[which.min(adj_e[[col]])]),
                                      g_(max(adj_e[[col]]), 4), disp(adj_e$Pipeline[which.max(adj_e[[col]])]))
  r
}
c5row <- ee[1, , drop = FALSE]; c5row[1, ] <- NA
c5row$Row_Type <- "C5_rule"; c5row$Pipeline <- "C5"
c5row$Text <- sprintf("2025 C5 rule (every adjusted estimate rounded to 3 decimals in [0.070, 0.085]): %s; outside: %s",
                      V(all(adj_e$In_C5_Band)), if (all(adj_e$In_C5_Band)) "none" else paste(sprintf("%s %s", adj_e$Display_Name[!adj_e$In_C5_Band], f_(adj_e$Estimate_Round3[!adj_e$In_C5_Band], 3)), collapse = ", "))
cr <- ee[ee$Pipeline == CRUDE, ]
crow <- ee[1, , drop = FALSE]; crow[1, ] <- NA
crow$Row_Type <- "crude_reference"; crow$Pipeline <- CRUDE
crow$Text <- sprintf("Crude RD %s, unpooled Wald 95%% CI %s to %s (own interval = Wald: %s)", f_(cr$Estimate, 4), f_(cr$Own_Lower, 4),
                     f_(cr$Own_Upper, 4), isTRUE(abs(cr$Own_Lower - cr$Wald_Lower) < 1e-12 && abs(cr$Own_Upper - cr$Wald_Upper) < 1e-12))
ee <- rbind(ee, crow, rng_row("Estimate range", "Estimate"), rng_row("Diff_From_Crude range", "Diff_From_Crude"),
            rng_row("Pct_Diff_From_Crude range", "Pct_Diff_From_Crude"), c5row)
put("empirical_extras", ee, c(SRC_REPORT("empirical"), "results/empirical/combined_df.rds"))

# =============================================================================
# write (only into <root>/report_supp/) and supp_info.txt
# =============================================================================

dir.create(out_dir, showWarnings = FALSE)
if (!dir.exists(out_dir)) die("could not create ", out_dir)
lines_out <- character(0)
for (k in names(OUT)) {
  f <- file.path(out_dir, paste0(k, ".csv"))
  utils::write.csv(OUT[[k]], f, row.names = FALSE)
  lines_out <- c(lines_out, sprintf("output=%s.csv rows=%d cols=%d md5=%s", k, nrow(OUT[[k]]), ncol(OUT[[k]]), unname(tools::md5sum(f))))
}
inp <- sort(.inp$files)
info_lines <- c(
  "supp=FINAL",
  paste0("written=", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  paste0("root=", root),
  paste0("out=", out_dir),
  paste0("script=", rel(.sr_self)),
  paste0("script_md5=", unname(tools::md5sum(.sr_self))),
  paste0("report_info_written=", info["written"]),
  paste0("R=", R.version.string),
  paste0("pairs_stat_check=max |Stat - definition|: abs_bias ", g_(stat_err[["abs_bias"]], 2), ", empse ", g_(stat_err[["empse"]], 2),
         ", rmse ", g_(stat_err[["rmse"]], 2), " (abs_bias = |Bias_a|-|Bias_b|, empse = log(EmpSE_a/EmpSE_b), rmse = MSE_a-MSE_b)"),
  paste0("common_set_sizes=", paste(sprintf("%s:%d", SC, lengths(C)), collapse = ",")),
  paste0("global_common_set=", length(G)),
  sprintf("input=%s md5=%s", vapply(inp, rel, ""), unname(tools::md5sum(inp))),
  lines_out)
writeLines(info_lines, file.path(out_dir, "supp_info.txt"))
cat("supp_report: wrote", length(OUT), "tables and supp_info.txt to", out_dir, "\n")
for (k in names(OUT)) cat(sprintf("  %-26s %4d rows\n", k, nrow(OUT[[k]])))
quit(save = "no", status = 0)
