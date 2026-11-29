# =============================================================================
# test_rmd_loaders.R -- toy-data tests of rmd_loaders.R (the manuscript/SI display helpers).
#
#   Rscript paper_draft/rerun_report/tests/test_rmd_loaders.R
#
# Synthetic tables only, written to tempdir(): it never reads the snapshot or any
# production result. It reads report_lib.R (constants only, no rr_init) and
# manuscript_pds.Rmd (the Table 1 chunk text) to check that the name map agrees with
# both. Prints a pass count; exits 1 on any failure.
# =============================================================================

local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grepl("^--file=", a)])
  here <- if (length(f)) dirname(normalizePath(f[1], winslash = "/")) else normalizePath(".", winslash = "/")
  assign("TEST_DIR", here, envir = globalenv())
})
LIB_DIR <- dirname(TEST_DIR)
source(file.path(LIB_DIR, "rmd_loaders.R"))
LIB <- new.env()
sys.source(file.path(LIB_DIR, "report_lib.R"), envir = LIB)   # definitions only

PASS <- 0L; FAILED <- character(0)
check <- function(name, expr) {
  ok <- tryCatch(isTRUE(expr), error = function(e) { cat("  error in [", name, "]: ", conditionMessage(e), "\n", sep = ""); FALSE })
  if (ok) PASS <<- PASS + 1L else { FAILED <<- c(FAILED, name); cat("FAIL:", name, "\n") }
  invisible(ok)
}
section <- function(x) cat("--", x, "\n")
TMP <- file.path(tempdir(), "rmd_loader_tests")
unlink(TMP, recursive = TRUE)
dir.create(TMP, recursive = TRUE)

# ---- toy report writer ---------------------------------------------------------------------------
# A report whose complete methods are `complete`; the other method families are incomplete
# (done = 5 of 10) and their pipelines are absent from metrics, as the layer writes them.
toy_report <- function(root, status = "INTERIM", complete = c("crude", "lasso", "cclasso"), n = 10L,
                       emp_status = "INTERIM", row_status = status) {
  out <- file.path(root, "report")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  sfx <- switch(status, FINAL = "", FINAL_RECORDED_FAILURES = "_RECORDED_FAILURES", "_INTERIM")
  scen <- names(RMD_SCENARIOS)
  fams <- c("crude", "lasso", "cclasso", "oal", "glider", "hal")
  pp <- LIB$RR_PIPELINES
  keep <- pp$Method_Family %in% complete
  rows <- list()
  for (s in scen) {
    for (i in which(keep)) rows[[length(rows) + 1]] <- data.frame(
      Status = row_status, Inputs_Complete = all(fams %in% complete), Scenario = s, Pipeline = pp$Pipeline[i],
      Method_ID = pp$Method_ID[i], Method_Family = pp$Method_Family[i], Role = pp$Role[i],
      Pipeline_Order = pp$Pipeline_Order[i], CI_Type = pp$CI_Type[i], Truth = 0, n_common = n,
      Bias = if (pp$Role[i] == "reference-crude") 0.08 else 0.001 * i, Bias_MCSE = 0.0005, EmpSE = 0.015,
      EmpSE_MCSE = 0.0003, RMSE = 0.016, RMSE_MCSE = 0.0003, Reject_Null_Wald_pct = 5, Reject_Null_Wald_MCSE = 0.7,
      R_ratio = NA, PCBR = if (pp$Role[i] == "reference-crude") NA else 100 * (1 - 0.001 * i / 0.08), PCBR_MCSE = 0.6,
      n_Q1 = if (pp$Method_Family[i] == "oal") n - 1L else n, ModSE = 0.016, RelErr_ModSE_pct = -3 + i,
      RelErr_ModSE_MCSE = 2.2, Cov_Own = 94 + i / 10, Cov_Own_MCSE = 0.7, Cov_Wald = 94, Cov_Wald_MCSE = 0.7,
      n_type6 = NA, Cov_Own_type6 = NA, Cov_Own_type6_MCSE = NA, Cov_BE_Own = 95, Cov_BE_Own_MCSE = 0.7,
      Q1_n_flagged_common = NA, Q1_n_flagged_all = NA, stringsAsFactors = FALSE)
    for (j in 1:2) rows[[length(rows) + 1]] <- data.frame(
      Status = row_status, Inputs_Complete = all(fams %in% complete), Scenario = s,
      Pipeline = LIB$RR_REFERENCE_ROWS$Pipeline[j], Method_ID = LIB$RR_REFERENCE_ROWS$Method_ID[j],
      Method_Family = "dgp", Role = "reference-oracle", Pipeline_Order = 11 + j, CI_Type = NA, Truth = 0,
      n_common = n, Bias = 1e-4, Bias_MCSE = 3e-4, EmpSE = 0.01, EmpSE_MCSE = 2e-4, RMSE = 0.01, RMSE_MCSE = 2e-4,
      stringsAsFactors = FALSE)
  }
  m <- LIB$rr_rbind(rows, unique(c(LIB$RR_COLS$metrics, "Q1_n_flagged_common")))
  utils::write.csv(m, file.path(out, paste0("metrics", sfx, ".csv")), row.names = FALSE)
  cells <- expand.grid(Method_Family = fams, Scenario = scen, stringsAsFactors = FALSE)
  cells$Status <- status; cells$Inputs_Complete <- cells$Method_Family %in% complete; cells$Level <- "cell"
  cells$Expected <- n; cells$Done <- ifelse(cells$Method_Family %in% complete, n, 5L)
  cells$Nothing_Left_To_Run <- cells$Method_Family %in% complete
  utils::write.csv(cells, file.path(out, paste0("completeness", sfx, ".csv")), row.names = FALSE)
  sp <- data.frame(Status = status, Inputs_Complete = FALSE, Scenario = scen, n_common = n, Bias_crude = 0.08,
                   Pipeline_Rmax = "a", Pipeline_Rmin = "b", S = 0.02, S_MCSE = 0.003, PCBR_min = 96, PCBR_max = 98,
                   n_adjusted = sum(keep & pp$Role == "adjusted"))
  utils::write.csv(sp, file.path(out, paste0("spread", sfx, ".csv")), row.names = FALSE)
  inc_p <- pp[!keep, ]
  if (nrow(inc_p)) {
    inc <- do.call(rbind, lapply(scen, function(s) data.frame(
      Status = status, Inputs_Complete = FALSE, Scenario = s, Pipeline = inc_p$Pipeline, Method_ID = inc_p$Method_ID,
      Method_Family = inc_p$Method_Family, Role = "adjusted", Pipeline_Order = inc_p$Pipeline_Order,
      CI_Type = inc_p$CI_Type, Truth = 0, Cell_Done = 5L, Cell_Expected = n, Cell_Missing = n - 5L,
      Cell_Nothing_Left_To_Run = FALSE, Absent = inc_p$Method_Family != "oal",
      n_own = ifelse(inc_p$Method_Family == "oal", 5L, 0L), Bias = ifelse(inc_p$Method_Family == "oal", 0.01, NA),
      Bias_MCSE = 0.002, n_own_Q1 = ifelse(inc_p$Method_Family == "oal", 5L, 0L), stringsAsFactors = FALSE)))
    utils::write.csv(inc, file.path(out, paste0("incomplete_own_set", sfx, ".csv")), row.names = FALSE)
  }
  emp <- data.frame(Status = emp_status, Inputs_Complete = TRUE, Pipeline = pp$Pipeline, Method_ID = pp$Method_ID,
                    Method_Family = pp$Method_Family, Role = pp$Role, Estimate = 0.08, SE = 0.01, CI_Type = pp$CI_Type,
                    CI.Lower = 0.06, CI.Upper = 0.10, Wald.Lower = 0.06, Wald.Upper = 0.10, N_Successful_Boots = NA,
                    Q1_Flag = NA, Computation_Time_sec = 1, Pipeline_Time_sec = c(1:10 * 30, 0.1), Resumed = FALSE,
                    cpus = 1, host = "h", Compute_Tier = "fast", Tier_Borderline = FALSE, Source = "toy",
                    stringsAsFactors = FALSE)
  esfx <- switch(emp_status, FINAL = "", PARTIAL = "_PARTIAL", "_INTERIM")
  utils::write.csv(emp, file.path(out, paste0("empirical", esfx, ".csv")), row.names = FALSE)
  writeLines(c(paste0("report=", status), "reasons=toy", paste0("empirical=", emp_status)),
             file.path(out, paste0("report_info", sfx, ".txt")))
  invisible(out)
}

# ---- 1. name map ----------------------------------------------------------------------------------
section("name map")
check("every layer pipeline label is mapped", all(c(LIB$RR_PIPELINES$Pipeline, "Oracle g-computation", "Oracle IPTW") %in% names(RMD_NAMES)))
check("adjusted order equals the layer's display order",
      identical(RMD_ADJUSTED, LIB$RR_PIPELINES$Pipeline[LIB$RR_PIPELINES$Role == "adjusted"]))
check("method families and CI types agree with the layer",
      identical(RMD_PIPES$Family[1:11], LIB$RR_PIPELINES$Method_Family) &&
        identical(RMD_PIPES$CI_Type[1:11], LIB$RR_PIPELINES$CI_Type))
check("the map includes Crude", identical(unname(RMD_NAMES["Crude (unadjusted)"]), "Crude"))
check("names are unique", !anyDuplicated(RMD_PIPES$Name))
tab1 <- local({
  x <- sub("\r$", "", readLines(file.path(LIB_DIR, "..", "manuscript_pds.Rmd"), warn = FALSE))
  s <- grep("^```[{]r tab1-methods", x); e <- s + which(grepl("^```[[:space:]]*$", x[(s + 1):length(x)]))[1]
  body <- x[s:e]
  hit <- regmatches(body, regexec("\"([^\"]+)\"[),]*[[:space:]]*#[[:space:]]*(.+?)[[:space:]]*$", body))
  hit <- Filter(length, hit)
  stats::setNames(vapply(hit, `[`, "", 2), vapply(hit, `[`, "", 3))
})
check("Table 1 rows (name # label) match the map", length(tab1) == 11 &&
        identical(unname(RMD_NAMES[names(tab1)]), unname(tab1)) && identical(names(tab1), RMD_PIPES$Pipeline[1:11]))
check("rmd_name passes unknown labels through", identical(rmd_name(c("GLiDeR", "zzz")), c("GLiDeR-AIPW", "zzz")))

# ---- 2. report discovery and status ----------------------------------------------------------------
section("report discovery")
r0 <- rmd_report(NULL)
check("NULL root: not ok, placeholder", !r0$ok && grepl("^\n\n\\*\\*\\[NEW: run build_report.R\\]\\*\\*", rmd_placeholder(r0, "Table 3")))
check("NA root: not ok", !rmd_report(NA)$ok && !rmd_report("")$ok)
check("root without report/: not ok", { d <- file.path(TMP, "empty"); dir.create(d); !rmd_report(d)$ok })
check("report/ without report_info: not ok", { d <- file.path(TMP, "noinfo"); dir.create(file.path(d, "report"), recursive = TRUE); !rmd_report(d)$ok })
check("placeholder names the command and the root folder, never the absolute path", {
  ph <- rmd_placeholder(list(ok = FALSE, why = "w", root = "/x/y"), "T")
  grepl("build_report.R <rerun_root>` (here `y`)", ph, fixed = TRUE) && !grepl("/x/y", ph, fixed = TRUE) })

ri <- file.path(TMP, "interim"); toy_report(ri)
rpt <- rmd_report(ri)
check("INTERIM report found", rpt$ok && rpt$status == "INTERIM" && rpt$suffix == "_INTERIM")
check("INTERIM tables are read from *_INTERIM files", grepl("metrics_INTERIM.csv$", attr(rmd_read(rpt, "metrics"), "file")))
check("a missing table reads as NULL", is.null(rmd_read(rpt, "tiers")))

rf <- file.path(TMP, "final"); toy_report(rf, status = "FINAL", complete = c("crude", "lasso", "cclasso", "oal", "glider", "hal"), emp_status = "FINAL")
rptf <- rmd_report(rf)
check("FINAL report found", rptf$ok && rptf$status == "FINAL" && rptf$suffix == "")
check("FINAL caption has no prefix", identical(rmd_caption("x", rmd_status(rmd_read(rptf, "metrics"))), "x"))
check("INTERIM caption has the prefix",
      identical(rmd_caption("x", rmd_status(rmd_read(rpt, "metrics"))), "INTERIM (not final; not for interpretation): x"))
check("one caption rule: the prefixes and captions equal report_lib.R's report_caption()",
      identical(RMD_INTERIM_PREFIX, LIB$RR_INTERIM_PREFIX) && identical(RMD_RF_PREFIX, LIB$RR_RF_PREFIX) &&
        identical(RMD_RF, LIB$RR_STATUS_RF) &&
        all(vapply(c("FINAL", "INTERIM", "FINAL_RECORDED_FAILURES", "PARTIAL"), function(st)
          identical(rmd_caption("x", st), LIB$report_caption("x", st)), TRUE)))

rbad <- file.path(TMP, "final_rows_interim"); toy_report(rbad, status = "FINAL", row_status = "INTERIM",
                                                         complete = c("crude", "lasso", "cclasso", "oal", "glider", "hal"))
check("FINAL report_info but INTERIM rows: table is INTERIM", rmd_status(rmd_read(rmd_report(rbad), "metrics")) == "INTERIM")

rsfx <- file.path(TMP, "suffixed_final"); toy_report(rsfx)
writeLines(c("report=FINAL", "empirical=INTERIM"), file.path(rsfx, "report", "report_info_INTERIM.txt"))
check("a suffixed report_info saying FINAL is still INTERIM", rmd_report(rsfx)$status == "INTERIM")

rstale <- file.path(TMP, "stale"); dir.create(file.path(rstale, "report"), recursive = TRUE)
writeLines("report=FINAL", file.path(rstale, "report", "report_info.txt"))
check("FINAL report_info without metrics.csv: NULL data, placeholder", is.null(rmd_table3_data(rmd_report(rstale))))

rpart <- file.path(TMP, "partial_emp"); toy_report(rpart, emp_status = "PARTIAL")
check("empirical follows its own status and file", {
  e <- rmd_empirical_data(rmd_report(rpart)); !is.null(e) && rmd_status(e) == "PARTIAL" })

# ---- 3. Table 3 data --------------------------------------------------------------------------------
section("Table 3")
d <- rmd_table3_data(rpt)
check("13 rows per scenario", nrow(d) == 39 && all(table(d$Scenario) == 13))
check("row order: adjusted (Table 1), crude, oracle", identical(d$Pipeline[1:13], RMD_PIPES$Pipeline))
check("incomplete pipelines are kept without values", {
  x <- d[!d$In_Common_Set, ]; nrow(x) == 12 && all(is.na(x$Bias)) && all(x$Cell_Done == 5) &&
    setequal(unique(x$Pipeline), c("OAL_IPTW", "GLiDeR", "HAL_GCOMP", "HAL_TMLE")) })
check("Status column is INTERIM on every row", all(d$Status == "INTERIM") && attr(d, "status") == "INTERIM")
check("Inputs_Complete is carried", all(d$Inputs_Complete %in% FALSE))
df <- rmd_table3_data(rptf)
check("FINAL data with all pipelines stays FINAL", attr(df, "status") == "FINAL" && all(df$In_Common_Set))
check("Q1-reduced n is noted", any(grepl("Coverage and relative error in model SE use fewer replicates for OAL-IPTW", rmd_table3_notes(df))))
rmiss <- file.path(TMP, "final_missing"); toy_report(rmiss, status = "FINAL", complete = c("crude", "lasso", "cclasso", "oal", "glider"))
check("a FINAL report missing a pipeline is shown as INTERIM", attr(rmd_table3_data(rmd_report(rmiss)), "status") == "INTERIM")

k <- as.character(rmd_table3(d, latex = TRUE))
check("LaTeX Table 3 caption starts with the INTERIM prefix", grepl("\\caption{INTERIM (not final; not for interpretation): ", k, fixed = TRUE))
check("LaTeX Table 3 marks incomplete rows and gives per-cell n", grepl("OAL-IPTW$^\\dagger$ [5]", k, fixed = TRUE) &&
        grepl("Replicates done per cell, of 10", k, fixed = TRUE) && grepl("OAL-IPTW 5, 5 and 5", k, fixed = TRUE))
check("reference rows are labelled", grepl("Crude (reference)", k, fixed = TRUE) && grepl("Oracle IPTW (reference)", k, fixed = TRUE))
check("spread footnote states the pipelines it covers", grepl("(MCSE 0.3; 6 of 10 adjusted methods).", k, fixed = TRUE))
check("footnotes keep their LaTeX backslashes", grepl("between 96.0\\% and 98.0\\%", k, fixed = TRUE) &&
        grepl("($\\times 10^{-3}$)", k, fixed = TRUE) && grepl("\\item $^\\dagger$ Not in the common set", k, fixed = TRUE))
check("scenario block label gives the common-set n and the pipelines in it",
      grepl("Higher prevalence (common set: n = 10; 6 of 10 adjusted methods)", k, fixed = TRUE))
check("Table 3 rows and padding are tightened locally",
      grepl("\\setlength{\\tabcolsep}{4pt}\\renewcommand{\\arraystretch}{0.9}", k, fixed = TRUE))
kf <- as.character(rmd_table3(df, latex = TRUE))
check("FINAL Table 3 has no INTERIM text", !grepl("INTERIM", kf) && !grepl("dagger", kf))
kp <- as.character(rmd_table3(d, latex = FALSE))
check("pipe Table 3 works and is plain", any(grepl("INTERIM (not final", kp, fixed = TRUE)) && !any(grepl("\\\\%", kp)))

# ---- 4. formatting ------------------------------------------------------------------------------------
section("formatting")
check("decimals follow the MCSE", rmd_dec(0.49) == 1 && rmd_dec(2.7) == 0 && rmd_dec(0.004) == 3 && rmd_dec(c(0, NA)) == 1 &&
        rmd_dec(c(0.05, 0.5), fun = min) == 2)
check("no negative zero", identical(rmd_num(c(-0.0001, 1.25, NA), 1), c("0.0", "1.2", "--")) ||
        identical(rmd_num(c(-0.0001, 1.25, NA), 1), c("0.0", "1.3", "--")))
check("est (MCSE)", identical(rmd_pm(1.234, 0.21, 1), "1.2 (0.2)") && identical(rmd_pm(1.234, NA, 1), "1.2"))
check("lists", identical(rmd_list(c("a", "b", "c")), "a, b and c") && identical(rmd_list("a"), "a"))
check("runtime format at the cuts", identical(rmd_time(c(0.015, 59.9, 60, 3599, 3600, NA)), c("0.01 s", "59.9 s", "1.0 min", "60.0 min", "1.0 h", "--")) || identical(rmd_time(c(0.015, 59.9, 60, 3599, 3600, NA)), c("0.02 s", "59.9 s", "1.0 min", "60.0 min", "1.0 h", "--")))
check("interval text names every type", { t <- rmd_interval_text(); grepl("sandwich Wald for Screen-IPTW (dev) and Screen-IPTW (MSE)", t, fixed = TRUE) &&
    grepl("unpooled Wald for Crude", t, fixed = TRUE) && !grepl("Crude", rmd_interval_text(crude = FALSE)) })

# ---- 5. figures, Table 4, SI tables -------------------------------------------------------------------
section("figures and other tables")
pdf(file.path(TMP, "plots.pdf"))
check("dot plot draws with incomplete rows", is.null(rmd_dotplot(d, "Cov_Own", "Cov_Own_MCSE", "Coverage", ref = 95)))
check("dot plot draws when FINAL", is.null(rmd_dotplot(df, "Bias", "Bias_MCSE", "Bias", ref = 0, scale = 1e3)))
e <- rmd_empirical_data(rpt)
check("Figure 1 draws", is.null(rmd_fig1(e)))
invisible(grDevices::dev.off())
check("Figure 1 and 2 captions carry the prefix", startsWith(rmd_fig1_caption(e), RMD_INTERIM_PREFIX) &&
        startsWith(rmd_fig2_caption(d), RMD_INTERIM_PREFIX) && startsWith(rmd_figS_caption(d, "bias"), RMD_INTERIM_PREFIX))
k4 <- as.character(rmd_table4(e, latex = TRUE))
check("Table 4: fastest first, crude last, INTERIM", grepl(RMD_INTERIM_PREFIX, k4, fixed = TRUE) &&
        regexpr("Screen-IPTW (dev)", k4, fixed = TRUE) < regexpr("HAL-TMLE", k4, fixed = TRUE) &&
        regexpr("HAL-TMLE", k4, fixed = TRUE) < regexpr("Crude (reference)", k4, fixed = TRUE))
check("Table 4 FINAL has no prefix", !grepl("INTERIM", as.character(rmd_table4(rmd_empirical_data(rptf), latex = TRUE))))
s2 <- as.character(rmd_tableS2(d, latex = TRUE))
check("Table S2 is INTERIM-captioned and landscape", grepl(RMD_INTERIM_PREFIX, s2, fixed = TRUE) && grepl("landscape", s2))
check("Table S2 FINAL has no INTERIM text", !grepl("INTERIM", as.character(rmd_tableS2(df, latex = TRUE))))
check("Table S2 incomplete blocks: own replicates per scenario, none for empty cells",
      grepl("OAL-IPTW [5 of 10]", s2, fixed = TRUE) && !grepl("GLiDeR-AIPW [0 of 10]", s2, fixed = TRUE) &&
        grepl("Higher prevalence -- incomplete cells, own replicates (not comparable)", s2, fixed = TRUE))
check("Table S2 oracle rows show the common n only", grepl("Oracle IPTW (reference)} & \\em{10} &", s2, fixed = TRUE))
check("Table S4 absent: NULL", is.null(rmd_tableS4(rpt, latex = TRUE)))


# ---- 6. newest verdict, recorded failures, Table S4 inside a landscape block ----------------------
section("status selection and recorded failures")
all6 <- c("crude", "lasso", "cclasso", "oal", "glider", "hal")
rs2 <- file.path(TMP, "final_then_interim")
toy_report(rs2, status = "FINAL", complete = all6, emp_status = "FINAL")
toy_report(rs2, status = "INTERIM")
stamp <- function(f, t) { x <- readLines(f); writeLines(c(x[!startsWith(x, "written_epoch=")], paste0("written_epoch=", t)), f) }
fF <- file.path(rs2, "report", "report_info.txt"); fI <- file.path(rs2, "report", "report_info_INTERIM.txt")
stamp(fF, 100); stamp(fI, 200)
check("an older FINAL beside a newer INTERIM: the INTERIM report is shown", {
  r2 <- rmd_report(rs2); m2 <- rmd_read(r2, "metrics")
  r2$status == "INTERIM" && grepl("metrics_INTERIM.csv$", attr(m2, "file")) && startsWith(rmd_caption("x", rmd_status(m2)), RMD_INTERIM_PREFIX) })
stamp(fI, 100)
check("a tie: INTERIM", rmd_report(rs2)$status == "INTERIM")
stamp(fF, 300)
check("a newer FINAL: FINAL", rmd_report(rs2)$status == "FINAL")
writeLines(c("report=INTERIM", "empirical=INTERIM"), fI)
check("an INTERIM report_info without a time stamp beside a FINAL: INTERIM", rmd_report(rs2)$status == "INTERIM")

rrf <- file.path(TMP, "recorded_failures")
toy_report(rrf, status = "FINAL_RECORDED_FAILURES", complete = all6, emp_status = "FINAL")
cf <- file.path(rrf, "report", "completeness_RECORDED_FAILURES.csv"); cc <- read.csv(cf, stringsAsFactors = FALSE)
cc$Row_Error_Reps <- 0L; cc$Error <- 0L
cc$Row_Error_Reps[cc$Method_Family == "lasso" & cc$Scenario == "higher"] <- 1L
cc$Error[cc$Method_Family == "hal" & cc$Scenario == "lowerOut"] <- 2L
write.csv(cc, cf, row.names = FALSE)
rptr <- rmd_report(rrf)
drf <- rmd_table3_data(rptr)
krf <- as.character(rmd_table3(drf, latex = TRUE))
check("FINAL_RECORDED_FAILURES: found, own caption clause, no INTERIM mark",
      rptr$status == RMD_RF && rptr$suffix == "_RECORDED_FAILURES" && rmd_status(drf) == RMD_RF &&
        grepl(paste0("\\caption{", RMD_RF_PREFIX), krf, fixed = TRUE) && !grepl("INTERIM", krf))
check("... and a note listing the failures per cell",
      grepl("Screen-IPTW/TMLE (dev, MSE), higher prevalence: 1 with a failed row", krf, fixed = TRUE) &&
        grepl("HAL-Gcomp/TMLE, lower outcome prevalence: 2 deterministic failures", krf, fixed = TRUE))
check("a suffixed _RECORDED_FAILURES report_info not saying so is ignored", {
  writeLines("report=FINAL", file.path(rrf, "report", "report_info_RECORDED_FAILURES.txt")); !rmd_report(rrf)$ok })

rs4 <- file.path(TMP, "s4"); toy_report(rs4)
ps <- data.frame(Status = "INTERIM", Inputs_Complete = FALSE, Scenario = names(RMD_SCENARIOS), Set = "common",
                 PS_model = "lasso_deviance", Pipelines = "LASSO_IPTW (deviance); LASSO_TMLE (deviance)",
                 Truncation = "bounded by ps_trunc", n = 10, n_missing = 0, median_max_weight = 20, p90_max_weight = 40,
                 max_max_weight = 100, median_min_ess = 900, median_ess_treated = 900, median_ess_control = 2500,
                 mean_frac_at_lower = 0.001, mean_frac_at_upper = 0, pct_reps_any_at_bound = 30, median_min = 0.009,
                 median_min_among_treated = 0.02, median_max_among_control = 0.9, stringsAsFactors = FALSE)
write.csv(ps, file.path(rs4, "report", "psdiag_summary_INTERIM.csv"), row.names = FALSE)
s4w <- as.character(rmd_tableS4(rmd_report(rs4), latex = TRUE))
s4n <- as.character(rmd_tableS4(rmd_report(rs4), latex = TRUE, landscape = FALSE))
check("Table S4: landscape by default; landscape = FALSE sets the padding locally without a landscape block",
      grepl("\\begin{landscape}", s4w, fixed = TRUE) && !grepl("landscape", s4n, fixed = TRUE) &&
        grepl("\\setlength{\\tabcolsep}{4pt}\\setlength{\\LTcapwidth}{\\linewidth}\\begin{longtable}", s4n, fixed = TRUE))
pdf(file.path(TMP, "plots2.pdf"))
check("dot plot takes a plotmath axis label (x 10^-3, as the captions)",
      is.null(rmd_dotplot(d, "Bias", "Bias_MCSE", xlab = expression(paste("Bias (", "" %*% 10^-3, ")")), ref = 0, scale = 1e3)))
invisible(grDevices::dev.off())

# ---- 7. PCBR above 100: a sign change, shown with the reduction in absolute bias ------------------
section("sign changes")
check("metrics columns: ABR, ABR_MCSE, Sign_Change and Sign_Change_Resolved are read for Table 3",
      all(c("ABR", "ABR_MCSE", "Sign_Change", "Sign_Change_Resolved") %in% RMD_T3_COLS) &&
        all(c("ABR", "ABR_MCSE", "Sign_Change", "Sign_Change_Resolved") %in% LIB$RR_COLS$metrics))
rsg <- file.path(TMP, "sign"); toy_report(rsg, status = "FINAL", complete = all6, emp_status = "FINAL")
mf <- file.path(rsg, "report", "metrics.csv"); mm <- read.csv(mf, stringsAsFactors = FALSE)
i1 <- mm$Scenario == "lowerExp" & mm$Pipeline == "LASSO_IPTW (deviance)"
mm$Bias[i1] <- -0.0036; mm$PCBR[i1] <- 104.5; mm$ABR[i1] <- 95.5; mm$ABR_MCSE[i1] <- 0.6; mm$Sign_Change[i1] <- TRUE
mm$Sign_Change_Resolved[i1] <- TRUE
adj_rows <- mm$Role == "adjusted" & !i1
mm$ABR[adj_rows] <- mm$PCBR[adj_rows]; mm$ABR_MCSE[adj_rows] <- 0.6; mm$Sign_Change[adj_rows] <- FALSE
mm$Sign_Change_Resolved[adj_rows] <- FALSE
write.csv(mm, mf, row.names = FALSE)
spf <- file.path(rsg, "report", "spread.csv"); spp <- read.csv(spf, stringsAsFactors = FALSE)
spp$PCBR_max[spp$Scenario == "lowerExp"] <- 104.5; write.csv(spp, spf, row.names = FALSE)
dsg <- rmd_table3_data(rmd_report(rsg))
ksg <- as.character(rmd_table3(dsg, latex = TRUE))
check("rmd_sign_change marks only the sign-change row", sum(rmd_sign_change(dsg)) == 1 &&
        dsg$Pipeline[rmd_sign_change(dsg)] == "LASSO_IPTW (deviance)" && dsg$Scenario[rmd_sign_change(dsg)] == "lowerExp")
check("Table 3 marks the value above 100 with a double dagger", grepl("104.5$^\\ddagger$", ksg, fixed = TRUE) &&
        sum(gregexpr("$^\\ddagger$", ksg, fixed = TRUE)[[1]] > 0) == 3)   # the cell, the spread sentence and the note
check("... and its note gives the reduction in absolute bias (ABR), by scenario (a resolved sign change: overcorrection)",
      grepl("\\item $^\\ddagger$ Above 100\\%, the adjusted bias has the opposite sign to the crude bias (overcorrection), not extra accuracy.", ksg, fixed = TRUE) &&
        grepl("Screen-IPTW (dev) 95.5\\% (lower exposure prevalence)", ksg, fixed = TRUE) &&
        !grepl("not removed beyond", ksg, fixed = TRUE) && !grepl("within 2 MCSE", ksg, fixed = TRUE))
check("the spread sentence marks a maximum above 100 (a spread file without the ABR range)",
      grepl("and 104.5\\%$^\\ddagger$ of the crude bias", ksg, fixed = TRUE))
check("FINAL Table 3 with a sign change stays FINAL (no INTERIM text)", rmd_status(dsg) == "FINAL" && !grepl("INTERIM", ksg))
psg <- as.character(rmd_table3(dsg, latex = FALSE))
check("pipe Table 3: the mark is ++ and the note is plain (no LaTeX left in the formulas)", any(grepl("104.5++", psg, fixed = TRUE)) &&
        any(grepl("++ Above 100%, the adjusted bias has the opposite sign to the crude bias", psg, fixed = TRUE)) &&
        any(grepl("Reduction in absolute bias, 100 (1 - |Bias|/|crude Bias|): Screen-IPTW (dev) 95.5%", psg, fixed = TRUE)) &&
        any(grepl("100 (1 - Bias/crude Bias)", psg, fixed = TRUE)) &&
        !any(grepl("ddagger|\\\\text|\\\\,", psg)))
check("rmd_plain: \\text{}, \\sqrt{}, \\ln and thin spaces become plain text",
      identical(rmd_plain("$100\\,(1 - |\\text{Bias}|/|\\text{crude Bias}|)$"), "100 (1 - |Bias|/|crude Bias|)") &&
        identical(rmd_plain("$c_n = 5/(\\sqrt{n}\\,\\ln n) = 0.0089$"), "c_n = 5/(sqrt(n) ln n) = 0.0089"))
# the PD4 sentence with the ABR range in spread.csv: the absolute-bias range, the signed range beside it
spp2 <- spp; spp2$ABR_min <- spp2$PCBR_min; spp2$ABR_max <- spp2$PCBR_max
spp2$ABR_max[spp2$Scenario == "lowerExp"] <- 99.4; spp2$n_sign_change <- as.integer(spp2$Scenario == "lowerExp")
write.csv(spp2, spf, row.names = FALSE)
ksg2 <- as.character(rmd_table3(rmd_table3_data(rmd_report(rsg)), latex = TRUE))
check("PD4 sentence with a sign change quotes the absolute-bias range and the signed range beside it",
      grepl("In the lower exposure prevalence scenario, adjusted methods reduced the absolute bias by between 96.0\\% and 99.4\\% relative to the crude bias; the signed crude bias removed ranged from 96.0\\% to 104.5\\%$^\\ddagger$, and the spread of the signed values was 2.0\\% of the crude bias (MCSE 0.3).", ksg2, fixed = TRUE) &&
        !grepl("removed between 96.0\\% and 104.5", ksg2, fixed = TRUE) &&
        grepl("In the higher prevalence scenario, adjusted methods removed between 96.0\\% and 98.0\\% of the crude bias", ksg2, fixed = TRUE))
write.csv(spp, spf, row.names = FALSE)
# a sign change whose bias is within 2 MCSE of 0: not called a sign change; consistent with near-complete removal
mm3 <- mm; i2 <- mm3$Scenario == "lowerExp" & mm3$Pipeline == "C-TMLE1 (Collaborative)"
mm3$Bias[i2] <- -0.0004; mm3$Bias_MCSE[i2] <- 0.0007; mm3$PCBR[i2] <- 100.5; mm3$ABR[i2] <- 99.5
mm3$Sign_Change[i2] <- TRUE; mm3$Sign_Change_Resolved[i2] <- FALSE
write.csv(mm3, mf, row.names = FALSE)
d3 <- rmd_table3_data(rmd_report(rsg)); n3 <- rmd_sign_note(d3, 1)
check("an unresolved sign change: marked, worded as a point estimate, the row flagged within 2 MCSE of 0",
      sum(rmd_sign_change(d3)) == 2 &&
        grepl("Above 100\\%, the point estimate of the adjusted bias has the opposite sign to the crude bias, not extra accuracy; where marked, the bias is within 2 MCSE of 0, so the sign change is not resolved and the value is consistent with near-complete removal.", n3, fixed = TRUE) &&
        grepl("Screen-IPTW (dev) 95.5\\% and Collab-LASSO-TMLE 99.5\\% (bias within 2 MCSE of 0) (lower exposure prevalence)", n3, fixed = TRUE) &&
        !grepl("(overcorrection)", n3, fixed = TRUE))
mm4 <- mm3[, setdiff(names(mm3), "Sign_Change_Resolved")]; write.csv(mm4, mf, row.names = FALSE)
check("a report without Sign_Change_Resolved: resolved from Bias and Bias_MCSE",
      identical(rmd_sign_note(rmd_table3_data(rmd_report(rsg)), 1), n3))
write.csv(mm, mf, row.names = FALSE)
s2sg <- as.character(rmd_tableS2(dsg, latex = TRUE))
check("Table S2 marks the same cell and repeats the note", grepl("104.5 (0.6)$^\\ddagger$", s2sg, fixed = TRUE) &&
        grepl("Screen-IPTW (dev) 95.5\\% (lower exposure prevalence)", s2sg, fixed = TRUE))
check("no sign change: no double dagger anywhere", !grepl("ddagger", as.character(rmd_table3(df, latex = TRUE))) &&
        !length(rmd_sign_note(df, 1)))
mm2 <- mm[, setdiff(names(mm), c("ABR", "ABR_MCSE", "Sign_Change", "Sign_Change_Resolved"))]; write.csv(mm2, mf, row.names = FALSE)
dold <- rmd_table3_data(rmd_report(rsg))
check("a report written before ABR existed: PCBR > 100 still marked, the note names the row without a value",
      sum(rmd_sign_change(dold)) == 1 && grepl("Rows: Screen-IPTW (dev) (lower exposure prevalence).", rmd_sign_note(dold, 1), fixed = TRUE))

cat(sprintf("%d passed, %d failed\n", PASS, length(FAILED)))
if (length(FAILED)) { cat("Failed:", paste(FAILED, collapse = "; "), "\n"); quit(save = "no", status = 1) }
