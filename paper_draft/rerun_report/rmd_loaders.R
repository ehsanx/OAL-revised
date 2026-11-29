# =============================================================================
# rmd_loaders.R -- display helpers for manuscript_pds.Rmd and supporting_information.Rmd.
#
# The reporting layer (report_lib.R and build_report.R) writes CSV tables
# to <rerun_root>/report/. See the repository README for the rebuild command.
#
#   Rscript rerun_report/build_report.R <rerun_root>        (from paper_draft/)
#
# This file only READS those tables and lays them out: Table 3, Figure 2, Figure 1 and
# Table 4 of the manuscript, plus SI Tables S2 and S4, SI Figure S1 and the repository plots. It computes
# no metric: every number shown comes from the layer's CSVs (formatting and the largest
# MCSE per column aside). Plain base R plus knitr/kableExtra, which both Rmds already use.
#
# * Status. The current report is the newest report_info*.txt in <report>/ (by
#   written_epoch; ties go to the more conservative status), as rr_report_status() of
#   report_lib.R decides it. A table is FINAL only when that report is report_info.txt
#   saying report=FINAL and every row's Status column says FINAL. A report accepted with
#   recorded failures (FINAL_RECORDED_FAILURES, *_RECORDED_FAILURES files) gets
#   RMD_RF_PREFIX and a note listing the failures. Anything else is read from the
#   *_INTERIM files and every caption starts with RMD_INTERIM_PREFIX. These prefixes are
#   the strings of report_lib.R's report_caption(). The empirical table follows its own
#   status (empirical= in report_info), as in the layer.
# * Missing report. When the root is unset, report/ is missing or a table is absent, a
#   chunk prints the [NEW: run build_report.R] placeholder from rmd_placeholder().
# * Names. RMD_PIPES is the single map from the result-file label (Method) to the
#   manuscript's pipeline name (Table 1),
#   Crude and the oracle reference rows included.
# * Incomplete cells. Pipelines whose cell is not complete are not in the layer's
#   common set; Table 3 and the figures show them as "not in the common set" with the
#   replicates done, never with values. Table S2 shows their own-replicate values in a
#   separate, labelled panel (biased subsets: fast replicates finish first).
# * Sign changes. A crude-bias-removed value above 100 (the bias changed sign) is marked
#   with a double dagger in Table 3 and Table S2, and a note gives that row's reduction in
#   absolute bias (ABR, read from metrics.csv), so 104% is never read as extra accuracy.
#   The note says the bias changed sign only where Sign_Change_Resolved (|Bias| > 2 MCSE);
#   otherwise the point estimate has the opposite sign but is not distinguishable from 0.
#   With a sign change, the PD4 footer sentence quotes the ABR range (the signed PCBR range
#   beside it), so it never states that more than all of the crude bias was removed.
# Tests: tests/test_rmd_loaders.R (synthetic toy tables only).
# =============================================================================

RMD_INTERIM_PREFIX <- "INTERIM (not final; not for interpretation): "
RMD_RF <- "FINAL_RECORDED_FAILURES"
RMD_RF_PREFIX <- "FINAL with recorded failures (replicates without a usable result leave the common set; see the notes): "

RMD_SCENARIOS <- c(higher = "Higher prevalence", lowerExp = "Lower exposure prevalence",
                   lowerOut = "Lower outcome prevalence")

# The single name map: result-file label -> manuscript name (Table 1 order), with the
# method job, the own interval (CI.Type) and the role of each row.
RMD_PIPES <- data.frame(
  Pipeline = c("LASSO_IPTW (deviance)", "LASSO_IPTW (mse)", "LASSO_TMLE (deviance)", "LASSO_TMLE (mse)",
               "TMLE (CV-LASSO)", "C-TMLE1 (Collaborative)", "OAL_IPTW", "GLiDeR", "HAL_GCOMP", "HAL_TMLE",
               "Crude (unadjusted)", "Oracle g-computation", "Oracle IPTW"),
  Name = c("Screen-IPTW (dev)", "Screen-IPTW (MSE)", "Screen-TMLE (dev)", "Screen-TMLE (MSE)",
           "CV-LASSO-TMLE", "Collab-LASSO-TMLE", "OAL-IPTW", "GLiDeR-AIPW", "HAL-Gcomp", "HAL-TMLE",
           "Crude", "Oracle G-computation", "Oracle IPTW"),
  Family = c("lasso", "lasso", "lasso", "lasso", "cclasso", "cclasso", "oal", "glider", "hal", "hal",
             "crude", "dgp", "dgp"),
  CI_Type = c("wald-sandwich", "wald-sandwich", "wald-ic", "wald-ic", "wald-ic", "wald-ic",
              "percentile-bootstrap", "percentile-bootstrap", "percentile-bootstrap", "wald-ic",
              "wald-unpooled", NA, NA),
  Role = c(rep("adjusted", 10), "reference-crude", "reference-oracle", "reference-oracle"),
  stringsAsFactors = FALSE)
RMD_NAMES <- stats::setNames(RMD_PIPES$Name, RMD_PIPES$Pipeline)
RMD_ADJUSTED <- RMD_PIPES$Pipeline[RMD_PIPES$Role == "adjusted"]
RMD_FAMILIES <- c(crude = "Crude", lasso = "Screen-IPTW/TMLE (dev, MSE)",
                  cclasso = "CV-/Collab-LASSO-TMLE", oal = "OAL-IPTW", glider = "GLiDeR-AIPW",
                  hal = "HAL-Gcomp/TMLE")
RMD_INTERVALS <- c("wald-sandwich" = "sandwich Wald", "wald-ic" = "influence-curve Wald",
                   "percentile-bootstrap" = "type-7 percentile bootstrap from B = 200 draws (expected content about 94\\%)",
                   "wald-unpooled" = "unpooled Wald")

rmd_name <- function(x) unname(ifelse(x %in% names(RMD_NAMES), RMD_NAMES[x], x))

# ---- reading -------------------------------------------------------------------------------------

rmd_kv <- function(f) {
  x <- readLines(f, warn = FALSE)
  x <- x[grepl("=", x, fixed = TRUE)]
  stats::setNames(sub("^[^=]*=", "", x), sub("=.*$", "", x))
}

# Locate the report under one root and decide its status. Never fails: ok = FALSE and
# why = the reason when there is nothing to read.
rmd_report <- function(root) {
  r <- list(ok = FALSE, root = NA_character_, dir = NA_character_, status = NA_character_,
            suffix = NA_character_, info = character(0), emp_status = "ABSENT", emp_suffix = NA_character_,
            why = "")
  if (is.null(root) || length(root) != 1 || is.na(root) || !nzchar(root)) {
    r$why <- "no re-run root is set (option oal.rerun_root)"
    return(r)
  }
  r$root <- as.character(root)
  r$dir <- file.path(r$root, "report")
  if (!dir.exists(r$dir)) {
    r$why <- "the re-run root has no report/ folder"
    return(r)
  }
  # candidates: report_info.txt (must say FINAL), report_info_RECORDED_FAILURES.txt (must say
  # FINAL_RECORDED_FAILURES), report_info_INTERIM.txt / _FALLBACK.txt (never FINAL, whatever they
  # say). The newest written_epoch (else written=) wins; ties and missing stamps go to the more
  # conservative status, so an older FINAL never shadows a newer INTERIM.
  rank <- c(INTERIM = 4, FALLBACK = 3, FINAL_RECORDED_FAILURES = 2, FINAL = 1)
  cand <- list()
  for (sfx in c("", "_RECORDED_FAILURES", "_INTERIM", "_FALLBACK")) {
    f <- file.path(r$dir, paste0("report_info", sfx, ".txt"))
    if (!file.exists(f)) next
    kv <- tryCatch(rmd_kv(f), error = function(e) character(0))
    st <- unname(kv["report"])
    st <- if (sfx == "") { if (identical(st, "FINAL")) "FINAL" else NA_character_ } else
      if (sfx == "_RECORDED_FAILURES") { if (identical(st, RMD_RF)) RMD_RF else NA_character_ } else
        if (sfx == "_FALLBACK" && identical(st, "FALLBACK")) "FALLBACK" else "INTERIM"
    if (is.na(st)) next
    t <- suppressWarnings(as.numeric(kv["written_epoch"]))
    w <- unname(kv["written"])
    if (is.na(t)) t <- suppressWarnings(as.numeric(as.POSIXct(substr(if (is.na(w)) "" else w, 1, 19),
                                                              format = "%Y-%m-%d %H:%M:%S")))
    if (is.na(t)) t <- if (st %in% c("FINAL", RMD_RF)) -Inf else Inf
    cand[[length(cand) + 1]] <- list(status = st, suffix = sfx, info = kv, time = t, rank = rank[[st]])
  }
  if (!length(cand)) {
    r$why <- "report/ has no report_info.txt (FINAL) or report_info_INTERIM.txt"
    return(r)
  }
  best <- cand[[order(-vapply(cand, `[[`, 0, "time"), -vapply(cand, `[[`, 0, "rank"))[1]]]
  r$info <- best$info; r$status <- best$status; r$suffix <- best$suffix
  e <- unname(r$info["empirical"])
  r$emp_status <- if (is.na(e) || !nzchar(e)) "ABSENT" else e
  r$emp_suffix <- switch(r$emp_status, FINAL = "", PARTIAL = "_PARTIAL", ABSENT = NA_character_, "_INTERIM")
  r$ok <- TRUE
  r
}

# Read one layer table (name without suffix, e.g. "metrics"). NULL when absent. The
# attribute "status" is FINAL only if the report is FINAL and every row says FINAL.
rmd_read <- function(rpt, name) {
  if (!isTRUE(rpt$ok)) return(NULL)
  emp <- identical(name, "empirical")
  sfx <- if (emp) rpt$emp_suffix else rpt$suffix
  if (is.na(sfx)) return(NULL)
  f <- file.path(rpt$dir, paste0(name, sfx, ".csv"))
  if (!file.exists(f)) return(NULL)
  d <- utils::read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
  want <- if (emp) rpt$emp_status else rpt$status
  rows_ok <- nrow(d) > 0 && "Status" %in% names(d) && all(d$Status %in% want)
  attr(d, "status") <- if (want %in% c("FINAL", RMD_RF)) (if (rows_ok) want else "INTERIM") else want
  attr(d, "file") <- f
  d
}

rmd_status <- function(d) { s <- attr(d, "status"); if (is.null(s)) "INTERIM" else s }

# TRUE unless the status is FINAL or FINAL_RECORDED_FAILURES (drives the INTERIM marks and notes)
rmd_is_interim <- function(st) !(length(st) == 1 && st %in% c("FINAL", RMD_RF))

# ---- captions, placeholders and formatting ------------------------------------------------------

rmd_caption <- function(text, status) {
  if (identical(status, "FINAL")) text else if (identical(status, RMD_RF)) paste0(RMD_RF_PREFIX, text) else
    paste0(RMD_INTERIM_PREFIX, text)
}

# Markdown placeholder (pass it to knitr::asis_output) for an item that cannot be built.
rmd_placeholder <- function(rpt, item, detail = NULL) {
  why <- if (!isTRUE(rpt$ok)) rpt$why else if (is.null(detail)) "its report table is missing" else detail
  # the folder name only, never the absolute local path (it would print into the PDF)
  here <- if (is.null(rpt$root) || is.na(rpt$root)) "" else paste0(" (here `", basename(rpt$root), "`)")
  paste0("\n\n**[NEW: run build_report.R]** ", item, " is not shown: ", why, ". From `paper_draft/`, run ",
         "`Rscript rerun_report/build_report.R <rerun_root>`", here, " (see the repository README), then knit again.\n\n")
}

# Decimals that follow the MCSE: enough to show the first significant digit of m, where m
# is the largest (fun = max) or smallest (fun = min) positive MCSE of the column.
rmd_dec <- function(mcse, fun = max, max_dec = 4L) {
  m <- mcse[is.finite(mcse) & mcse > 0]
  if (!length(m)) return(1L)
  as.integer(min(max_dec, max(0, -floor(log10(fun(m))))))
}

rmd_num <- function(x, d, na = "--") {
  s <- ifelse(is.finite(x), formatC(x, format = "f", digits = d), na)
  sub("^-(0\\.?0*)$", "\\1", s)   # no "-0.0"
}

rmd_pm <- function(x, m, d, na = "--") {
  s <- rmd_num(x, d, na)
  ifelse(is.finite(x) & is.finite(m), paste0(s, " (", rmd_num(m, d), ")"), s)
}

rmd_int <- function(n) ifelse(is.finite(n), formatC(n, format = "d", big.mark = ","), "--")

rmd_sig <- function(x, k = 2) ifelse(is.finite(x), format(signif(x, k), scientific = FALSE, trim = TRUE), "--")

rmd_list <- function(x) {
  x <- x[nzchar(x)]
  if (length(x) <= 1) return(paste(x, collapse = ""))
  paste(paste(x[-length(x)], collapse = ", "), "and", x[length(x)])
}

# LaTeX to plain text, for the non-LaTeX (Word/HTML) branches.
rmd_plain <- function(x) {
  x <- gsub("\\\\%", "%", x)
  x <- gsub("\\$\\\\times 10\\^\\{-3\\}\\$", "x 10^-3", x)
  x <- gsub("\\$\\^\\\\ddagger\\$", "++", x)
  x <- gsub("\\$\\^\\\\dagger\\$", "+", x)
  x <- gsub("\\$\\^\\*\\$", "*", x)
  # math-mode text in formulas: \text{X} -> X, \sqrt{X} -> sqrt(X), \ln -> ln, thin space -> space
  x <- gsub("\\\\text\\{([^}]*)\\}", "\\1", x)
  x <- gsub("\\\\sqrt\\{([^}]*)\\}", "sqrt(\\1)", x)
  x <- gsub("\\\\ln\\b", "ln", x, perl = TRUE)
  x <- gsub("\\\\,", " ", x)
  gsub("\\$", "", x)
}

# Which interval each pipeline uses for coverage, as a caption clause. CI types from the
# data override the static map where present.
rmd_interval_text <- function(ci = NULL, crude = TRUE) {
  p <- RMD_PIPES[RMD_PIPES$Role %in% c("adjusted", if (crude) "reference-crude"), ]
  if (!is.null(ci)) {
    hit <- p$Pipeline %in% names(ci) & !is.na(ci[p$Pipeline])
    p$CI_Type[hit] <- ci[p$Pipeline[hit]]
  }
  types <- unique(p$CI_Type)
  parts <- vapply(types, function(t) {
    lab <- if (t %in% names(RMD_INTERVALS)) RMD_INTERVALS[[t]] else t
    paste(lab, "for", rmd_list(p$Name[p$CI_Type == t]))
  }, "")
  paste(parts, collapse = "; ")
}

# ---- completeness ----------------------------------------------------------------------------------

rmd_cell <- function(cmp, s, fam) {
  if (is.null(cmp)) return(c(Done = NA_real_, Expected = NA_real_))
  r <- cmp[cmp$Level == "cell" & cmp$Scenario == s & cmp$Method_Family == fam, , drop = FALSE]
  if (nrow(r) != 1) return(c(Done = NA_real_, Expected = NA_real_))
  c(Done = r$Done, Expected = r$Expected)
}

# Footnote text: replicates done per cell (method job x scenario).
rmd_cells_note <- function(cmp) {
  if (is.null(cmp)) return("")
  cells <- cmp[cmp$Level == "cell", , drop = FALSE]
  if (!nrow(cells)) return("")
  sc <- names(RMD_SCENARIOS)
  exp_n <- unique(cells$Expected)
  full <- character(0); part <- character(0)
  for (f in names(RMD_FAMILIES)) {
    r <- cells[cells$Method_Family == f, , drop = FALSE]
    if (!nrow(r)) next
    done <- r$Done[match(sc, r$Scenario)]
    complete <- all(done == r$Expected[match(sc, r$Scenario)], na.rm = FALSE) &&
      all(r$Nothing_Left_To_Run %in% c(TRUE, "TRUE"))
    if (isTRUE(complete)) full <- c(full, RMD_FAMILIES[[f]])
    else part <- c(part, paste(RMD_FAMILIES[[f]], rmd_list(rmd_int(done))))
  }
  out <- paste0("Replicates done per cell, of ", rmd_list(rmd_int(exp_n)), " (", "higher, lower exposure, lower outcome prevalence",
                "): ")
  bits <- c(if (length(full)) paste0("all for ", rmd_list(full)), part)
  paste0(out, paste(bits, collapse = "; "), ".")
}

# Footnote for a FINAL_RECORDED_FAILURES report: the replicates with a failed row or a recorded
# deterministic failure, per cell (method job x scenario), from the completeness table.
rmd_failures_note <- function(cmp) {
  if (is.null(cmp)) return("Recorded failures accepted as final; see report_info.")
  cells <- cmp[cmp$Level == "cell", , drop = FALSE]
  num <- function(k) suppressWarnings(as.numeric(if (k %in% names(cells)) cells[[k]] else rep(NA, nrow(cells))))
  fr <- num("Row_Error_Reps"); er <- num("Error")
  bits <- character(0)
  for (i in seq_len(nrow(cells))) {
    x <- c(if (isTRUE(fr[i] > 0)) sprintf("%s with a failed row", rmd_int(fr[i])),
           if (isTRUE(er[i] > 0)) sprintf("%s deterministic failure%s", rmd_int(er[i]), if (er[i] == 1) "" else "s"))
    if (length(x)) bits <- c(bits, sprintf("%s, %s: %s", RMD_FAMILIES[[cells$Method_Family[i]]],
                                         tolower(RMD_SCENARIOS[[cells$Scenario[i]]]), paste(x, collapse = ", ")))
  }
  paste0("Recorded failures, accepted as final (replicates with no usable result, outside the common set): ",
         if (length(bits)) paste(bits, collapse = "; ") else "none listed", ".")
}

# The status footnote of a table: the replicates done per cell when INTERIM, the recorded
# failures when FINAL_RECORDED_FAILURES, nothing when FINAL.
rmd_status_note <- function(st, cmp) {
  if (identical(st, RMD_RF)) return(rmd_failures_note(cmp))
  if (!rmd_is_interim(st)) return(character(0))
  cn <- rmd_cells_note(cmp)
  paste("INTERIM:", if (nzchar(cn)) cn else "the report is not FINAL.")
}

# ---- Table 3 (and Figure 2, Figure S1 and repository plots) ---------------------------------------------------------

RMD_T3_COLS <- c("Bias", "Bias_MCSE", "EmpSE", "EmpSE_MCSE", "RMSE", "RMSE_MCSE", "ModSE", "RelErr_ModSE_pct",
                 "RelErr_ModSE_MCSE", "Cov_Own", "Cov_Own_MCSE", "Cov_Wald", "Cov_Wald_MCSE", "n_type6",
                 "Cov_Own_type6", "Cov_Own_type6_MCSE", "Cov_BE_Own", "Cov_BE_Own_MCSE", "Reject_Null_Wald_pct",
                 "Reject_Null_Wald_MCSE", "PCBR", "PCBR_MCSE", "ABR", "ABR_MCSE", "Sign_Change",
                 "Sign_Change_Resolved", "Q1_n_flagged_common", "Q1_n_flagged_all")

# One row per scenario x Table 3 row (10 adjusted pipelines, crude, two oracle rows), from
# metrics; a pipeline that is not in the common set gets a row with NA metrics, its cell's
# replicates done, and In_Common_Set = FALSE. NULL when metrics is absent.
rmd_table3_data <- function(rpt) {
  m <- rmd_read(rpt, "metrics")
  if (is.null(m)) return(NULL)
  cmp <- rmd_read(rpt, "completeness")
  out <- vector("list", 0)
  for (s in names(RMD_SCENARIOS)) {
    for (i in seq_len(nrow(RMD_PIPES))) {
      p <- RMD_PIPES[i, ]
      r <- m[m$Scenario == s & m$Pipeline == p$Pipeline, , drop = FALSE]
      cell <- if (p$Family == "dgp") c(Done = NA_real_, Expected = NA_real_) else rmd_cell(cmp, s, p$Family)
      got <- nrow(r) == 1
      vals <- lapply(RMD_T3_COLS, function(k) if (got && k %in% names(r)) as.numeric(r[[k]]) else NA_real_)
      names(vals) <- RMD_T3_COLS
      out[[length(out) + 1L]] <- data.frame(
        Status = if (got) r$Status else rmd_status(m),
        Inputs_Complete = if (got) as.logical(r$Inputs_Complete) else FALSE,
        Scenario = s, Pipeline = p$Pipeline, Name = p$Name, Family = p$Family, Role = p$Role,
        CI_Type = if (got && !is.na(r$CI_Type)) r$CI_Type else p$CI_Type,
        In_Common_Set = got,
        n = if (got) as.numeric(r$n_common) else NA_real_,
        n_Q1 = if (got) as.numeric(r$n_Q1) else NA_real_,
        vals, Cell_Done = cell[["Done"]], Cell_Expected = cell[["Expected"]],
        stringsAsFactors = FALSE)
    }
  }
  d <- do.call(rbind, out)
  # a missing pipeline (other than a reference row) never makes a FINAL table
  st <- rmd_status(m)
  if (!rmd_is_interim(st) && any(!d$In_Common_Set & d$Role != "reference-oracle")) st <- "INTERIM"
  if (rmd_is_interim(st)) d$Status[d$Status %in% c("FINAL", RMD_RF)] <- st
  attr(d, "status") <- st
  attr(d, "completeness") <- cmp
  attr(d, "spread") <- rmd_read(rpt, "spread")
  attr(d, "incomplete") <- rmd_read(rpt, "incomplete_own_set")
  d
}

# PCBR above 100 means the bias changed sign, not extra accuracy. TRUE for rows of the common set
# whose Sign_Change (metrics.csv) is TRUE; for a report written before that column existed, PCBR > 100.
rmd_sign_change <- function(d) {
  sg <- if ("Sign_Change" %in% names(d)) suppressWarnings(as.numeric(d$Sign_Change)) else rep(NA_real_, nrow(d))
  pc <- suppressWarnings(as.numeric(d$PCBR))
  out <- (sg %in% 1) | (is.na(sg) & is.finite(pc) & pc > 100)
  out & (if ("In_Common_Set" %in% names(d)) d$In_Common_Set %in% TRUE else TRUE)
}

# Whether a sign change is resolved (|Bias| > 2 Bias_MCSE): Sign_Change_Resolved from metrics.csv;
# for a report written before that column, from Bias and Bias_MCSE; NA when neither is known.
rmd_sign_resolved <- function(x) {
  rs <- if ("Sign_Change_Resolved" %in% names(x)) suppressWarnings(as.numeric(x$Sign_Change_Resolved)) else rep(NA_real_, nrow(x))
  b <- if ("Bias" %in% names(x)) suppressWarnings(as.numeric(x$Bias)) else rep(NA_real_, nrow(x))
  m <- if ("Bias_MCSE" %in% names(x)) suppressWarnings(as.numeric(x$Bias_MCSE)) else rep(NA_real_, nrow(x))
  fb <- ifelse(is.finite(b) & is.finite(m), abs(b) > 2 * m, NA)
  ifelse(is.na(rs), fb, rs %in% 1)
}

# The ddagger note of Table 3 and Table S2: the absolute-bias reduction (ABR, metrics.csv) of each
# sign-change row, by scenario. Empty when no row changed sign. It says the bias changed sign
# (overcorrection) only when every marked row's sign change is resolved; a row whose bias is within
# 2 MCSE of 0 is marked as such, and read as consistent with near-complete removal.
rmd_sign_note <- function(d, digits) {
  sg <- rmd_sign_change(d)
  if (!any(sg)) return(character(0))
  x <- d[sg, , drop = FALSE]
  res <- rmd_sign_resolved(x)
  ab <- if ("ABR" %in% names(x)) suppressWarnings(as.numeric(x$ABR)) else rep(NA_real_, nrow(x))
  item <- ifelse(is.finite(ab), sprintf("%s %s\\%%", x$Name, rmd_num(ab, digits)), x$Name)
  item <- paste0(item, ifelse(res %in% FALSE, " (bias within 2 MCSE of 0)", ""))
  sc <- unique(x$Scenario)
  by_s <- vapply(sc, function(s) sprintf("%s (%s)", rmd_list(item[x$Scenario == s]), tolower(RMD_SCENARIOS[[s]])), "")
  lead <- if (all(res %in% TRUE)) {
    "$^\\ddagger$ Above 100\\%, the adjusted bias has the opposite sign to the crude bias (overcorrection), not extra accuracy. "
  } else {
    paste0("$^\\ddagger$ Above 100\\%, the point estimate of the adjusted bias has the opposite sign to the crude bias, ",
           "not extra accuracy",
           if (any(res %in% FALSE)) paste0("; where marked, the bias is within 2 MCSE of 0, so the sign change is not ",
                                           "resolved and the value is consistent with near-complete removal") else "",
           ". ")
  }
  paste0(lead,
         if (any(is.finite(ab))) "Reduction in absolute bias, $100\\,(1 - |\\text{Bias}|/|\\text{crude Bias}|)$: " else "Rows: ",
         paste(by_s, collapse = "; "), ".")
}

rmd_table3_caption <- function(d) {
  ci <- stats::setNames(d$CI_Type, d$Pipeline)
  ci <- ci[!duplicated(names(ci))]
  rmd_caption(paste0(
    "Simulation performance by scenario (true risk difference 0) on each scenario's common replicate set, in ",
    "which every method in the set, crude included, returned a finite estimate and SE. Coverage uses each ",
    "method's specified 95\\% interval (Table 1). Screen-IPTW uses sandwich Wald intervals; TMLE methods use influence-curve Wald intervals. ",
    "OAL-IPTW, GLiDeR-AIPW and HAL-Gcomp use percentile bootstrap intervals (200 draws); Crude uses an unpooled Wald interval."), rmd_status(d))
}

rmd_table3_notes <- function(d) {
  st <- rmd_status(d)
  dec <- rmd_t3_dec(d)
  mx <- function(v) rmd_sig(suppressWarnings(max(v[is.finite(v)], -Inf)))
  notes <- c(paste0(
    "Bias, empirical SE and RMSE are $\\times 10^{-3}$. Relative error in model SE is ",
    "$100\\,(\\text{model SE}/\\text{empirical SE} - 1)$. Crude bias removed is ",
    "$100\\,(1 - \\text{Bias}/\\text{crude Bias})$ on the same replicates. ",
    "Oracle reference rows refit the generating models and have no SE-based columns. ",
    "A bootstrap result with fewer than 180 of 200 successful draws is excluded from coverage and relative error in model SE only."),
    paste0("Largest MCSE per column: bias ", mx(1e3 * d$Bias_MCSE), ", empirical SE ", mx(1e3 * d$EmpSE_MCSE),
           ", RMSE ", mx(1e3 * d$RMSE_MCSE), " ($\\times 10^{-3}$); relative error in model SE ", mx(d$RelErr_ModSE_MCSE),
           "; coverage ", mx(d$Cov_Own_MCSE), "; crude bias removed ", mx(d$PCBR_MCSE),
           " (percentage points). Full MCSEs: Table S2."))
  sp <- attr(d, "spread")
  if (!is.null(sp) && nrow(sp)) for (s in names(RMD_SCENARIOS)) {
    r <- sp[sp$Scenario == s, , drop = FALSE]
    if (nrow(r) != 1 || !is.finite(r$S)) next
    ds <- rmd_dec(100 * r$S_MCSE)
    k <- if (is.finite(r$n_adjusted) && r$n_adjusted < length(RMD_ADJUSTED))
      sprintf("; %d of %d adjusted methods", as.integer(r$n_adjusted), length(RMD_ADJUSTED)) else ""
    over <- isTRUE(r$PCBR_max > 100)
    amin <- if ("ABR_min" %in% names(r)) suppressWarnings(as.numeric(r$ABR_min)) else NA_real_
    amax <- if ("ABR_max" %in% names(r)) suppressWarnings(as.numeric(r$ABR_max)) else NA_real_
    notes <- c(notes, if (over && is.finite(amin) && is.finite(amax)) {
      # a sign change: "removed more than 100%" is never stated; the sentence quotes the reduction in
      # absolute bias, with the signed range (PCBR, double dagger) and its spread S beside it
      sprintf(paste0(
        "In the %s scenario, adjusted methods reduced the absolute bias by between %s\\%% and %s\\%% relative to ",
        "the crude bias; the signed crude bias removed ranged from %s\\%% to %s\\%%$^\\ddagger$, and the spread of ",
        "the signed values was %s\\%% of the crude bias (MCSE %s%s)."),
        tolower(RMD_SCENARIOS[[s]]), rmd_num(amin, dec$PCBR), rmd_num(amax, dec$PCBR),
        rmd_num(r$PCBR_min, dec$PCBR), rmd_num(r$PCBR_max, dec$PCBR), rmd_num(100 * r$S, ds),
        rmd_num(100 * r$S_MCSE, ds), k)
    } else sprintf(
      "In the %s scenario, adjusted methods removed between %s\\%% and %s\\%%%s of the crude bias; the spread between them was %s\\%% of the crude bias (MCSE %s%s).",
      tolower(RMD_SCENARIOS[[s]]), rmd_num(r$PCBR_min, dec$PCBR), rmd_num(r$PCBR_max, dec$PCBR),
      if (over) "$^\\ddagger$" else "", rmd_num(100 * r$S, ds), rmd_num(100 * r$S_MCSE, ds), k))
  }
  notes <- c(notes, rmd_sign_note(d, dec$PCBR))
  q <- d[d$In_Common_Set & is.finite(d$n_Q1) & is.finite(d$n) & d$n_Q1 < d$n, , drop = FALSE]
  if (nrow(q)) notes <- c(notes, paste0(
    "Coverage and relative error in model SE use fewer replicates for ",
    rmd_list(sprintf("%s in the %s scenario (%s of %s)", q$Name, tolower(RMD_SCENARIOS[q$Scenario]),
                     rmd_int(q$n_Q1), rmd_int(q$n))), "."))
  if (any(!d$In_Common_Set & d$Role != "reference-oracle"))
    notes <- c(notes, paste0(
      "$^\\dagger$ Not in the common set (incomplete cell; replicates done, of 1,000, in brackets): no value shown; ",
      "own-replicate values, a biased subset, are in Table S2."))
  c(notes, rmd_status_note(st, attr(d, "completeness")))
}

rmd_t3_dec <- function(d, fun = max) list(
  Bias = rmd_dec(1e3 * d$Bias_MCSE, fun), EmpSE = rmd_dec(1e3 * d$EmpSE_MCSE, fun), RMSE = rmd_dec(1e3 * d$RMSE_MCSE, fun),
  RelErr = rmd_dec(d$RelErr_ModSE_MCSE, fun), Cov = rmd_dec(d$Cov_Own_MCSE, fun), PCBR = rmd_dec(d$PCBR_MCSE, fun),
  ModSE = rmd_dec(1e3 * d$EmpSE_MCSE, fun), Rej = rmd_dec(d$Reject_Null_Wald_MCSE, fun))

rmd_row_label <- function(d, latex = TRUE) {
  lab <- d$Name
  ref <- d$Role != "adjusted"
  lab[ref] <- paste(lab[ref], "(reference)")
  miss <- !d$In_Common_Set & d$Role != "reference-oracle"
  tag <- if (latex) "$^\\dagger$" else "+"
  lab[miss] <- sprintf("%s%s [%s]", lab[miss], tag, rmd_int(d$Cell_Done[miss]))
  lab
}

# Table 3 as a kable (LaTeX: booktabs with one block per scenario; otherwise a pipe table).
rmd_table3 <- function(d, latex = knitr::is_latex_output()) {
  dec <- rmd_t3_dec(d)
  tab <- data.frame(
    Pipeline = rmd_row_label(d, latex),
    Bias = rmd_num(1e3 * d$Bias, dec$Bias),
    EmpSE = rmd_num(1e3 * d$EmpSE, dec$EmpSE),
    RMSE = rmd_num(1e3 * d$RMSE, dec$RMSE),
    RelErr = rmd_num(d$RelErr_ModSE_pct, dec$RelErr),
    Cov = rmd_num(floor(d$Cov_Own * 10^dec$Cov + 0.5) / 10^dec$Cov, dec$Cov),  # half-up (2026-10-15)
    PCBR = paste0(rmd_num(d$PCBR, dec$PCBR), ifelse(rmd_sign_change(d), if (latex) "$^\\ddagger$" else "++", "")),
    stringsAsFactors = FALSE)
  # one-line headers; the x 10^-3 scale of Bias, EmpSE and RMSE is stated in the first note
  cn <- c("Method", "Bias ($\\times 10^{-3}$)", "Empirical SE ($\\times 10^{-3}$)", "RMSE ($\\times 10^{-3}$)", "Relative error in model SE (\\%)", "Coverage (\\%)", "Signed crude bias removed (\\%)")
  cap <- rmd_table3_caption(d)
  notes <- rmd_table3_notes(d)
  if (!latex) {
    tab <- cbind(Scenario = unname(RMD_SCENARIOS[d$Scenario]), tab)
    return(knitr::kable(tab, format = "pipe", col.names = rmd_plain(c("Scenario", cn)),
                        caption = rmd_plain(paste(cap, paste(notes, collapse = " ")))))
  }
  k <- kableExtra::kbl(tab, format = "latex", booktabs = TRUE, linesep = "", escape = FALSE, align = c("l", rep("r", 6)),
                       col.names = cn, caption = cap)
  k <- kableExtra::kable_styling(k, latex_options = "hold_position", font_size = 8, full_width = FALSE)
  for (s in names(RMD_SCENARIOS)) {
    idx <- which(d$Scenario == s)
    if (!length(idx)) next
    x <- d[idx, , drop = FALSE]
    nn <- unique(x$n[x$In_Common_Set & x$Role != "reference-oracle"])
    k_in <- sum(x$In_Common_Set & x$Role == "adjusted")
    lab <- sprintf("%s (common set: n = %s%s)", RMD_SCENARIOS[[s]], paste(rmd_int(nn), collapse = "/"),
                   if (k_in < length(RMD_ADJUSTED)) sprintf("; %d of %d adjusted methods", k_in, length(RMD_ADJUSTED)) else "")
    k <- kableExtra::pack_rows(k, lab, min(idx), max(idx), indent = FALSE, escape = FALSE, latex_gap_space = "0.15em")
    last_adj <- max(idx[x$Role == "adjusted"])
    k <- kableExtra::row_spec(k, last_adj, hline_after = TRUE)
  }
  k <- kableExtra::row_spec(k, which(d$Role != "adjusted"), italic = TRUE)
  k <- kableExtra::column_spec(k, 1, width = "4.2cm")
  k <- kableExtra::column_spec(k, 2:6, width = "1.8cm")
  k <- kableExtra::column_spec(k, 7, width = "2.3cm")
  k <- kableExtra::row_spec(k, 0, background = "#E8ECF0")
  k <- rmd_footnote(k, notes)
  # 39 rows on one page, with the INTERIM footnotes too. WileyNJD-v5.cls resets every tabular to
  # \fontsize{8}{10}, so the rows are tightened with \arraystretch, and the column padding is 4 pt
  # so the table and its notes use the text width (both local to this table's float).
  rmd_sub(k, "\\fontsize{8}{10}\\selectfont",
          "\\fontsize{8}{10}\\selectfont\\setlength{\\tabcolsep}{4pt}\\renewcommand{\\arraystretch}{0.9}")
}

# kableExtra::footnote(escape = FALSE) reads backslashes as regex-replacement escapes, so LaTeX
# in the notes (\%, \times, \dagger) must have its backslashes doubled first.
rmd_footnote <- function(k, notes) {
  if (!length(notes)) return(k)
  kableExtra::footnote(k, general = gsub("\\", "\\\\", notes, fixed = TRUE), general_title = "",
                       threeparttable = TRUE, escape = FALSE, footnote_as_chunk = FALSE)
}

# Literal substitution in a finished kable, keeping its class and attributes.
rmd_sub <- function(k, from, to) {
  out <- gsub(from, to, k, fixed = TRUE)
  attributes(out) <- attributes(k)
  out
}

# Dot plot with 2-MCSE bars, one panel per scenario, adjusted pipelines only. Rows not in
# the common set are written as text. A diagonal INTERIM mark when the table is not FINAL.
rmd_dotplot <- function(d, value, mcse, xlab, ref = NULL, scale = 1, mult = 2) {
  st <- rmd_status(d)
  pipes <- RMD_ADJUSTED
  v <- scale * d[[value]]
  m <- scale * d[[mcse]]
  lo <- v - mult * m
  hi <- v + mult * m
  use <- d$Pipeline %in% pipes & d$In_Common_Set & is.finite(v)
  xr <- range(c(v[use], lo[use & is.finite(lo)], hi[use & is.finite(hi)], ref), na.rm = TRUE)
  if (!all(is.finite(xr))) xr <- c(-1, 1)
  if (diff(xr) == 0) xr <- xr + c(-1, 1)
  xr <- xr + c(-1, 1) * 0.06 * diff(xr)
  y <- rev(seq_along(pipes))
  op <- graphics::par(mfrow = c(1, length(RMD_SCENARIOS)), mar = c(2.2, 0.6, 2.2, 0.6), oma = c(1.8, 8.2, 0, 0),
                      mgp = c(2.2, 0.6, 0), cex = 0.8)
  on.exit(graphics::par(op))
  for (k in seq_along(RMD_SCENARIOS)) {
    s <- names(RMD_SCENARIOS)[k]
    graphics::plot.new()
    graphics::plot.window(xlim = xr, ylim = c(0.5, length(pipes) + 0.5))
    graphics::abline(h = y, col = "grey92")
    if (!is.null(ref)) graphics::abline(v = ref, lty = 2, col = "grey40")
    for (j in seq_along(pipes)) {
      r <- which(d$Scenario == s & d$Pipeline == pipes[j])
      if (length(r) == 1 && use[r]) {
        if (is.finite(m[r])) graphics::segments(lo[r], y[j], hi[r], y[j], lwd = 1.6)
        graphics::points(v[r], y[j], pch = 19, cex = 0.9)
      } else {
        dn <- if (length(r) == 1) d$Cell_Done[r] else NA
        de <- if (length(r) == 1) d$Cell_Expected[r] else NA
        graphics::text(xr[1], y[j], sprintf("incomplete: %s of %s", rmd_int(dn), rmd_int(de)), adj = c(0, 0.5),
                       cex = 0.7, col = "grey35")
      }
    }
    if (rmd_is_interim(st))
      graphics::text(mean(xr), mean(range(y)), "INTERIM", srt = 35, cex = 3, font = 2,
                     col = grDevices::rgb(0.55, 0.55, 0.55, 0.28))
    graphics::axis(1)
    graphics::box()
    graphics::mtext(RMD_SCENARIOS[[s]], side = 3, line = 0.6, cex = 0.8, font = 2)
    if (k == 1) graphics::mtext(xlab, side = 1, outer = TRUE, line = 0.4, cex = 0.8)
    if (k == 1)
      graphics::mtext(rmd_name(pipes), side = 2, outer = TRUE, las = 1, line = 0.3, adj = 1, cex = 0.75,
                      at = graphics::grconvertY(y, "user", "nic"))
  }
  invisible(NULL)
}

rmd_fig2_caption <- function(d) {
  ci <- stats::setNames(d$CI_Type, d$Pipeline)
  ci <- ci[!duplicated(names(ci))]
  rmd_caption(paste0(
    "Coverage of the ten adjusted methods' specified 95\\% intervals by scenario, with 2-MCSE bars, on the replicates of Table 3; ",
    "the dashed line marks 95\\%. Screen-IPTW uses sandwich Wald intervals, TMLE methods influence-curve Wald intervals, ",
    "and OAL-IPTW, GLiDeR-AIPW and HAL-Gcomp percentile bootstrap intervals (200 draws; Table 1). ",
    if (any(d$Pipeline %in% RMD_ADJUSTED & !d$In_Common_Set)) "A method not in the common set shows its replicates done instead of a value. " else "",
    "Figure S1 in the Supporting Information shows relative error in model SE."), rmd_status(d))
}

# ---- Figure 1 and Table 4: the empirical analysis -------------------------------------------------

rmd_empirical_data <- function(rpt) {
  e <- rmd_read(rpt, "empirical")
  if (is.null(e)) return(NULL)
  st <- rmd_status(e)   # subsetting a data.frame drops the attribute
  e <- e[order(match(e$Pipeline, RMD_PIPES$Pipeline)), , drop = FALSE]
  e$Name <- rmd_name(e$Pipeline)
  attr(e, "status") <- st
  e
}

rmd_fig1 <- function(e) {
  st <- rmd_status(e)
  adj <- e[e$Role == "adjusted", , drop = FALSE]
  cr <- e[e$Role == "reference-crude", , drop = FALSE]
  rows <- rbind(adj, cr)
  n <- nrow(rows)
  y <- c(rev(seq_len(nrow(adj))) + 1.0, if (nrow(cr)) 0)[seq_len(n)]
  num <- function(k) suppressWarnings(as.numeric(rows[[k]]))
  est <- num("Estimate"); lo <- num("CI.Lower"); hi <- num("CI.Upper"); wl <- num("Wald.Lower"); wh <- num("Wald.Upper")
  xr <- range(c(est, lo, hi, wl, wh), na.rm = TRUE)
  if (!all(is.finite(xr))) xr <- c(0, 0.2)
  xr <- xr + c(-1, 1) * 0.08 * diff(xr)
  op <- graphics::par(mar = c(4, 10.5, 1, 6.5), mgp = c(2.2, 0.6, 0), cex = 0.85)
  on.exit(graphics::par(op))
  graphics::plot.new()
  graphics::plot.window(xlim = xr, ylim = c(-0.6, max(y) + 0.6))
  graphics::abline(h = y, col = "grey92")
  if (nrow(cr) && is.finite(est[n])) graphics::abline(v = est[n], lty = 3, col = "grey30")
  for (i in seq_len(n)) {
    if (!is.finite(est[i])) {
      graphics::text(xr[1], y[i], "not yet available", adj = c(0, 0.5), cex = 0.75, col = "grey35")
      next
    }
    if (is.finite(wl[i]) && is.finite(wh[i]))
      graphics::segments(wl[i], y[i] - 0.22, wh[i], y[i] - 0.22, lty = 2, lwd = 1, col = "grey35")
    if (is.finite(lo[i]) && is.finite(hi[i])) graphics::segments(lo[i], y[i], hi[i], y[i], lwd = 2.2)
    graphics::points(est[i], y[i], pch = 19)
    nb <- suppressWarnings(as.numeric(rows$N_Successful_Boots[i]))
    if (is.finite(nb))
      graphics::mtext(sprintf("%d/200 draws%s", as.integer(nb), if (nb < 180) " *" else ""), side = 4, at = y[i],
                      las = 1, line = 0.4, cex = 0.7)
  }
  if (rmd_is_interim(st))
    graphics::text(mean(xr), mean(range(y)), "INTERIM", srt = 30, cex = 3.4, font = 2,
                   col = grDevices::rgb(0.55, 0.55, 0.55, 0.28))
  graphics::axis(1)
  graphics::box()
  graphics::title(xlab = "Risk difference")
  lab <- rows$Name
  lab[rows$Role != "adjusted"] <- paste(lab[rows$Role != "adjusted"], "(reference)")
  graphics::mtext(lab, side = 2, at = y, las = 1, line = 0.4, cex = 0.8)
  invisible(NULL)
}

rmd_fig1_caption <- function(e) {
  if (is.null(e)) return("")
  ci <- stats::setNames(e$CI_Type, e$Pipeline)
  rmd_caption(paste0(
    "Estimated risk difference for the association between obesity and diabetes in the processed NHANES ",
    "2013-2018 cohort (unweighted), by method. Points are estimates; solid lines are each method's specified 95\\% ",
    "intervals and dashed lines the Wald intervals from reported SEs. Screen-IPTW uses sandwich Wald intervals, TMLE ",
    "methods influence-curve Wald intervals, OAL-IPTW/GLiDeR-AIPW/HAL-Gcomp percentile bootstrap intervals (200 draws), ",
    "and Crude an unpooled Wald interval (Table 1). The dotted ",
    "vertical line marks the crude estimate. Bootstrap rows give the number of successful draws of 200 ",
    "(* fewer than 180). Interval types differ, so widths are not strictly comparable."), rmd_status(e))
}

rmd_time <- function(s) ifelse(!is.finite(s), "--", ifelse(s < 1, sprintf("%.2f s", s), ifelse(s < 60, sprintf("%.1f s", s),
                         ifelse(s < 3600, sprintf("%.1f min", s / 60), sprintf("%.1f h", s / 3600)))))

rmd_table4 <- function(e, latex = knitr::is_latex_output()) {
  st <- rmd_status(e)
  t_sec <- suppressWarnings(as.numeric(e$Pipeline_Time_sec))
  ord <- order(e$Role != "adjusted", !is.finite(t_sec), t_sec)
  e <- e[ord, , drop = FALSE]
  t_sec <- t_sec[ord]
  ref <- e$Role != "adjusted"
  border <- e$Tier_Borderline %in% c(TRUE, "TRUE")
  resumed <- e$Resumed %in% c(TRUE, "TRUE")
  cpus <- suppressWarnings(as.numeric(e$cpus))
  odd <- resumed | (is.finite(cpus) & cpus != 1)
  star <- if (latex) "$^*$" else "*"
  dag <- if (latex) "$^\\dagger$" else "+"
  tier <- ifelse(is.na(e$Compute_Tier) | ref, "--", paste0(e$Compute_Tier, ifelse(border, star, "")))
  name <- ifelse(ref, paste(e$Name, "(reference)"), e$Name)
  name <- paste0(name, ifelse(odd, dag, ""))
  tm <- ifelse(is.finite(t_sec), rmd_time(t_sec), "not yet available")
  tab <- data.frame(Pipeline = name, Time = tm, Tier = tier, stringsAsFactors = FALSE)
  cap <- rmd_caption(paste0(
    "Single-core wall-clock time of each method for one analysis of the NHANES data (the complete estimation procedure, ",
    "including shared selection fits), fastest first; the crude reference row last. Computing-time categories: fast, under ",
    "60 s; moderate, 60 s to under 1 h; slow, 1 h or more."), st)
  notes <- paste0(star, " Within a factor of 2 of a category cutoff; the point value determines the category.")
  if (any(odd)) notes <- c(notes, paste0(dag, " Resumed run or not run on exactly one CPU: ",
                                         rmd_list(sprintf("%s (resumed %s, cpus %s)", e$Name[odd], resumed[odd], cpus[odd])), "."))
  if (rmd_is_interim(st)) {
    miss <- e$Name[!is.finite(t_sec)]
    notes <- c(notes, paste0("INTERIM: empirical status ", st, " (", e$Source[1], ")",
                             if (length(miss)) paste0("; no result yet for ", rmd_list(miss)) else "", "."))
  }
  cn <- c("Method", "Single-core time", "Computing-time category")
  if (!latex) return(knitr::kable(tab, format = "pipe", col.names = cn,
                                  caption = rmd_plain(paste(cap, paste(notes, collapse = " ")))))
  k <- kableExtra::kbl(tab, format = "latex", booktabs = TRUE, linesep = "", escape = FALSE, col.names = cn, caption = cap,
                       align = c("l", "r", "l"))
  k <- kableExtra::kable_styling(k, latex_options = "hold_position", full_width = FALSE, font_size = 9)
  k <- kableExtra::row_spec(k, 0, background = "#E8ECF0")
  rmd_footnote(k, notes)
}

# ---- SI: Table S2 ---------------------------------------------------------------------------------

rmd_tableS2 <- function(d, latex = knitr::is_latex_output()) {
  st <- rmd_status(d)
  inc <- attr(d, "incomplete")
  dec <- rmd_t3_dec(d, fun = min)
  fmt <- function(x) {
    data.frame(
      Pipeline = rmd_row_label(x, latex),
      n = ifelse(!is.finite(x$n), "--", ifelse(is.finite(x$n_Q1), paste0(rmd_int(x$n), "/", rmd_int(x$n_Q1)),
                                                rmd_int(x$n))),
      Bias = rmd_pm(1e3 * x$Bias, 1e3 * x$Bias_MCSE, dec$Bias),
      EmpSE = rmd_pm(1e3 * x$EmpSE, 1e3 * x$EmpSE_MCSE, dec$EmpSE),
      RMSE = rmd_pm(1e3 * x$RMSE, 1e3 * x$RMSE_MCSE, dec$RMSE),
      ModSE = rmd_num(1e3 * x$ModSE, dec$ModSE),
      RelErr = rmd_pm(x$RelErr_ModSE_pct, x$RelErr_ModSE_MCSE, dec$RelErr),
      Cov = rmd_pm(x$Cov_Own, x$Cov_Own_MCSE, dec$Cov),
      CovW = rmd_pm(x$Cov_Wald, x$Cov_Wald_MCSE, dec$Cov),
      Cov6 = rmd_pm(x$Cov_Own_type6, x$Cov_Own_type6_MCSE, dec$Cov),
      CovBE = rmd_pm(x$Cov_BE_Own, x$Cov_BE_Own_MCSE, dec$Cov),
      Rej = rmd_pm(x$Reject_Null_Wald_pct, x$Reject_Null_Wald_MCSE, dec$Rej),
      PCBR = paste0(rmd_pm(x$PCBR, x$PCBR_MCSE, dec$PCBR),
                    ifelse(rmd_sign_change(x), if (latex) "$^\\ddagger$" else "++", "")),
      Q1 = ifelse(is.finite(x$Q1_n_flagged_common), paste0(rmd_int(x$Q1_n_flagged_common), "/",
                                                           rmd_int(x$Q1_n_flagged_all)), "--"),
      stringsAsFactors = FALSE)
  }
  body <- fmt(d)
  groups <- lapply(names(RMD_SCENARIOS), function(s) which(d$Scenario == s))
  glab <- unname(RMD_SCENARIOS)
  ext <- NULL
  if (!is.null(inc) && nrow(inc)) {
    e <- data.frame(Status = inc$Status, Scenario = inc$Scenario, Pipeline = inc$Pipeline,
                    Name = rmd_name(inc$Pipeline), Role = "adjusted", In_Common_Set = TRUE,
                    n = as.numeric(inc$n_own), n_Q1 = as.numeric(inc$n_own_Q1), Cell_Done = inc$Cell_Done,
                    stringsAsFactors = FALSE)
    for (k in setdiff(RMD_T3_COLS, c("PCBR", "PCBR_MCSE", "Q1_n_flagged_common")))
      e[[k]] <- if (k %in% names(inc)) as.numeric(inc[[k]]) else NA_real_
    e$PCBR <- NA_real_; e$PCBR_MCSE <- NA_real_; e$ABR <- NA_real_; e$ABR_MCSE <- NA_real_; e$Sign_Change <- NA_real_
    e$Sign_Change_Resolved <- NA_real_
    e$Q1_n_flagged_common <- if ("Q1_n_flagged_own" %in% names(inc)) as.numeric(inc$Q1_n_flagged_own) else NA_real_
    e$Cell_Expected <- as.numeric(inc$Cell_Expected)
    # pipelines with no finished replicate have nothing to show (the INTERIM note lists every cell)
    e <- e[is.finite(e$n) & e$n > 0, , drop = FALSE]
    e <- e[order(match(e$Scenario, names(RMD_SCENARIOS)), match(e$Pipeline, RMD_PIPES$Pipeline)), , drop = FALSE]
    if (nrow(e)) {
      eb <- fmt(e)
      eb$Pipeline <- sprintf("%s [%s of %s]", e$Name, rmd_int(e$Cell_Done), rmd_int(e$Cell_Expected))
      ext <- eb
      ext_groups <- lapply(names(RMD_SCENARIOS), function(s) nrow(body) + which(e$Scenario == s))
    }
  }
  tab <- rbind(body, ext)
  cn <- c("Method", "n", "Bias", "Emp. SE", "RMSE", "Model SE", "Relative error in model SE (\\%)", "Cov. specified (\\%)",
          "Cov. Wald (\\%)", "Cov. type 6 (\\%)", "Cov. bias-elim. (\\%)", "Reject null (\\%)",
          "Crude bias removed (\\%)", "Q1 flagged")
  compact <- is.null(ext) && all(is.finite(d$n) & d$n == 1000) &&
    all(is.na(d$n_Q1) | d$n_Q1 == d$n) &&
    all(is.na(d$Q1_n_flagged_common) | d$Q1_n_flagged_common == 0) &&
    all(is.na(d$Q1_n_flagged_all) | d$Q1_n_flagged_all == 0)
  if (compact) { tab <- tab[, !names(tab) %in% c("n", "Q1"), drop = FALSE]; cn <- cn[-c(2, 14)] }
  cap <- rmd_caption(paste0(
    "Full simulation performance by scenario (true risk difference 0): estimate (MCSE). Bias, empirical SE, ",
    "RMSE and model SE are $\\times 10^{-3}$. ",
    if (compact) "All measures use 1,000 datasets per scenario. All bootstrap results had 200 successful draws; none was excluded by the 180-draw rule. " else
      "n is the common set / the set for coverage and relative error in model SE; results with fewer than 180 successful bootstrap draws are excluded from the latter. ",
    "Coverage: each ",
    "method's specified 95\\% interval (Table 1); the Wald interval from the reported SE; the type-6 percentile ",
    "interval from the saved draws (bootstrap methods; replicates with at least 2 draws); and bias-eliminated ",
    "coverage of the specified confidence interval. Reject null is the percentage of Wald tests rejecting a zero risk difference. ",
    "Signed crude bias removed is $100\\,(1 - \\text{Bias}/\\text{crude Bias})$ with a paired MCSE. ",
    if (!compact) "Q1 flagged counts results with fewer than 180 draws in the common set / all results. " else "",
    "Crude and oracle estimators are reference rows."), st)
  notes <- rmd_sign_note(d, dec$PCBR)
  if (!is.null(ext)) notes <- c(notes, paste0(
    "Incomplete cells (last blocks): each method on its own finished replicates (done of expected in ",
    "brackets), not on a common set; methods with none are omitted. These are biased subsets (fast replicates ",
    "finish first) and are not comparable with the blocks above or with each other."))
  notes <- c(notes, rmd_status_note(st, attr(d, "completeness")))
  if (any(!d$In_Common_Set & d$Role != "reference-oracle"))
    notes <- c(notes, "$^\\dagger$ Not in the common set; replicates done in brackets.")
  if (!latex) {
    sc <- c(unname(RMD_SCENARIOS[d$Scenario]), if (!is.null(ext)) rep("Incomplete cells (own replicates)", nrow(ext)))
    return(knitr::kable(cbind(Scenario = sc, tab), format = "pipe", col.names = rmd_plain(c("Scenario", cn)),
                        caption = rmd_plain(paste(cap, paste(notes, collapse = " ")))))
  }
  k <- kableExtra::kbl(tab, format = "latex", booktabs = TRUE, linesep = "", longtable = TRUE, escape = FALSE,
                       align = c("l", rep("r", ncol(tab) - 1)), col.names = cn, caption = cap)
  k <- kableExtra::kable_styling(k, latex_options = "repeat_header", font_size = 7.5,
                               repeat_header_method = "replace",
                               repeat_header_text = "Full simulation performance (continued)")
  for (i in seq_along(groups)) if (length(groups[[i]]))
    k <- kableExtra::pack_rows(k, glab[i], min(groups[[i]]), max(groups[[i]]), indent = FALSE)
  if (!is.null(ext)) for (i in seq_along(ext_groups)) if (length(ext_groups[[i]]))
    k <- kableExtra::pack_rows(k, paste(glab[i], "-- incomplete cells, own replicates (not comparable)"),
                               min(ext_groups[[i]]), max(ext_groups[[i]]), indent = FALSE)
  k <- kableExtra::row_spec(k, which(d$Role != "adjusted"), italic = TRUE)
  k <- kableExtra::column_spec(k, 1, width = "2.9cm")
  k <- kableExtra::column_spec(k, 2:ncol(tab), width = if (compact) "1.5cm" else "1.3cm")
  k <- kableExtra::row_spec(k, 0, background = "#E8ECF0")
  k <- rmd_footnote(k, notes)
  # landscape layout, with the note set below the table
  rmd_landscape(k, pad = "3pt")
}

# Landscape page for a wide longtable: column padding `pad` and a caption as wide as the page,
# both local to the landscape environment.
rmd_landscape <- function(k, pad, wrap = TRUE) {
  set <- paste0("\\setlength{\\tabcolsep}{", pad, "}\\setlength{\\LTcapwidth}{\\linewidth}")
  if (!wrap) return(rmd_sub(k, "\\begin{longtable}", paste0(set, "\\begin{longtable}")))
  rmd_sub(kableExtra::landscape(k), "\\begin{landscape}", paste0("\\begin{landscape}", set))
}

rmd_figS_caption <- function(d, what) {
  txt <- switch(what,
    bias = "Bias ($\\times 10^{-3}$) by method and scenario, with 2-MCSE bars, on the replicates of Table 3; the dashed line marks zero bias (the true risk difference is 0).",
    empse = "Empirical SE ($\\times 10^{-3}$) by method and scenario, with 2-MCSE bars, on the replicates of Table 3.",
    relerr = "Relative error in model SE (\\%) by method and scenario, with 2-MCSE bars, on the coverage replicates of Table 3; the dashed line at 0 marks agreement between model and empirical SE (positive: the model SE overstates the variability).")
  inc <- any(d$Pipeline %in% RMD_ADJUSTED & !d$In_Common_Set)
  rmd_caption(paste(txt, if (inc) "A method not in the common set shows its replicates done instead of a value; crude and oracle rows are in Table 3."
                         else "Crude and oracle rows are in Table 3."),
              rmd_status(d))
}

# ---- SI: Table S4, PS diagnostics -------------------------------------------------------------------

# landscape = FALSE: the chunk sits inside \blandscape ... \elandscape with its section heading,
# so the heading is not stranded on a portrait page; the padding is then set locally here.
rmd_tableS4 <- function(rpt, latex = knitr::is_latex_output(), landscape = TRUE) {
  ps <- rmd_read(rpt, "psdiag_summary")
  if (is.null(ps)) return(NULL)
  st <- rmd_status(ps)
  inc <- rmd_read(rpt, "incomplete_psdiag")
  if (!is.null(inc) && nrow(inc)) inc <- inc[as.numeric(inc$n) > 0, , drop = FALSE]
  both <- rbind(ps, if (!is.null(inc) && nrow(inc)) inc[, names(ps)])
  both$Block <- ifelse(both$Set == "common", both$Scenario, paste0("inc_", both$Scenario))
  both <- both[order(both$Set != "common", match(both$Scenario, names(RMD_SCENARIOS))), , drop = FALSE]
  pipes <- vapply(strsplit(both$Pipelines, "; ", fixed = TRUE), function(p) paste(rmd_name(p), collapse = ", "), "")
  bound <- ifelse(both$Truncation == "none", "none",
                  ifelse(grepl("^tmle", both$Truncation), "Internal tmle rule$^*$", "$[c_n, 1-c_n]$"))
  num <- function(k) suppressWarnings(as.numeric(both[[k]]))
  tab <- data.frame(
    Pipelines = pipes, Bound = bound, n = rmd_int(num("n")),
    MaxW = sprintf("%s (%s; %s)", rmd_num(num("median_max_weight"), 1), rmd_num(num("p90_max_weight"), 1),
                   rmd_num(num("max_max_weight"), 1)),
    ESS = rmd_int(round(num("median_min_ess"))),  # thousands separator (2026-10-15)
    AtBound = sprintf("%s / %s", rmd_num(100 * num("mean_frac_at_lower"), 2), rmd_num(100 * num("mean_frac_at_upper"), 2)),
    AnyBound = rmd_num(num("pct_reps_any_at_bound"), 1),
    MinPS = rmd_num(num("median_min"), 4), MinT = rmd_num(num("median_min_among_treated"), 4),
    MaxC = rmd_num(num("median_max_among_control"), 3),
    stringsAsFactors = FALSE)
  tab[[1]][both$PS_model == "hal_g"] <- "HAL-TMLE (raw PS)"
  cn <- c("Methods using the PS", "Bound", "n", "Largest weight: median (90th pct.; max)",
          "Smaller-arm ESS (median)", "Scores at/beyond cutoffs, lower / upper (\\% mean)", "Replicates with any score at/beyond cutoffs (\\%)",
          "Min PS (median)", "Min PS, exposed (median)", "Max PS, unexposed (median)")
  hal <- both[both$PS_model == "hal_g" & is.finite(num("median_max_weight_eff")), , drop = FALSE]
  notes <- paste0("Rows summarize the score each method stored, over the replicates of its scenario's common set; ",
                  "$c_n = 5/(\\sqrt{n}\\,\\ln n) = 0.0089$, so no bounded weight exceeds 112.9. For the unbounded OAL-IPTW ",
                  "and GLiDeR-AIPW scores, the bound columns give the share at or beyond $c_n$. $^*$ HAL-TMLE's score is ",
                  "summarized before tmle() applies lower bounds to the probabilities of treatment and no treatment.")
  if (nrow(hal)) notes <- c(notes, paste0(
    "HAL-TMLE after the tmle() bound: largest weight, median ",
    rmd_list(sprintf("%s (max %s) in the %s scenario", rmd_num(as.numeric(hal$median_max_weight_eff), 1),
                     rmd_num(as.numeric(hal$max_max_weight_eff), 1), tolower(RMD_SCENARIOS[hal$Scenario]))),
    "; its median smaller-arm ESS after the bound is ",
    if (all(hal$Eff_ESS_Source %in% c("not available", NA))) "not available" else
      rmd_list(sprintf("%s in the %s scenario", rmd_num(as.numeric(hal$median_min_ess_eff), 0),
                       tolower(RMD_SCENARIOS[hal$Scenario]))), "."))
  if (!is.null(inc) && nrow(inc)) notes <- c(notes, paste0(
    "Incomplete cells (last blocks): own finished replicates of methods not in the common set; biased subsets, ",
    "not comparable with the blocks above."))
  notes <- c(notes, rmd_status_note(st, rmd_read(rpt, "completeness")))
  cap <- rmd_caption(paste0(
    "Overlap and positivity diagnostics for all propensity score (PS) models by scenario. ESS is the Kish ",
    "effective sample size of the weights in each arm; the smaller arm's is shown."), st)
  if (!latex) {
    sc <- ifelse(both$Set == "common", unname(RMD_SCENARIOS[both$Scenario]),
                 paste(unname(RMD_SCENARIOS[both$Scenario]), "(incomplete cells, own replicates)"))
    return(knitr::kable(cbind(Scenario = sc, tab), format = "pipe", col.names = rmd_plain(c("Scenario", cn)),
                        caption = rmd_plain(paste(cap, paste(notes, collapse = " ")))))
  }
  k <- kableExtra::kbl(tab, format = "latex", booktabs = TRUE, linesep = "", longtable = TRUE, escape = FALSE,
                       align = c("l", "l", rep("r", 8)), col.names = cn, caption = cap)
  k <- kableExtra::kable_styling(k, latex_options = "repeat_header", font_size = 6.5)
  blocks <- unique(both$Block)
  for (b in blocks) {
    idx <- which(both$Block == b)
    s <- sub("^inc_", "", b)
    lab <- if (startsWith(b, "inc_")) paste(RMD_SCENARIOS[[s]], "-- incomplete cells, own replicates") else RMD_SCENARIOS[[s]]
    k <- kableExtra::pack_rows(k, lab, min(idx), max(idx), indent = FALSE)
  }
  k <- kableExtra::column_spec(k, 1, width = "3.6cm")
  k <- kableExtra::column_spec(k, 2, width = "1.6cm")
  k <- kableExtra::column_spec(k, 4, width = "2.5cm")
  k <- kableExtra::column_spec(k, 5:10, width = "1.55cm")
  k <- kableExtra::row_spec(k, 0, background = "#E8ECF0")
  k <- rmd_footnote(k, notes)
  rmd_landscape(k, pad = "4pt", wrap = landscape)
}
