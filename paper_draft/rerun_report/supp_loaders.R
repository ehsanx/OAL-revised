# =============================================================================
# supp_loaders.R -- display helpers for SI Tables S7-S9.
#
# Sourced after rmd_loaders.R by manuscript_pds.Rmd and supporting_information.Rmd; it
# uses that file's reader (rmd_read), name map (RMD_PIPES, rmd_name), status handling
# (rmd_caption, rmd_status, rmd_is_interim) and formatting helpers. Like rmd_loaders.R it
# computes no performance metric. Table S7 lays out <rerun_root>/report/categories.csv,
# Table S9 <rerun_root>/report/sa7_hal2025.csv, and Table S8 <rerun_root>/report_supp/*.csv,
# written from the same FINAL root by rerun_report/supp_report.R (see the repository README).
# Inference classes keep their result-file values; rmd_class_label() gives the display wording.
#
# The file also keeps layouts that the current manuscript and SI do not use: Table 5, the
# claim table, the runtime-definitions table and the realized design cells. Table 5 combines
# the worst point-accuracy category across scenarios (categories.csv Point_Accuracy), the PD6
# inference class per scenario (Category) with its attribution label (Attribution) and the
# finite-B mark (FiniteB_Mark), and the compute tier (empirical.csv Compute_Tier,
# Tier_Borderline). Nothing is filled by method name.
# =============================================================================

RMD_PA_ORDER <- c(A = 1L, B = 2L, C = 3L)
RMD_CLASS_SHORT <- c("Calibrated" = "Met both criteria", "Conservative" = "Conservative",
                     "Anti-conservative" = "Anti-conservative")
# Display name of an inference class: the result files' passing class "Calibrated" reads "Met both criteria".
rmd_class_label <- function(cat) { out <- unname(RMD_CLASS_SHORT[cat]); ifelse(is.na(out), cat, out) }

# One class cell: "Anti-conservative (SE)", with a dagger for the finite-B mark.
rmd_class_cell <- function(cat, lab, fb, latex = TRUE) {
  dag <- if (latex) "$^\\dagger$" else "+"
  lab <- ifelse(is.na(lab) | !nzchar(lab), "", paste0(" (", lab, ")"))
  out <- ifelse(is.na(cat), "--", paste0(rmd_class_label(cat), ifelse(cat == "Calibrated", "", lab)))
  paste0(out, ifelse(fb %in% c(TRUE, "TRUE"), dag, ""))
}

# ---- Table 5 (not used by the current manuscript) ---------------------------------------------------

rmd_table5_data <- function(rpt) {
  cg <- rmd_read(rpt, "categories")
  em <- rmd_read(rpt, "empirical")
  if (is.null(cg) || is.null(em)) return(NULL)
  pipes <- RMD_ADJUSTED
  sc <- names(RMD_SCENARIOS)
  rows <- lapply(pipes, function(p) {
    x <- cg[cg$Pipeline == p, , drop = FALSE]
    x <- x[match(sc, x$Scenario), , drop = FALSE]
    pa <- x$Point_Accuracy
    worst <- if (all(is.na(pa))) NA_character_ else names(RMD_PA_ORDER)[max(RMD_PA_ORDER[pa], na.rm = TRUE)]
    wb <- any(x$Point_Borderline[!is.na(pa) & pa == worst] %in% c(TRUE, "TRUE"))
    e <- em[em$Pipeline == p, , drop = FALSE]
    data.frame(Pipeline = p, Name = rmd_name(p), Worst_PA = worst, Worst_PA_Borderline = wb,
               PA_higher = pa[1], PA_lowerExp = pa[2], PA_lowerOut = pa[3],
               Class_higher = x$Category[1], Class_lowerExp = x$Category[2], Class_lowerOut = x$Category[3],
               Label_higher = x$Attribution[1], Label_lowerExp = x$Attribution[2], Label_lowerOut = x$Attribution[3],
               FB_higher = x$FiniteB_Mark[1], FB_lowerExp = x$FiniteB_Mark[2], FB_lowerOut = x$FiniteB_Mark[3],
               D6_higher = x$Cov_type6_Diff[1], D6_lowerExp = x$Cov_type6_Diff[2], D6_lowerOut = x$Cov_type6_Diff[3],
               D6M_higher = x$Cov_type6_Diff_MCSE[1], D6M_lowerExp = x$Cov_type6_Diff_MCSE[2],
               D6M_lowerOut = x$Cov_type6_Diff_MCSE[3],
               C6_higher = x$Cov_Own_type6[1], C6_lowerExp = x$Cov_Own_type6[2], C6_lowerOut = x$Cov_Own_type6[3],
               Tier = if (nrow(e)) e$Compute_Tier[1] else NA_character_,
               Tier_Borderline = if (nrow(e)) e$Tier_Borderline[1] %in% c(TRUE, "TRUE") else FALSE,
               Time_sec = if (nrow(e)) suppressWarnings(as.numeric(e$Pipeline_Time_sec[1])) else NA_real_,
               stringsAsFactors = FALSE)
  })
  d <- do.call(rbind, rows)
  st <- if (rmd_is_interim(rmd_status(cg)) || rmd_is_interim(rmd_status(em))) "INTERIM" else rmd_status(cg)
  attr(d, "status") <- st
  d
}

rmd_table5 <- function(rpt, latex = knitr::is_latex_output()) {
  d <- rmd_table5_data(rpt)
  if (is.null(d)) return(knitr::asis_output(rmd_placeholder(rpt, "Table 5")))
  st <- rmd_status(d)
  star <- if (latex) "$^*$" else "*"
  cell <- function(s) rmd_class_cell(d[[paste0("Class_", s)]], d[[paste0("Label_", s)]], d[[paste0("FB_", s)]], latex)
  tab <- data.frame(
    Pipeline = d$Name,
    PA = paste0(d$Worst_PA, ifelse(d$Worst_PA_Borderline, star, "")),
    PAs = paste(d$PA_higher, d$PA_lowerExp, d$PA_lowerOut, sep = " / "),
    C1 = cell("higher"), C2 = cell("lowerExp"), C3 = cell("lowerOut"),
    Tier = paste0(d$Tier, ifelse(d$Tier_Borderline, star, ""), " (", rmd_time(d$Time_sec), ")"),
    stringsAsFactors = FALSE)
  cn <- c("Pipeline", "Worst point accuracy", "Point accuracy by scenario",
          "Inference: higher prevalence", "Inference: lower exposure prevalence",
          "Inference: lower outcome prevalence", "Compute tier (single-core time)")
  le <- if (latex) "$\\le$" else "≤"
  pa_rule <- if (latex) paste0("A if $|\\text{bias}| \\le 0.10\\,|\\text{crude bias}|$ and RMSE ",
                               "$\\le 1.25 \\times$ the median adjusted RMSE of the scenario; B if $\\le 0.50$ and $\\le 2$; ") else
    paste0("A if |bias| ", le, " 0.10 |crude bias| and RMSE ", le, " 1.25 times the median adjusted RMSE of the ",
           "scenario; B if ", le, " 0.50 and ", le, " 2; ")
  cap <- rmd_caption(paste0(
    "Practical guidance for each adjusted pipeline, derived from Table 3 and Table 4 by the rules of Web Appendix C, ",
    "never by method name. Point accuracy: ", pa_rule,
    "C otherwise; ",
    "the worst category over the three scenarios is shown first, then the category in each scenario (higher / ",
    "lower exposure / lower outcome prevalence). Inference: met both criteria, conservative or anti-conservative from ",
    "2-MCSE bands around 95\\% intended-interval coverage and around zero relative error in model SE; for a conservative or anti-conservative class, a diagnostic label is ",
    "in parentheses (SE: relative error in model SE outside its band; bias: coverage fails while bias-eliminated coverage does ",
    "not; both; neither). These labels summarize diagnostics, not established mechanisms. Compute tier: fast, under 60 s; moderate, 60 s to under 1 h; slow, 1 h or more ",
    "(Table 4). The guidance applies to this null, outcome-dominated design (Limitations)."), st)
  fb <- which(d$FB_higher %in% c(TRUE, "TRUE") | d$FB_lowerExp %in% c(TRUE, "TRUE") | d$FB_lowerOut %in% c(TRUE, "TRUE"))
  notes <- character(0)
  if (length(fb)) {
    parts <- unlist(lapply(fb, function(i) {
      unlist(lapply(names(RMD_SCENARIOS), function(s) {
        if (!(d[[paste0("FB_", s)]][i] %in% c(TRUE, "TRUE"))) return(NULL)
        sprintf("%s, %s scenario: type-6 coverage %s\\%%, %s points above intended-interval coverage (MCSE %s)", d$Name[i],
                tolower(RMD_SCENARIOS[[s]]), rmd_num(d[[paste0("C6_", s)]][i], 1),
                rmd_num(d[[paste0("D6_", s)]][i], 1), rmd_num(d[[paste0("D6M_", s)]][i], 2))
      }))
    }))
    notes <- c(notes, paste0(
      if (latex) "$^\\dagger$ " else "+ ",
      "Intended-interval coverage fell below the 2-MCSE band around 95\\%, while the type-6 interval from the same ",
      "200 draws fell within it: ", rmd_list(parts),
      ". That part of the shortfall comes from the type-7 endpoint convention with B = 200 (expected content ",
      "about 94.1\\%). This identifies an endpoint contribution only and does not show that the method ",
      "met both criteria; read it with relative error in model SE and bias-eliminated coverage (Table S2)."))
  }
  if (any(d$Tier_Borderline) || any(d$Worst_PA_Borderline))
    notes <- c(notes, paste0(star, " Borderline: within a factor of 2 of a compute-tier cut point, or a 2-MCSE ",
                             "band crossing a point-accuracy cut point; the point value decides."))
  if (!latex) return(knitr::kable(tab, format = "pipe", col.names = cn,
                                  caption = rmd_plain(paste(cap, paste(notes, collapse = " ")))))
  k <- kableExtra::kbl(tab, format = "latex", booktabs = TRUE, linesep = "", escape = FALSE, col.names = cn,
                       caption = cap, align = c("l", "c", "c", "l", "l", "l", "l"))
  k <- kableExtra::kable_styling(k, latex_options = "hold_position", full_width = FALSE, font_size = 7)
  k <- kableExtra::column_spec(k, 1, width = "2.3cm")
  k <- kableExtra::column_spec(k, 2:3, width = "1.3cm")
  k <- kableExtra::column_spec(k, 4:6, width = "2.4cm")
  k <- kableExtra::column_spec(k, 7, width = "2.1cm")
  k <- kableExtra::row_spec(k, 0, background = "#E8ECF0")
  rmd_footnote(k, notes)
}

# ---- SI Table S7: inference diagnostics ---------------------------------------------------------------

# Function name retained for compatibility with the established reporting layer.
rmd_tableS10 <- function(rpt, latex = knitr::is_latex_output()) {
  cg <- rmd_read(rpt, "categories")
  if (is.null(cg)) return(NULL)
  st <- rmd_status(cg)
  rows <- list(); groups <- list(); n0 <- 0
  for (s in names(RMD_SCENARIOS)) {
    x <- cg[cg$Scenario == s, , drop = FALSE]
    x <- x[order(match(x$Pipeline, RMD_PIPES$Pipeline)), , drop = FALSE]
    r <- data.frame(
      Pipeline = rmd_name(x$Pipeline),
      Own = rmd_class_cell(x$Category, x$Attribution, x$FiniteB_Mark, latex),
      Wald = ifelse(is.na(x$Category_Wald), "--", rmd_class_label(x$Category_Wald)),
      T6 = ifelse(is.na(x$Category_type6), "--", rmd_class_label(x$Category_type6)),
      BE = rmd_pm(x$Cov_BE_Diff, x$Cov_BE_Diff_MCSE, 1),
      stringsAsFactors = FALSE)
    rows[[s]] <- r
    groups[[s]] <- (n0 + 1):(n0 + nrow(r)); n0 <- n0 + nrow(r)
  }
  tab <- do.call(rbind, rows)
  cn <- c("Method", "Class, specified confidence interval (diagnostic label)", "Class, Wald interval",
          "Class, type-6 interval", "Bias-eliminated minus specified-interval coverage (MCSE)")
  cap <- rmd_caption(paste0(
    "Inference diagnostics by scenario (rules: Web Appendix C). Classes (study-defined): met both criteria, ",
    "conservative or anti-conservative against 95\\% coverage and zero relative error in model SE, each with 2-MCSE bands. ",
    "The class based on the specified interval is used in the text. Parenthetical labels summarize diagnostics, not established causes. The dagger ",
    "($^\\dagger$) marks sensitivity to the percentile convention, explained in the Table S7 note; ",
    "the type-6 class applies to bootstrap methods only. The coverage difference is in ",
    "percentage points, with its MCSE."), st)
  if (!latex) return(knitr::kable(cbind(Scenario = rep(unname(RMD_SCENARIOS), vapply(groups, length, 0)), tab),
                                  format = "pipe", col.names = rmd_plain(c("Scenario", cn)), caption = rmd_plain(cap)))
  k <- kableExtra::kbl(tab, format = "latex", booktabs = TRUE, linesep = "", longtable = TRUE, escape = FALSE,
                       align = c("l", "l", "l", "l", "r"), col.names = cn, caption = cap,
                       row.names = FALSE)
  k <- kableExtra::kable_styling(k, latex_options = "repeat_header", font_size = 8,
                               repeat_header_method = "replace",
                               repeat_header_text = "Inference diagnostics (continued)")
  for (i in seq_along(groups)) k <- kableExtra::pack_rows(k, RMD_SCENARIOS[[i]], min(groups[[i]]), max(groups[[i]]), indent = FALSE)
  if (length(groups[["lowerExp"]])) k <- kableExtra::row_spec(k, max(groups[["lowerExp"]]), extra_latex_after = "\\pagebreak")
  for (i in seq_len(5)) k <- kableExtra::column_spec(k, i, width = c("2.8cm", "3.6cm", "2.5cm", "2.5cm", "3.5cm")[i])
  k <- kableExtra::row_spec(k, 0, background = "#E8ECF0")
  knitr::asis_output(paste0("\\begingroup\n", as.character(rmd_landscape(k, pad = "3pt", wrap = FALSE)), "\n\\endgroup\n"))
}

# ---- SI Table S9: SA7, the submitted (2025) HAL specification on the same replicates ------------------

rmd_tableS13 <- function(rpt, latex = knitr::is_latex_output()) {
  s7 <- rmd_read(rpt, "sa7_hal2025")
  if (is.null(s7)) return(NULL)
  st <- rmd_status(s7)
  s7 <- s7[order(match(s7$Scenario, names(RMD_SCENARIOS)), s7$Estimator), , drop = FALSE]
  n <- function(k) suppressWarnings(as.numeric(s7[[k]]))
  tab <- data.frame(
    Scenario = unname(RMD_SCENARIOS[s7$Scenario]),
    Estimator = ifelse(s7$Estimator == "TMLE", "HAL-TMLE", "HAL-Gcomp"),
    n = rmd_int(n("n")),
    Bias = paste(rmd_pm(1e3 * n("Current_Bias"), 1e3 * n("Current_Bias_MCSE"), 2), "/",
                 rmd_pm(1e3 * n("Spec2025_Bias"), 1e3 * n("Spec2025_Bias_MCSE"), 2)),
    EmpSE = paste(rmd_num(1e3 * n("Current_EmpSE"), 2), "/", rmd_num(1e3 * n("Spec2025_EmpSE"), 2)),
    Zero = paste(rmd_num(n("Current_Exactly_Zero_pct"), 1), "/", rmd_pm(n("Spec2025_Exactly_Zero_pct"), n("Spec2025_Exactly_Zero_MCSE"), 1)),
    RelErr = ifelse(is.finite(n("Current_RelErr_ModSE_pct")),
                    paste(rmd_num(n("Current_RelErr_ModSE_pct"), 1), "/", rmd_num(n("Spec2025_RelErr_ModSE_pct"), 1)), "--"),
    CovW = ifelse(is.finite(n("Current_Cov_Wald")),
                  paste(rmd_num(n("Current_Cov_Wald"), 1), "/", rmd_num(n("Spec2025_Cov_Wald"), 1)), "--"),
    stringsAsFactors = FALSE)
  cn <- c("Scenario", "Method", "n", "Bias (MCSE), $\\times 10^{-3}$", "Empirical SE, $\\times 10^{-3}$",
          "Estimates exactly 0 (\\%)", "Relative error in model SE (\\%)", "Wald coverage (\\%)")
  cap <- rmd_caption(paste0(
    "Sensitivity to penalizing treatment in the HAL outcome model. Values are shown as treatment unpenalized / ",
    "treatment penalized, on the same replicates of each scenario's common set. With treatment penalized, ",
    "G-computation provides a point estimate only, without a bootstrap; TMLE provides a point estimate and ",
    "influence-curve SE. Under the null design an estimate of exactly 0 has zero error, so the lower bias and ",
    "empirical SE with treatment penalized reflect shrinkage to a null truth; this design cannot assess ",
    "attenuation of a nonzero effect."), st)
  if (!latex) return(knitr::kable(tab, format = "pipe", col.names = rmd_plain(cn), caption = rmd_plain(cap)))
  k <- kableExtra::kbl(tab, format = "latex", booktabs = TRUE, linesep = "", escape = FALSE, col.names = cn,
                       caption = cap, align = c("l", "l", "r", "r", "r", "r", "r", "r"))
  k <- kableExtra::kable_styling(k, latex_options = "hold_position", full_width = FALSE, font_size = 8.5)
  k <- kableExtra::column_spec(k, 1, width = "2.6cm")
  k <- kableExtra::row_spec(k, 0, background = "#E8ECF0")
  k
}

# ---- report_supp reader ----------------------------------------------------------------------------------

# Read one table written by rerun_report/supp_report.R into <root>/report_supp/. NULL when absent.
# Its status is FINAL only when supp_info.txt exists and every row says FINAL (supp_report.R refuses to
# run on a report that is not FINAL).
rmd_supp_read <- function(root, name) {
  if (is.null(root) || length(root) != 1 || is.na(root) || !nzchar(root)) return(NULL)
  dir <- file.path(root, "report_supp")
  f <- file.path(dir, paste0(name, ".csv"))
  if (!file.exists(f) || !file.exists(file.path(dir, "supp_info.txt"))) return(NULL)
  d <- utils::read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
  attr(d, "status") <- if (nrow(d) > 0 && "Status" %in% names(d) && all(d$Status == "FINAL")) "FINAL" else "INTERIM"
  attr(d, "file") <- f
  d
}

# Escape plain text for a LaTeX cell (escape = FALSE tables).
rmd_esc <- function(x, latex = TRUE) {
  if (!latex) return(x)
  x <- gsub("\\", "\\textbackslash{}", x, fixed = TRUE)
  for (ch in c("%", "&", "#", "_", "$")) x <- gsub(ch, paste0("\\", ch), x, fixed = TRUE)
  x <- gsub("|", "\\textbar{}", x, fixed = TRUE)
  x <- gsub("<=", "$\\le$", x, fixed = TRUE)
  x <- gsub(">=", "$\\ge$", x, fixed = TRUE)
  x
}

# ---- Claim table (not used by the current SI) -----------------------------------------------------------

# Reader-facing wording for the claim table: internal labels and column names of claims.csv are mapped to
# the terms the SI defines (Web Appendix C); submitted pipeline and scenario names get the revised names in
# brackets. claims.csv itself is unchanged. Order matters (longer patterns first).
# Replace every key of `map` in one pass (longest key first), so text inserted by one replacement is never
# matched again (for example "CV-LASSO-TMLE" inside a bracket must not receive a second bracket). A key
# matches only when not preceded by a letter, digit, hyphen or underscore.
rmd_map_once <- function(x, map) {
  keys <- names(map)[order(-nchar(names(map)))]
  esc <- function(s) gsub("([][{}()+*^$|\\\\.?/-])", "\\\\\\1", s, perl = TRUE)
  rx <- paste0("(?<![A-Za-z0-9_-])(", paste(vapply(keys, esc, ""), collapse = "|"), ")")
  vapply(x, function(s) {
    if (is.na(s)) return(s)
    m <- gregexpr(rx, s, perl = TRUE)[[1]]
    if (m[1] == -1) return(s)
    len <- attr(m, "match.length"); out <- ""; pos <- 1
    for (i in seq_along(m)) {
      out <- paste0(out, substr(s, pos, m[i] - 1), map[[substr(s, m[i], m[i] + len[i] - 1)]])
      pos <- m[i] + len[i]
    }
    paste0(out, substr(s, pos, nchar(s)))
  }, "", USE.NAMES = FALSE)
}

rmd_rule_disp <- function(x) {
  map <- c("(PD7)" = "(paired comparison beyond 2 MCSEs, Web Appendix C)",
           "in the same PD6 category" = "in the same inference class",
           "changed by design: no working model is correctly specified" =
             "changed by design: no working model is correctly specified (Limitations; Table S5)",
           ", on C" = ", on the common set",
           "HAL_GCOMP_2025spec" = "submitted-specification HAL G-computation",
           "HAL_GCOMP" = "HAL-Gcomp", "HAL_TMLE" = "HAL-TMLE", "OAL_IPTW" = "OAL-IPTW",
           "LASSO_IPTW" = "Screen-IPTW", "LASSO_TMLE" = "Screen-TMLE",
           "|Bias_2025spec|" = "|bias| of the submitted HAL specification",
           "the 2025-spec G-computation" = "the submitted-specification HAL G-computation",
           "|Bias_crude|" = "|crude bias|",
           "RelErr_ModSE_pct" = "relative error in model SE",
           "Cov_Wald" = "Wald coverage",
           "Computation_Time_sec (2025 definition)" = "runtime under the submitted definition (Table S12)",
           "tiers from Computation_Time_sec" = "tiers from the submitted runtime definition (Table S12)",
           "Computation_Time_sec" = "runtime under the submitted definition",
           "median max_weight" = "median largest weight",
           "min(ess_treated, ess_control)" = "smaller-arm ESS",
           "min(ESS treated, ESS control)" = "smaller-arm ESS",
           "more in lowerExp than higher" = "more at lower exposure prevalence than at higher prevalence",
           "in lowerExp and lowerOut" = "at lower exposure and lower outcome prevalence",
           "lowerExp and lowerOut" = "lower exposure and lower outcome prevalence",
           "each C3 pipeline" = "each pipeline named in C3",
           "lowerExp" = "lower exposure prevalence", "lowerOut" = "lower outcome prevalence",
           "in higher" = "at higher prevalence", "than higher" = "than at higher prevalence")
  rmd_map_once(x, map)
}
rmd_claim_disp <- function(x) {
  map <- c("Rare exposure" = "\"Rare exposure\" [lower exposure prevalence]",
           "rare exposure" = "\"rare exposure\" [lower exposure prevalence]",
           "rare scenarios" = "\"rare\" scenarios [lower exposure and lower outcome prevalence]",
           "LASSO-IPTW" = "LASSO-IPTW [Screen-IPTW]",
           "Standard TMLE" = "Standard TMLE [CV-LASSO-TMLE]",
           "LASSO-TMLE" = "LASSO-TMLE [Screen-TMLE]",
           "C-TMLE" = "C-TMLE [Collab-LASSO-TMLE]",
           "HAL G-computation" = "HAL G-computation [HAL-Gcomp]",
           "RelErr" = "relative error of the SE")
  rmd_map_once(x, map)
}

rmd_tableS11 <- function(root, latex = knitr::is_latex_output()) {
  d <- rmd_supp_read(root, "claims")
  if (is.null(d)) return(NULL)
  st <- rmd_status(d)
  vo <- ifelse(is.na(d$Verdict_Own) | !nzchar(d$Verdict_Own), "--", d$Verdict_Own)
  tab <- data.frame(Part = rmd_esc(d$Part, latex), Claim = rmd_esc(rmd_claim_disp(d$Claim_2025), latex),
                    Rule = rmd_esc(rmd_rule_disp(d$Rule), latex),
                    Verdict = d$Verdict, Own = vo, stringsAsFactors = FALSE)
  cn <- c("Claim", "Submitted claim", "Held if", "Verdict", "Verdict, intended interval")
  cap <- rmd_caption(paste0(
    "Headline claims of the submitted version and their tests on the corrected re-run (rules: Web Appendix C). ",
    "Each claim, or each part where the rule has parts, is held, changed (the submitted statement does not hold ",
    "for the re-run), not testable, or changed by design (C20: the submitted passage is replaced, not tested). ",
    "Submitted claims keep the submitted wording, with the submitted scenario labels in quotation marks and the ",
    "revised pipeline and scenario names in brackets. Where coverage enters a rule, the verdict uses the class from Wald coverage, ",
    "the coverage the submitted version reported, and the intended-interval verdict is shown beside it. Under the null ",
    "design the submitted HAL specification's exact-zero estimates have zero error, so its rows (2025spec) say ",
    "nothing about accuracy (Table S11). Runtime claims use the submitted runtime definition (Table S12). ",
    "Changed verdicts were expected: the submitted results came from a defective generator, and the HAL ",
    "pipelines also changed. The numbers behind each verdict are in Tables 3, 4, ",
    "5, S2, S4, S8, S11 and S12. A held verdict means that the submitted statement passes its rule in this design, ",
    "not that the revised manuscript repeats it as advice; the revised Discussion names no fast default (C12c)."), st)
  # Where a rule's wording admits another reading, claims.csv Reading_Note gives the reading used and
  # the other reading's verdict (supp_report.R).
  has <- if ("Reading_Note" %in% names(d)) !is.na(d$Reading_Note) & nzchar(d$Reading_Note) else logical(nrow(d))
  notes <- if (any(has)) paste0(d$Part[has], ": ", d$Reading_Note[has]) else character(0)
  # C19 tests only the descriptive part of the submitted sentence; the causal attribution was removed.
  if ("C19" %in% d$Part)
    notes <- c(notes, paste0("C19: the rule tests only the descriptive part of the claim, whether the untruncated ",
                             "OAL-IPTW and GLiDeR-AIPW weights were less extreme than those of both truncated Screen ",
                             "PS models (Web Appendix D); it does not test whether selection rather than truncation ",
                             "caused the difference, and the revised text makes no such attribution."))
  if (!latex) return(knitr::kable(tab, format = "pipe", col.names = cn,
                                  caption = rmd_plain(paste(c(cap, notes), collapse = " "))))
  notes <- rmd_esc(notes, latex)
  k <- kableExtra::kbl(tab, format = "latex", booktabs = TRUE, linesep = "", longtable = TRUE, escape = FALSE,
                       col.names = cn, caption = cap, align = c("l", "l", "l", "l", "l"))
  k <- kableExtra::kable_styling(k, latex_options = "repeat_header", font_size = 6.5)
  k <- kableExtra::column_spec(k, 1, width = "1.5cm")
  k <- kableExtra::column_spec(k, 2, width = "5.6cm")
  k <- kableExtra::column_spec(k, 3, width = "9.0cm")
  k <- kableExtra::column_spec(k, 4:5, width = "1.6cm")
  k <- kableExtra::row_spec(k, 0, background = "#E8ECF0")
  k <- rmd_footnote(k, notes)
  rmd_landscape(k, pad = "4pt", wrap = FALSE)
}

# ---- SI Table S8: alternative TMLE targeting step ---------------------------------------------------------

rmd_tableS12 <- function(root, latex = knitr::is_latex_output()) {
  d <- rmd_supp_read(root, "sa6_tmle_alt_target")
  if (is.null(d)) return(NULL)
  st <- rmd_status(d)
  d <- d[order(match(d$Scenario, names(RMD_SCENARIOS)), match(d$Pipeline, RMD_PIPES$Pipeline)), , drop = FALSE]
  n <- function(k) suppressWarnings(as.numeric(d[[k]]))
  tab <- data.frame(
    Pipeline = rmd_name(d$Pipeline),
    Bias = paste(rmd_num(1e3 * n("Primary_Bias"), 2), "/", rmd_num(1e3 * n("Alt_Bias"), 2)),
    Diff = rmd_pm(1e3 * n("Diff_Bias_Alt_minus_Primary"), 1e3 * n("Diff_Bias_MCSE"), 3),
    MaxD = rmd_num(1e3 * n("MaxAbs_Diff_Estimate"), 2),
    EmpSE = paste(rmd_num(1e3 * n("Primary_EmpSE"), 2), "/", rmd_num(1e3 * n("Alt_EmpSE"), 2)),
    RelErr = paste(rmd_num(n("Primary_RelErr_ModSE_pct"), 1), "/", rmd_num(n("Alt_RelErr_ModSE_pct"), 1)),
    Cov = paste(rmd_num(n("Primary_Cov_Wald"), 1), "/", rmd_num(n("Alt_Cov_Wald"), 1)),
    Class = paste(rmd_class_label(d$Primary_Category_Wald), "/", rmd_class_label(d$Alt_Category_Wald)),
    stringsAsFactors = FALSE)
  groups <- lapply(names(RMD_SCENARIOS), function(s) which(d$Scenario == s))
  cn <- c("Method", "Bias, $\\times 10^{-3}$", "Difference in bias (MCSE), $\\times 10^{-3}$",
          "Largest per-replicate difference, $\\times 10^{-3}$", "Empirical SE, $\\times 10^{-3}$",
          "Relative error in model SE (\\%)", "Wald coverage (\\%)", "Inference class (Wald)")
  cap <- rmd_caption(paste0(
    "Sensitivity of the TMLE methods to the choice of targeting step. The primary analysis used weighted-regression ",
    "targeting (target.gwt = TRUE, the tmle 2.0.1.1 default) and the alternative used the clever-covariate update ",
    "(the tmle 2.1.1 default). Both used each scenario's common set. Differences are alternative minus primary, ",
    "with paired MCSEs. The alternative's interval is its estimate $\\pm 1.96$ SE."), st)
  if (!latex) return(knitr::kable(cbind(Scenario = unname(RMD_SCENARIOS[d$Scenario]), tab), format = "pipe",
                                  col.names = rmd_plain(c("Scenario", cn)), caption = rmd_plain(cap)))
  k <- kableExtra::kbl(tab, format = "latex", booktabs = TRUE, linesep = "", escape = FALSE, col.names = cn,
                       caption = cap, align = c("l", rep("r", 6), "l"))
  k <- kableExtra::kable_styling(k, latex_options = "HOLD_position", full_width = FALSE, font_size = 7)
  for (i in seq_along(groups)) if (length(groups[[i]]))
    k <- kableExtra::pack_rows(k, RMD_SCENARIOS[[i]], min(groups[[i]]), max(groups[[i]]), indent = FALSE)
  k <- kableExtra::column_spec(k, 1, width = "2.4cm")
  k <- kableExtra::column_spec(k, 2:7, width = "1.35cm")
  k <- kableExtra::column_spec(k, 8, width = "2.6cm")
  k <- kableExtra::row_spec(k, 0, background = "#E8ECF0")
  k
}

# ---- Runtime-definitions table (not used by the current SI) ---------------------------------------------

rmd_tableS14 <- function(root, latex = knitr::is_latex_output()) {
  d <- rmd_supp_read(root, "sa9_runtime_2025def")
  if (is.null(d)) return(NULL)
  st <- rmd_status(d)
  d <- d[order(d$Pipeline_Order), , drop = FALSE]
  n <- function(k) suppressWarnings(as.numeric(d[[k]]))
  star <- if (latex) "$^*$" else "*"
  bd <- function(b) ifelse(b %in% c(TRUE, "TRUE"), star, "")
  ref <- d$Role != "adjusted"
  tab <- data.frame(
    Pipeline = ifelse(!ref, rmd_name(d$Pipeline), paste(rmd_name(d$Pipeline), "(reference)")),
    Pipe = paste0(rmd_time(n("Pipeline_Time_sec")), ifelse(ref, "", paste0(" (", d$Tier_Pipeline, bd(d$Borderline_Pipeline), ")"))),
    Est = paste0(rmd_time(n("Computation_Time_sec")), ifelse(ref, "", paste0(" (", d$Tier_2025def, bd(d$Borderline_2025def), ")"))),
    S1 = rmd_time(n("Sim_Median_Time_sec_higher")), S2 = rmd_time(n("Sim_Median_Time_sec_lowerExp")),
    S3 = rmd_time(n("Sim_Median_Time_sec_lowerOut")),
    stringsAsFactors = FALSE)
  cn <- c("Pipeline", "Whole pipeline, empirical (tier)", "Submitted definition, empirical (tier)",
          "Simulation median: higher", "Simulation median: lower exposure", "Simulation median: lower outcome")
  cap <- rmd_caption(paste0(
    "Runtimes under three definitions. Whole pipeline: single-core wall-clock time of the complete pipeline in ",
    "the empirical analysis, including selection fits shared with other pipelines (Table 4; compute tiers). ",
    "Submitted definition: the same run's recorded computation time, which for the Screen, CV-LASSO-TMLE and ",
    "Collab-LASSO-TMLE pipelines covers the estimator step only, as in the submitted Table 4; for the others it ",
    "equals the whole pipeline. Simulation median: median recorded time per replicate, with up to 31 replicates ",
    "sharing a node, so not used to compare pipelines; the four Screen pipelines ran as one suite per replicate, as ",
    "did CV-LASSO-TMLE and Collab-LASSO-TMLE, so their rows repeat the suite's time. The crude reference row has ",
    "no tier. Tiers: fast, under 60 s; moderate, 60 s to under 1 h; slow, ",
    "1 h or more; ", star, " within a factor of 2 of a cut point."), st)
  if (!latex) return(knitr::kable(tab, format = "pipe", col.names = rmd_plain(cn), caption = rmd_plain(cap)))
  k <- kableExtra::kbl(tab, format = "latex", booktabs = TRUE, linesep = "", escape = FALSE, col.names = cn,
                       caption = cap, align = c("l", rep("r", 5)))
  k <- kableExtra::kable_styling(k, latex_options = "hold_position", full_width = FALSE, font_size = 7)
  k <- kableExtra::column_spec(k, 1, width = "2.8cm")
  k <- kableExtra::column_spec(k, 2:3, width = "2.6cm")
  k <- kableExtra::column_spec(k, 4:6, width = "1.8cm")
  k <- kableExtra::row_spec(k, 0, background = "#E8ECF0")
  k
}

# ---- Realized design cells (report_supp/tableS8_realized.csv; not used by the current SI) -----------------

# Value_Text of one realized Table S8 row (Row_No as in the table) for scenario s, from
# report_supp/tableS8_realized.csv (the "(cell)" summary row for the per-PS-model rows).
rmd_s8_cell <- function(root, s, row_no) {
  d <- rmd_supp_read(root, "tableS8_realized")
  if (is.null(d)) return("[NEW: run supp_report.R]")
  x <- d[d$Scenario == s & d$Row_No == row_no & (is.na(d$PS_model) | d$PS_model %in% c("", "(cell)")), , drop = FALSE]
  if (nrow(x) != 1 || is.na(x$Value_Text) || !nzchar(x$Value_Text)) return("[NEW: run supp_report.R]")
  x$Value_Text
}
