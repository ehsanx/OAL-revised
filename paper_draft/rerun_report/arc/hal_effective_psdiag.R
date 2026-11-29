# =============================================================================
# hal_effective_psdiag.R -- HAL's effective (post-bound) propensity diagnostics
# for the paper-side reporting layer.
#
#   Rscript hal_effective_psdiag.R <bundle_root> [<out_file>] [--allow-partial]
#                                  [--accept-recorded-failures] [--scenarios=a,b]
#
# Run on one core after the final collect. The repository README describes the inputs.
# This script uses base R to compute post-bound diagnostics from saved HAL fits. For each HAL
# replicate it joins the saved propensity predictions (extras$g1W of
# results/raw/hal/<s>/rep_NNNN.rds, rounded to 8 digits by store_prob()) to the
# exposure column of the SAME replicate's data file (data/sim/<s>/data_<r>.rds),
# applies the bound exactly as tmle 2.1.1 applies it inside tmle(), and writes
# one row per replicate.
#
# The bound (tmle 2.1.1, checked in the installed source):
#   gbound    <- 5 / sqrt(sum(Delta)) / log(sum(Delta))   # Delta = 1: n = rows
#   g$bound   <- c(gbound, 1)                              # binary A
#   g1W.total <- .bound(g1W, g$bound)                      # treated: 1/g1W.total
#   g0W.total <- .bound(1 - g1W, g$bound)                  # controls: 1/g0W.total
# with .bound(x, b) clipping x to [min(b), max(b)]. With n = 4500, b = 0.008861
# and 1/b = 112.857. These bounded values are the weights tmle() uses: with
# target.gwt = TRUE (m_hal.R, utils.R run_tmle) A/g1W.total + (1-A)/g0W.total
# enter the fluctuation as observation weights, and the influence curve uses
# the same g1W.total/g0W.total. tmle() keeps fit$g$g1W unbounded; m_hal.R
# summarizes that unbounded g1W in ps_diag, so this file adds the values after
# the bound.
#
# Output: a data.frame, default <bundle_root>/results/hal_effective_psdiag.rds,
# read by rr_read_inputs() in report_lib.R. Columns used by the reader:
#   scenario, Data_ID, ess_treated_eff, ess_control_eff
# and also written: max_weight_eff, frac_bounded_eff, plus
# the extra columns listed in DEFINITIONS below. Its "hal_effective_info"
# attribute records the status (COMPLETE, COMPLETE_RECORDED_FAILURES or
# PARTIAL), per-cell counts, the checks, the final collect's verdict and
# provenance. The reader uses the file only when that status is COMPLETE or
# COMPLETE_RECORDED_FAILURES and the file covers every replicate of C.
#
# What the bound changes. A weight changes only for a treated subject with
# g1W < b or a control with g1W > 1 - b (n_capped_treated, n_capped_control;
# a replicate has a capped weight exactly when ps_diag max_weight > 1/b).
# frac_bounded_eff is the share of subjects whose PS lies outside [b, 1 - b]
# in either arm, NOT the share of weights the bound changed: almost every
# subject with g1W < b is a control, whose weight 1/(1 - g1W) is untouched. In
# most replicates no weight is capped and ESS_eff equals the pre-bound ESS.
#
# Joins are verified, not assumed. A replicate is refused when:
#   - the data file's md5 differs from the rep file's meta$data_md5 or from
#     data/sim/<s>/manifest.rds (both are recorded at analysis time);
#   - mean(exposure) differs from the manifest's prev_A;
#   - the lengths differ, A is not 0/1, g1W is outside [0, 1], or NA;
#   - min(g1W | A = 1) or max(g1W | A = 0) differs from the stored ps_diag
#     (min_among_treated, max_among_control) by more than the 8-digit rounding.
# Any refusal: nothing is written, exit 1.
#
# Completeness: every expected HAL cell (each scenario with
# data/dgp/GATE_PASSED_<s>, as 04_collect.R decides) must hold rep_NNNN.rds
# for every replicate 1..n_sim (1000), and every gated scenario must be
# expected (--scenarios may not leave one out). Otherwise the run is PARTIAL
# and it refuses (exit 1), unless --allow-partial is given: then the status is
# PARTIAL, every row of an incomplete cell has cell_complete = FALSE, and the
# default output name is results/hal_effective_psdiag_PARTIAL.rds, which the
# reporting layer never reads (so a partial file cannot pass silently as the
# final one); a PARTIAL result is refused under the name
# hal_effective_psdiag.rds. The default name follows the status, not the flag:
# with --allow-partial and nothing partial, the file is COMPLETE and takes the
# name the layer reads.
#
# Recorded failures. A replicate that failed deterministically has a
# rep_NNNN.error.rds marker and no rep file (the final collect then exits 5).
# By default it leaves its cell incomplete. --accept-recorded-failures (as
# build_report.R's flag of the same name) counts each
# missing replicate WITH such a marker as accounted for: the status is then
# COMPLETE_RECORDED_FAILURES and the attribute lists them. A missing replicate
# without a marker still makes the cell incomplete.
#
# It writes only <out_file> (temporary copy ".<name>.<random>" in the same
# folder, read back, then renamed over it); it refuses an output inside
# results/raw, results/combined or data. It never touches anything else.
#
# Options:
#   --allow-partial      see above
#   --accept-recorded-failures   see above
#   --scenarios=a,b      override the expected scenarios (default: gated ones);
#                        leaving out a gated scenario makes the run PARTIAL
#   --n-sim=<n>          replicates per cell (default 1000); a value other than
#                        1000 needs HALEFF_ALLOW_TEST_NSIM=1 (toy tests only)
# Exit: 0 written (COMPLETE, COMPLETE_RECORDED_FAILURES, or PARTIAL with
# --allow-partial), 1 refused/error.
# =============================================================================

SCEN_ORDER <- c("higher", "lowerExp", "lowerOut", "nonnull")
ROUND_TOL <- 1e-8          # g1W is stored rounded to 8 digits (|error| <= 5e-9)
SOFT_TOL <- 1e-4           # pre-bound ESS recomputed from rounded g1W vs ps_diag (relative; reported only)

DEFINITIONS <- c(
  scenario = "scenario name",
  Data_ID = "replicate id (= meta$rep = manifest rep)",
  n = "rows of the replicate (= sum(Delta) in tmle())",
  n_treated = "sum(A == 1)", n_control = "sum(A == 0)",
  gbound = "b = 5 / (sqrt(n) * log(n))",
  ess_treated_eff = "Kish ESS of 1/pmax(g1W, b) among A == 1",
  ess_control_eff = "Kish ESS of 1/pmax(1 - g1W, b) among A == 0",
  min_ess_eff = "pmin(ess_treated_eff, ess_control_eff)",
  max_weight_eff = "max over subjects of the bounded weight (= min(max_weight, 1/b))",
  frac_bounded_eff = paste("share of subjects whose PS falls outside [b, 1 - b], either arm:",
                           "mean(g1W <= b + 1e-12) + mean(g1W >= 1 - b - 1e-12), as report_lib.R hal_effective();",
                           "not the share of weights the bound changed (a control with g1W < b keeps 1/(1 - g1W)):",
                           "see n_capped_treated, n_capped_control"),
  n_capped_treated = "sum(A == 1 & g1W < b): treated weights changed by the bound",
  n_capped_control = "sum(A == 0 & 1 - g1W < b): control weights changed by the bound",
  ess_treated_prebound = "Kish ESS of 1/g1W among A == 1 (stored, rounded g1W; cf. ps_diag ess_treated)",
  ess_control_prebound = "Kish ESS of 1/(1 - g1W) among A == 0 (cf. ps_diag ess_control)",
  max_weight_prebound = "max(ifelse(A == 1, 1/g1W, 1/(1 - g1W))) (cf. ps_diag max_weight)",
  hal_tmle_ok = "the HAL_TMLE row has a finite Estimate and SE and no Error",
  ps_diag_checked = "the stored ps_diag was present and matched (min_among_treated, max_among_control)",
  data_md5 = "md5 of data/sim/<s>/data_<r>.rds (= meta$data_md5 = manifest data_md5)",
  cell_complete = paste("the scenario's HAL cell had every replicate 1..n_sim when this file was written",
                        "(with --accept-recorded-failures: or a deterministic-failure marker for each missing one)"))

say <- function(...) { cat(format(Sys.time(), "[%Y-%m-%d %H:%M:%S] "), ..., "\n", sep = ""); flush(stdout()) }
die <- function(...) {
  cat("hal_effective_psdiag: REFUSED: ", ..., "\n", sep = "", file = stderr())
  cat("hal_effective_psdiag: REFUSED: ", ..., "\n", sep = "")
  quit(save = "no", status = 1)
}

# tmle 2.1.1's internal .bound(), verbatim
.bound <- function(x, bounds) {
  x[x > max(bounds)] <- max(bounds)
  x[x < min(bounds)] <- min(bounds)
  x
}
kish <- function(w) if (length(w)) sum(w)^2 / sum(w^2) else NA_real_

# The per-replicate values (same definitions as hal_effective() in report_lib.R)
effective_values <- function(g1W, A) {
  n <- length(g1W)
  b <- 5 / sqrt(n) / log(n)                       # tmle(): gbound with Delta = 1
  g1 <- .bound(g1W, c(b, 1))                      # g1W.total
  g0 <- .bound(1 - g1W, c(b, 1))                  # g0W.total
  w <- ifelse(A == 1, 1 / g1, 1 / g0)             # the weights tmle()'s clever covariate uses
  w_raw <- ifelse(A == 1, 1 / g1W, 1 / (1 - g1W))
  et <- kish(w[A == 1]); ec <- kish(w[A == 0])
  data.frame(n = n, n_treated = sum(A == 1), n_control = sum(A == 0), gbound = b,
             ess_treated_eff = et, ess_control_eff = ec, min_ess_eff = min(et, ec),
             max_weight_eff = max(w),
             frac_bounded_eff = mean(g1W <= b + 1e-12) + mean(g1W >= 1 - b - 1e-12),
             n_capped_treated = sum(A == 1 & g1W < b), n_capped_control = sum(A == 0 & (1 - g1W) < b),
             ess_treated_prebound = kish(w_raw[A == 1]), ess_control_prebound = kish(w_raw[A == 0]),
             max_weight_prebound = max(w_raw))
}

self_path <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grepl("^--file=", a)])
  if (length(f)) normalizePath(f[1], winslash = "/", mustWork = FALSE) else NA_character_
}

kv_read <- function(f) {
  x <- readLines(f, warn = FALSE)
  x <- x[grepl("=", x, fixed = TRUE)]
  stats::setNames(sub("^[^=]*=", "", x), sub("=.*$", "", x))
}

ids_txt <- function(x, k = 10L) {
  x <- sort(unique(x))
  if (!length(x)) return("")
  paste0(paste(utils::head(x, k), collapse = ","), if (length(x) > k) ",..." else "")
}

# ---- arguments ------------------------------------------------------------------------------
main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  flags <- args[grepl("^--", args)]
  pos <- args[!grepl("^--", args)]
  known <- grepl("^--allow-partial$|^--accept-recorded-failures$|^--n-sim=[0-9]+$|^--scenarios=[A-Za-z0-9_,]+$", flags)
  if (any(!known)) die("unknown option(s): ", paste(flags[!known], collapse = " "))
  if (length(pos) < 1 || length(pos) > 2) {
    die("usage: Rscript hal_effective_psdiag.R <bundle_root> [<out_file>] [--allow-partial] ",
        "[--accept-recorded-failures] [--scenarios=a,b]")
  }
  allow_partial <- "--allow-partial" %in% flags
  accept_rf <- "--accept-recorded-failures" %in% flags
  nf <- flags[grepl("^--n-sim=", flags)]
  n_sim <- if (length(nf)) as.integer(sub("^--n-sim=", "", nf[1])) else 1000L
  if (is.na(n_sim) || n_sim < 1) die("bad --n-sim")
  if (n_sim != 1000L && !identical(Sys.getenv("HALEFF_ALLOW_TEST_NSIM"), "1")) {
    die("--n-sim=", n_sim, " is for toy tests only (set HALEFF_ALLOW_TEST_NSIM=1); the campaign has 1000")
  }

  root <- normalizePath(pos[1], winslash = "/", mustWork = FALSE)
  if (!dir.exists(root)) die("bundle root not found: ", pos[1])
  hal_dir <- file.path(root, "results", "raw", "hal")
  if (!dir.exists(hal_dir)) die("no results/raw/hal under ", root, " (is this the bundle root?)")
  if (!dir.exists(file.path(root, "data", "sim"))) die("no data/sim under ", root, " (the data files exist only on Sockeye)")

  # expected scenarios: gated ones (04_collect.R lines 94-100), or --scenarios
  sf <- flags[grepl("^--scenarios=", flags)]
  gated <- sub("^GATE_PASSED_", "", list.files(file.path(root, "data", "dgp"), pattern = "^GATE_PASSED_"))
  scen <- if (length(sf)) strsplit(sub("^--scenarios=", "", sf[1]), ",")[[1]] else gated
  scen <- c(SCEN_ORDER[SCEN_ORDER %in% scen], sort(setdiff(scen, SCEN_ORDER)))
  if (!length(scen)) die("no expected scenario: no data/dgp/GATE_PASSED_<s> and no --scenarios")
  # a gated scenario left out by --scenarios: the reader expects every gated scenario, so the run is PARTIAL
  left_out <- setdiff(gated, scen)
  other <- setdiff(list.dirs(hal_dir, full.names = FALSE, recursive = FALSE), scen)
  if (length(other)) say("note: HAL folder(s) not expected and ignored: ", paste(other, collapse = ", "))

  say("hal_effective_psdiag: root ", root)
  say("expected HAL cells: ", paste(scen, collapse = ", "), "; n_sim = ", n_sim)
  if (length(left_out)) say("note: gated scenario(s) left out by --scenarios: ", paste(left_out, collapse = ", "),
                            " (the run is PARTIAL)")

  # ---- completeness (before reading anything large) -------------------------------------------
  # a missing replicate with a deterministic-failure marker (rep_NNNN.error.rds, no rep file) is
  # accounted for only with --accept-recorded-failures
  rf_ids <- list()
  cells <- do.call(rbind, lapply(scen, function(s) {
    d <- file.path(hal_dir, s)
    f <- if (dir.exists(d)) list.files(d, pattern = "^rep_[0-9]+[.]rds$") else character(0)
    ids <- as.integer(sub("^rep_([0-9]+)[.]rds$", "\\1", f))
    e <- if (dir.exists(d)) list.files(d, pattern = "^rep_[0-9]+[.]error[.]rds$") else character(0)
    eids <- setdiff(as.integer(sub("^rep_([0-9]+)[.]error[.]rds$", "\\1", e)), ids)
    miss <- setdiff(seq_len(n_sim), ids)
    marked <- intersect(miss, eids)
    accepted <- if (accept_rf) marked else integer(0)
    rf_ids[[s]] <<- sort(accepted)
    data.frame(scenario = s, expected = n_sim, files = length(ids), in_range = sum(ids %in% seq_len(n_sim)),
               missing = length(miss), first_missing = ids_txt(miss), error_markers = length(eids),
               missing_with_marker = length(marked), recorded_failures_accepted = length(accepted),
               complete = length(miss) == 0, accounted = length(setdiff(miss, accepted)) == 0,
               stringsAsFactors = FALSE)
  }))
  for (i in seq_len(nrow(cells))) {
    say(sprintf("  hal %-9s %4d of %d replicate files%s%s", cells$scenario[i], cells$in_range[i], n_sim,
                if (cells$complete[i]) "" else sprintf(" -- %d missing (first: %s)", cells$missing[i], cells$first_missing[i]),
                if (cells$missing_with_marker[i] > 0) sprintf("; %d of them with a deterministic-failure marker%s",
                                                              cells$missing_with_marker[i],
                                                              if (accept_rf) " (accepted)" else "") else ""))
  }
  incomplete <- !cells$accounted
  partial <- any(incomplete) || length(left_out) > 0
  rf_used <- !partial && any(cells$recorded_failures_accepted > 0)
  status <- if (partial) "PARTIAL" else if (rf_used) "COMPLETE_RECORDED_FAILURES" else "COMPLETE"
  if (partial && !allow_partial) {
    why <- character(0)
    if (any(incomplete)) {
      why <- c(why, paste0("HAL cell(s) with fewer than ", n_sim, " replicate files: ",
                           paste(sprintf("%s (%d of %d)", cells$scenario[incomplete], cells$in_range[incomplete], n_sim),
                                 collapse = ", "),
                           ". Run this after the final collect (exit 0, 18 cells complete)"))
      nm <- sum(cells$missing_with_marker[incomplete])
      if (nm > 0 && !accept_rf) {
        why <- c(why, paste0(nm, " missing replicate(s) have a deterministic-failure marker (rep_NNNN.error.rds; ",
                             "the final collect then exits 5): a complete result requires exit 0; counting them as ",
                             "accounted for needs --accept-recorded-failures, as build_report.R's"))
      }
    }
    if (length(left_out)) {
      why <- c(why, paste0("gated scenario(s) left out by --scenarios: ", paste(left_out, collapse = ", "),
                           "; the reporting layer reads every gated scenario"))
    }
    die(paste(why, collapse = ". "), ". Pass --allow-partial for a PARTIAL file ",
        "(results/hal_effective_psdiag_PARTIAL.rds, never read by the reporting layer).")
  }

  # output path, named by the status: never inside results/raw, results/combined or data
  default_name <- if (partial) "hal_effective_psdiag_PARTIAL.rds" else "hal_effective_psdiag.rds"
  out <- if (length(pos) == 2) pos[2] else file.path(root, "results", default_name)
  if (!grepl("[.]rds$", out)) die("the output file must end in .rds: ", out)
  od <- normalizePath(dirname(out), winslash = "/", mustWork = FALSE)
  if (!dir.exists(od)) die("output folder does not exist: ", dirname(out))
  out <- file.path(od, basename(out))
  norm <- function(p) { p <- paste0(sub("/+$", "", p), "/"); if (.Platform$OS.type == "windows") tolower(p) else p }
  for (fb in file.path(root, c("results/raw", "results/combined", "data"))) {
    if (startsWith(norm(od), norm(normalizePath(fb, winslash = "/", mustWork = FALSE)))) {
      die("refusing to write inside ", fb, ": ", out)
    }
  }
  if (partial && basename(out) == "hal_effective_psdiag.rds") {
    die("a PARTIAL file may not take the name the reporting layer reads (hal_effective_psdiag.rds); ",
        "omit <out_file> to write results/hal_effective_psdiag_PARTIAL.rds")
  }
  if (partial) say("PARTIAL: --allow-partial given; rows of incomplete cells get cell_complete = FALSE")
  if (rf_used) say("COMPLETE_RECORDED_FAILURES: --accept-recorded-failures given; accepted: ",
                   paste(sprintf("%s:%s", names(rf_ids), vapply(rf_ids, ids_txt, "", k = 20L))[lengths(rf_ids) > 0],
                         collapse = "; "))

  cr_file <- file.path(root, "results", "combined", "collect_result.txt")
  collect <- if (file.exists(cr_file)) tryCatch(kv_read(cr_file), error = function(e) NULL) else NULL
  if (is.null(collect)) {
    say("note: no results/combined/collect_result.txt (no collect has finished)")
  } else {
    say("last collect: exit=", collect["exit"], " verdict=", collect["verdict"], " time=", collect["time"])
    if (!identical(unname(collect["exit"]), "0")) say("note: the last collect did not exit 0; this file follows the raw files as they are")
  }

  # ---- per replicate ----------------------------------------------------------------------------
  rows <- list(); problems <- character(0); no_g <- list(); soft <- character(0)
  add_problem <- function(s, r, msg) problems <<- c(problems, sprintf("%s rep %d: %s", s, r, msg))
  for (s in scen) {
    d <- file.path(hal_dir, s)
    f <- sort(list.files(d, pattern = "^rep_[0-9]+[.]rds$", full.names = TRUE))
    ids <- as.integer(sub("^rep_([0-9]+)[.]rds$", "\\1", basename(f)))
    keep <- ids %in% seq_len(n_sim)
    f <- f[keep]; ids <- ids[keep]
    mf_file <- file.path(root, "data", "sim", s, "manifest.rds")
    mf <- if (file.exists(mf_file)) tryCatch(readRDS(mf_file), error = function(e) NULL) else NULL
    if (is.null(mf) || !all(c("rep", "data_md5", "prev_A") %in% names(mf))) {
      die("no readable data/sim/", s, "/manifest.rds with rep, data_md5 and prev_A: cannot verify the joins")
    }
    cc <- cells$accounted[cells$scenario == s]
    t0 <- proc.time()[["elapsed"]]
    for (k in seq_along(f)) {
      r <- ids[k]
      x <- tryCatch(readRDS(f[k]), error = function(e) NULL)
      if (!is.list(x) || !is.list(x$meta) || !is.list(x$extras) || !is.data.frame(x$rows)) {
        add_problem(s, r, "rep file unreadable or without rows/extras/meta"); next
      }
      if (!identical(as.integer(x$meta$rep), r) || !identical(as.character(x$meta$scenario), s) ||
          !identical(as.character(x$meta$method), "hal")) {
        add_problem(s, r, "meta method/scenario/rep do not match the file's place"); next
      }
      tm <- x$rows[x$rows$Method == "HAL_TMLE", , drop = FALSE]
      tmle_ok <- nrow(tm) == 1 && is.finite(tm$Estimate) && is.finite(tm$SE) &&
        (!"Error" %in% names(tm) || is.na(tm$Error))
      g <- x$extras$g1W
      if (is.null(g)) { no_g[[length(no_g) + 1]] <- data.frame(scenario = s, Data_ID = r, hal_tmle_ok = tmle_ok); next }
      g <- as.numeric(g)
      df <- file.path(root, "data", "sim", s, sprintf("data_%d.rds", r))
      if (!file.exists(df)) { add_problem(s, r, paste0("data file missing: data/sim/", s, "/", basename(df))); next }
      md5 <- unname(tools::md5sum(df))
      i <- match(r, mf$rep)
      if (is.na(i)) { add_problem(s, r, "replicate not in manifest.rds"); next }
      if (!identical(md5, as.character(mf$data_md5[i]))) { add_problem(s, r, "data file md5 differs from manifest.rds"); next }
      mm <- x$meta$data_md5
      if (!is.null(mm) && !is.na(mm) && !identical(md5, as.character(mm))) {
        add_problem(s, r, "data file md5 differs from the rep file's meta$data_md5"); next
      }
      dat <- tryCatch(readRDS(df), error = function(e) NULL)
      if (!is.data.frame(dat) || !"exposure" %in% names(dat)) { add_problem(s, r, "data file unreadable or without 'exposure'"); next }
      A <- as.numeric(dat[["exposure"]])
      if ("outcome" %in% names(dat) && anyNA(dat[["outcome"]])) {
        add_problem(s, r, "outcome has NA: tmle()'s sum(Delta) would not be n"); next
      }
      rm(dat)
      if (length(A) != length(g)) { add_problem(s, r, sprintf("length(exposure) %d != length(g1W) %d", length(A), length(g))); next }
      if (anyNA(A) || !all(A %in% c(0, 1)) || length(unique(A)) != 2) { add_problem(s, r, "exposure is not binary 0/1 with both values"); next }
      if (anyNA(g) || any(g < 0 | g > 1)) { add_problem(s, r, "g1W has NA or values outside [0, 1]"); next }
      if (!isTRUE(abs(mean(A) - mf$prev_A[i]) <= 1e-12)) { add_problem(s, r, "mean(exposure) differs from manifest prev_A"); next }
      pd <- x$extras$ps_diag
      checked <- FALSE
      if (is.data.frame(pd) && nrow(pd) == 1 && all(c("min_among_treated", "max_among_control") %in% names(pd))) {
        d1 <- abs(min(g[A == 1]) - pd$min_among_treated)
        d0 <- abs(max(g[A == 0]) - pd$max_among_control)
        if (!isTRUE(d1 <= ROUND_TOL) || !isTRUE(d0 <= ROUND_TOL)) {
          add_problem(s, r, sprintf("g1W joined to exposure does not reproduce ps_diag (min_among_treated diff %.3g, max_among_control diff %.3g)", d1, d0))
          next
        }
        checked <- TRUE
      }
      ev <- effective_values(g, A)
      if (checked && all(c("ess_treated", "ess_control") %in% names(pd))) {
        rel <- max(abs(ev$ess_treated_prebound / pd$ess_treated - 1), abs(ev$ess_control_prebound / pd$ess_control - 1))
        if (!isTRUE(rel <= SOFT_TOL)) soft <- c(soft, sprintf("%s rep %d: pre-bound ESS differs from ps_diag by %.3g (relative)", s, r, rel))
      }
      rows[[length(rows) + 1]] <- cbind(data.frame(scenario = s, Data_ID = r, stringsAsFactors = FALSE), ev,
                                        data.frame(hal_tmle_ok = tmle_ok, ps_diag_checked = checked, data_md5 = md5,
                                                   cell_complete = cc, stringsAsFactors = FALSE))
      if (k %% 100 == 0) say(sprintf("  %s: %d of %d replicates (%.0f s)", s, k, length(f), proc.time()[["elapsed"]] - t0))
    }
    say(sprintf("  %s: done, %d replicate files read (%.0f s)", s, length(f), proc.time()[["elapsed"]] - t0))
  }
  if (length(problems)) {
    cat(paste0("  ", utils::head(problems, 30)), sep = "\n")
    if (length(problems) > 30) cat("  ... and", length(problems) - 30, "more\n")
    die(length(problems), " replicate(s) failed a join or structure check (listed above); nothing written")
  }
  if (!length(rows)) die("no replicate with a saved g1W; nothing written")
  res <- do.call(rbind, rows)
  res <- res[order(match(res$scenario, scen), res$Data_ID), , drop = FALSE]
  rownames(res) <- NULL
  res$Data_ID <- as.integer(res$Data_ID)
  no_g <- if (length(no_g)) do.call(rbind, no_g) else data.frame(scenario = character(0), Data_ID = integer(0), hal_tmle_ok = logical(0))

  sp <- self_path()
  rf_tab <- do.call(rbind, c(list(data.frame(scenario = character(0), Data_ID = integer(0), stringsAsFactors = FALSE)),
                             lapply(names(rf_ids), function(s) if (length(rf_ids[[s]]))
                               data.frame(scenario = s, Data_ID = as.integer(rf_ids[[s]]), stringsAsFactors = FALSE))))
  attr(res, "hal_effective_info") <- list(
    status = status,
    n_sim = n_sim, scenarios = scen, scenarios_left_out = left_out, cells = cells,
    accept_recorded_failures = accept_rf, recorded_failures = rf_tab,
    no_g1W = no_g,
    soft_check = list(tolerance = SOFT_TOL, beyond = soft),
    checks = c("data file md5 = manifest data_md5 = meta$data_md5", "mean(exposure) = manifest prev_A",
               "min(g1W | A = 1), max(g1W | A = 0) = ps_diag to 1e-8 (when ps_diag present)",
               "lengths equal; A binary; g1W in [0, 1]; outcome without NA"),
    bound = paste("tmle 2.1.1: gbound = 5/sqrt(sum(Delta))/log(sum(Delta)), Delta = 1, so n = rows;",
                  "g1W.total = .bound(g1W, c(gbound, 1)); g0W.total = .bound(1 - g1W, c(gbound, 1))"),
    definitions = DEFINITIONS,
    collect_result = collect,
    root = root, out_file = out,
    script = sp, script_md5 = if (!is.na(sp) && file.exists(sp)) unname(tools::md5sum(sp)) else NA_character_,
    host = Sys.info()[["nodename"]], R = R.version.string,
    slurm_job = Sys.getenv("SLURM_JOB_ID", ""),
    created = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"))

  # ---- atomic write: temp in the same folder (dot name: the backup's rsync excludes '.*'), read back, rename
  tmp <- tempfile(pattern = paste0(".", basename(out), "."), tmpdir = od)
  ok <- tryCatch({
    saveRDS(res, tmp)
    back <- readRDS(tmp)
    identical(back, res)
  }, error = function(e) { cat("write error: ", conditionMessage(e), "\n", sep = ""); FALSE })
  if (!ok) { unlink(tmp); die("could not write a readable copy of ", out) }
  if (!file.rename(tmp, out)) { unlink(tmp); die("could not move the written copy to ", out) }

  # ---- summary ------------------------------------------------------------------------------------
  say("wrote ", out, " (", nrow(res), " rows; status ", attr(res, "hal_effective_info")$status, ")")
  q <- function(v) sprintf("%.1f", stats::median(v))
  for (s in scen) {
    x <- res[res$scenario == s, , drop = FALSE]
    if (!nrow(x)) { say(sprintf("  %-9s no rows", s)); next }
    say(sprintf(paste("  %-9s rows %d (HAL_TMLE ok %d, ps_diag checked %d); median ESS_eff treated %s, control %s, min %s;",
                      "max_weight_eff median %.2f, max %.2f; mean share of PS outside [b, 1-b] %.5f",
                      "(not the share of weights bounded); reps with a capped weight %d"),
                s, nrow(x), sum(x$hal_tmle_ok), sum(x$ps_diag_checked), q(x$ess_treated_eff), q(x$ess_control_eff),
                q(x$min_ess_eff), stats::median(x$max_weight_eff), max(x$max_weight_eff), mean(x$frac_bounded_eff),
                sum(x$n_capped_treated + x$n_capped_control > 0)))
  }
  if (nrow(no_g)) say("replicates without a saved g1W (HAL propensity fit failed; no row): ",
                      paste(sprintf("%s:%d", no_g$scenario, no_g$Data_ID), collapse = ", "))
  if (length(soft)) say(length(soft), " replicate(s) beyond the soft pre-bound ESS check (", SOFT_TOL,
                        "; information only, g1W is stored rounded): ", paste(utils::head(soft, 5), collapse = "; "))
  say("note: these are per-replicate diagnostics; the reporting layer summarizes them on the common set C")
  invisible(0)
}

main()
quit(save = "no", status = 0)
