# =============================================================================
# test_hal_effective_psdiag.R -- toy test of hal_effective_psdiag.R.
#
#   Rscript paper_draft/rerun_report/arc/test_hal_effective_psdiag.R
#
# Synthetic data only. It builds a fake bundle tree in tempdir() (2 scenarios x
# 3 replicates; HAL rep files with the same rows/extras/meta structure as the
# real ones; data files with the exposure column; manifests; gate and
# equivalence flags), runs the script as a separate Rscript process, checks the
# numbers against a hand computation (explicit loops) and against
# hal_effective() of report_lib.R, checks one case per refusal guard (options,
# root layout, output path, completeness, --scenarios, recorded failures, and
# every per-replicate join and structure check; the write-error guards are
# not provoked), and checks that report_lib.R's reader loads the output, feeds
# the hal_g PS summary, and refuses a PARTIAL, subset or unlabelled file.
# It reads the frozen arc_rerun/ files only through rr_init() (md5-checked)
# and changes nothing outside tempdir(). Prints a pass count; exits 1 on any
# failure.
# =============================================================================

local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grepl("^--file=", a)])
  here <- if (length(f)) dirname(normalizePath(f[1], winslash = "/")) else normalizePath(".", winslash = "/")
  assign("TEST_DIR", here, envir = globalenv())
})
LIB_DIR <- dirname(TEST_DIR)
ARC <- normalizePath(file.path(LIB_DIR, "..", "..", "arc_rerun"), winslash = "/", mustWork = TRUE)
SCRIPT <- file.path(TEST_DIR, "hal_effective_psdiag.R")
RSCRIPT <- file.path(R.home("bin"), "Rscript")
TMP <- file.path(tempdir(), "haleff_test")
unlink(TMP, recursive = TRUE)
dir.create(TMP, recursive = TRUE)

PASS <- 0L; FAILED <- character(0)
check <- function(name, expr) {
  ok <- tryCatch(isTRUE(expr), error = function(e) { cat("  error in [", name, "]: ", conditionMessage(e), "\n", sep = ""); FALSE })
  if (ok) PASS <<- PASS + 1L else { FAILED <<- c(FAILED, name); cat("FAIL:", name, "\n") }
  invisible(ok)
}
near <- function(a, b, tol = 1e-12) isTRUE(all.equal(as.numeric(a), as.numeric(b), tolerance = tol, check.attributes = FALSE))
section <- function(x) cat("--", x, "\n")

# the reporting layer, in its own environment (its reader and hal_effective() are what the output must fit)
RL <- new.env()
sys.source(file.path(LIB_DIR, "report_lib.R"), envir = RL)
RL$rr_init(ARC)
hal_effective_ref <- RL$hal_effective

# run the script as its own process; prints its output when `expect_status` is not met
run <- function(args, expect_status = 0L, allow_test = TRUE) {
  if (allow_test) Sys.setenv(HALEFF_ALLOW_TEST_NSIM = "1") else Sys.unsetenv("HALEFF_ALLOW_TEST_NSIM")
  out <- suppressWarnings(system2(RSCRIPT, c(shQuote(SCRIPT), args), stdout = TRUE, stderr = TRUE))
  Sys.unsetenv("HALEFF_ALLOW_TEST_NSIM")
  st <- attr(out, "status")
  st <- if (is.null(st)) 0L else as.integer(st)
  if (!identical(st, as.integer(expect_status))) {
    cat("  script exit ", st, " (expected ", expect_status, "); its output:\n", sep = "")
    cat(paste0("    | ", out), sep = "\n")
  }
  list(status = st, out = out, text = paste(out, collapse = "\n"))
}

# ---- the fake bundle ----------------------------------------------------------------------
N <- 4500L
B <- 5 / (sqrt(N) * log(N))
SCEN <- c("higher", "lowerOut")
CODE_MD5 <- "c0dec0dec0dec0dec0dec0dec0dec0de"
DGP_MD5 <- "d9d9d9d9d9d9d9d9d9d9d9d9d9d9d9d9"
ROOT <- file.path(TMP, "oal_rerun_arc")
RES <- file.path(ROOT, "results")
OUT <- file.path(RES, "hal_effective_psdiag.rds")
OUT_PARTIAL <- file.path(RES, "hal_effective_psdiag_PARTIAL.rds")

# verbatim copy of ps_summary() and ess() from arc_rerun/R/utils.R (what m_hal.R stores as ps_diag)
ess <- function(w) if (length(w)) sum(w)^2 / sum(w^2) else NA_real_
ps_summary <- function(score, A) {
  score <- as.numeric(score)
  n <- length(score)
  lower_limit <- 5 / (sqrt(n) * log(n))
  upper_limit <- 1 - lower_limit
  qs <- as.numeric(quantile(score, c(0, .01, .05, .50, .95, .99, 1)))
  data.frame(
    min = qs[1], p01 = qs[2], p05 = qs[3], median = qs[4],
    p95 = qs[5], p99 = qs[6], max = qs[7],
    min_among_treated = min(score[A == 1]),
    max_among_control = max(score[A == 0]),
    frac_at_lower = mean(score <= lower_limit + 1e-12),
    frac_at_upper = mean(score >= upper_limit - 1e-12),
    max_weight = max(ifelse(A == 1, 1 / score, 1 / (1 - score))),
    ess_treated = ess(1 / score[A == 1]),
    ess_control = ess(1 / (1 - score[A == 0]))
  )
}

hal_row <- function(method, id, ci, s, r, est, se, boot, err) {
  z <- qnorm(0.975)
  data.frame(Data_ID = as.integer(r), Scenario = s, Method = method, Method_ID = id, Estimate = est, SE = se,
             CI.Lower = est - z * se, CI.Upper = est + z * se, CI.Type = ci, Wald.Lower = est - z * se,
             Wald.Upper = est + z * se, Computation_Time_sec = 100,
             N_Successful_Boots = if (boot) 200L else NA_integer_, N_Boot_Errors = if (boot) 0L else NA_integer_,
             Boot_First_Error = NA_character_, Boot_Resumed_From = NA_integer_, Treatment_Unpenalized = TRUE,
             Error = err, True_RD = 0, SATE_RD = 0, stringsAsFactors = FALSE)
}

# kind: "ok"; "tmle_failed" (HAL_TMLE failed after the g fit: g1W kept, ps_diag NULL, as in m_hal.R);
#       "g_failed" (the propensity fit itself failed: g1W and ps_diag NULL)
KIND <- list(higher = c("ok", "ok", "tmle_failed"), lowerOut = c("ok", "ok", "g_failed"))
TRUTH <- list()   # the stored (rounded) g1W and the exposure, by "s r"
write_rep <- function(s, r) {
  kind <- KIND[[s]][r]
  sid <- match(s, SCEN)
  set.seed(1000L * sid + r)
  A <- rbinom(N, 1, 0.3)
  g <- plogis(rnorm(N, qlogis(0.3), 1.2))
  # forced cases: treated below b (capped: 0.001, 0.004), treated just above b (0.0089, not capped),
  # controls with 1 - g below b (capped: 0.9995, 0.995), a control with small g (0.002: inside the bounded
  # share, weight unchanged), a treated above 1 - b (0.999: same), and a value that rounding changes
  A[1:8] <- c(1, 1, 1, 0, 0, 0, 1, 1)
  g[1:8] <- c(0.001, 0.004, 0.0089, 0.9995, 0.995, 0.002, 0.999, 0.123456789123)
  dat <- data.frame(id = seq_len(N), x1 = rnorm(N), exposure = as.integer(A), outcome = rbinom(N, 1, 0.1))
  sd_ <- file.path(ROOT, "data", "sim", s)
  dir.create(sd_, recursive = TRUE, showWarnings = FALSE)
  df <- file.path(sd_, sprintf("data_%d.rds", r))
  saveRDS(dat, df)
  dmd5 <- unname(tools::md5sum(df))
  if (kind != "g_failed") TRUTH[[paste(s, r)]] <<- list(g = round(g, 8), A = A, g_raw = g)
  est <- 0.002 * r
  tm_ok <- kind == "ok"
  rows <- rbind(hal_row("HAL_GCOMP", "hal_gcomp", "percentile-bootstrap", s, r, est, 0.01, TRUE, NA_character_),
                hal_row("HAL_TMLE", "hal_tmle", "wald-ic", s, r, if (tm_ok) est + 0.001 else NA_real_,
                        if (tm_ok) 0.009 else NA_real_, FALSE, if (tm_ok) NA_character_ else "toy failure"))
  set.seed(77L * sid + r)
  extras <- list(boot_draws = rnorm(200, est, 0.01),
                 ps_diag = if (tm_ok) cbind(PS_model = "hal_g", ps_summary(g, A)) else NULL,
                 selected = list(gcomp_Q = "x1", tmle_Q = "x1", tmle_g = "x1"),
                 Q0W = round(rep(0.1, N), 8), Q1W = round(rep(0.1, N), 8),
                 g1W = if (kind == "g_failed") NULL else round(g, 8))
  meta <- list(method = "hal", scenario = s, rep = as.integer(r), analysis_seed = 1L, elapsed_sec = 1,
               reduced = FALSE, n_boot = 200L, hal_unpenalize_A = TRUE, tmle_target_gwt = TRUE,
               code_md5 = CODE_MD5, data_md5 = dmd5, truth_md5 = paste0("truth_", s, "_", r), dgp_md5 = DGP_MD5,
               row_problems = if (tm_ok) "" else "HAL_TMLE: toy failure",
               session = list(R = "R toy", platform = "toy", packages = c(tmle = "2.1.1", hal9001 = "0.4.6"),
                              host = "toy", time = "", slurm_job = "", slurm_array_task = ""))
  rd <- file.path(RES, "raw", "hal", s)
  dir.create(rd, recursive = TRUE, showWarnings = FALSE)
  saveRDS(list(rows = rows, extras = extras, meta = meta), file.path(rd, sprintf("rep_%04d.rds", r)))
  data.frame(scenario = s, rep = as.integer(r), seed = 1L, n = N, prev_A = mean(A), prev_Y = mean(dat$outcome),
             SATE_RD = 0, crude_RD = 0, auc_true_ps = 0.7, data_md5 = dmd5, truth_md5 = paste0("truth_", s, "_", r),
             stringsAsFactors = FALSE)
}
MANIFEST <- list()
write_manifest <- function(s) {
  mf <- do.call(rbind, MANIFEST[[s]])
  mf <- mf[order(mf$rep), ]
  rownames(mf) <- NULL
  saveRDS(mf, file.path(ROOT, "data", "sim", s, "manifest.rds"))
}

dir.create(file.path(ROOT, "data", "dgp"), recursive = TRUE)
dir.create(RES, recursive = TRUE, showWarnings = FALSE)
writeLines(c("date=toy", paste0("method=hal code_md5=", CODE_MD5)), file.path(RES, "EQUIVALENCE_PASSED"))
for (s in SCEN) {
  writeLines(c(paste0("scenario=", s), paste0("dgp_md5=", DGP_MD5)), file.path(ROOT, "data", "dgp", paste0("GATE_PASSED_", s)))
  MANIFEST[[s]] <- list()
  for (r in 1:3) {
    if (s == "lowerOut" && r == 2) next          # left out at first: a partial cell
    MANIFEST[[s]][[r]] <- write_rep(s, r)
  }
  write_manifest(s)
}
# a HAL folder of a scenario that is not gated: must be ignored
dir.create(file.path(RES, "raw", "hal", "nonnull"), recursive = TRUE)
invisible(file.copy(file.path(RES, "raw", "hal", "higher", "rep_0001.rds"), file.path(RES, "raw", "hal", "nonnull", "rep_0001.rds")))

all_md5 <- function() {
  f <- sort(list.files(c(file.path(RES, "raw"), file.path(ROOT, "data")), recursive = TRUE, full.names = TRUE, all.files = TRUE))
  stats::setNames(unname(tools::md5sum(f)), f)
}
dot_files <- function() list.files(RES, pattern = "^[.]hal_effective", all.files = TRUE)

# ---- 1. completeness: refusal, then --allow-partial --------------------------------------------
section("1. partial cell")
before <- all_md5()
r1 <- run(c(shQuote(ROOT), "--n-sim=3"), expect_status = 1L)
check("partial cell: exit 1", r1$status == 1L)
check("partial cell: message names the cell and the rule",
      grepl("fewer than 3 replicate files", r1$text) && grepl("lowerOut (2 of 3)", r1$text, fixed = TRUE))
check("partial cell: nothing written", !file.exists(OUT) && !file.exists(OUT_PARTIAL) && !length(dot_files()))

r2 <- run(c(shQuote(ROOT), "--n-sim=3", "--allow-partial"))
check("--allow-partial: exit 0", r2$status == 0L)
check("--allow-partial: writes only the _PARTIAL name", file.exists(OUT_PARTIAL) && !file.exists(OUT))
p <- readRDS(OUT_PARTIAL)
pinfo <- attr(p, "hal_effective_info")
check("--allow-partial: status PARTIAL", identical(pinfo$status, "PARTIAL"))
check("--allow-partial: cell_complete FALSE only for the partial cell",
      all(!p$cell_complete[p$scenario == "lowerOut"]) && all(p$cell_complete[p$scenario == "higher"]))
check("--allow-partial: rows are the replicates with a g1W",
      identical(paste(p$scenario, p$Data_ID), c("higher 1", "higher 2", "higher 3", "lowerOut 1")))
check("--allow-partial: cell table", identical(pinfo$cells$missing, c(0L, 1L)) && identical(pinfo$cells$first_missing, c("", "2")))
check("not-gated HAL folder ignored", !any(p$scenario == "nonnull") && grepl("not expected and ignored: nonnull", r2$text))
unlink(OUT_PARTIAL)
r2b <- run(c(shQuote(ROOT), shQuote(OUT), "--n-sim=3", "--allow-partial"), expect_status = 1L)
check("--allow-partial cannot write the name the layer reads", r2b$status == 1L &&
        grepl("PARTIAL file may not take the name", r2b$text) && !file.exists(OUT))

# ---- 2. the complete run ---------------------------------------------------------------------
section("2. complete run")
MANIFEST$lowerOut[[2]] <- write_rep("lowerOut", 2)
write_manifest("lowerOut")
before <- all_md5()
r3 <- run(c(shQuote(ROOT), "--n-sim=3"))
check("complete: exit 0", r3$status == 0L)
check("complete: default output written, no _PARTIAL", file.exists(OUT) && !file.exists(OUT_PARTIAL))
check("complete: inputs unchanged (results/raw, data)", identical(before, all_md5()))
check("complete: no temporary file left", !length(dot_files()))
x <- readRDS(OUT)
info <- attr(x, "hal_effective_info")
check("complete: status COMPLETE", identical(info$status, "COMPLETE") && all(x$cell_complete))
check("complete: one row per replicate with a g1W, ordered",
      identical(paste(x$scenario, x$Data_ID), c("higher 1", "higher 2", "higher 3", "lowerOut 1", "lowerOut 2")))
check("complete: Data_ID integer, scenario character", is.integer(x$Data_ID) && is.character(x$scenario))
check("complete: the replicate without g1W is listed", identical(paste(info$no_g1W$scenario, info$no_g1W$Data_ID), "lowerOut 3"))
check("complete: HAL_TMLE failure flagged, ps_diag check skipped there",
      identical(x$hal_tmle_ok, c(TRUE, TRUE, FALSE, TRUE, TRUE)) && identical(x$ps_diag_checked, c(TRUE, TRUE, FALSE, TRUE, TRUE)))
check("complete: columns present",
      all(c("scenario", "Data_ID", "ess_treated_eff", "ess_control_eff", "max_weight_eff", "frac_bounded_eff") %in% names(x)))
check("complete: every column defined in the info", all(names(x) %in% names(info$definitions)))
check("complete: summary printed", grepl("median ESS_eff treated", r3$text) && grepl("status COMPLETE", r3$text))
check("complete: script md5 recorded", identical(info$script_md5, unname(tools::md5sum(SCRIPT))))

# ---- 3. numbers by hand ----------------------------------------------------------------------
section("3. hand computation")
check("b = 5/(sqrt(n) log n) = 0.008861, 1/b = 112.857",
      near(x$gbound, rep(B, nrow(x))) && abs(B - 0.008861) < 5e-7 && abs(1 / B - 112.857) < 5e-4 &&
        identical(5 / sqrt(N) / log(N), B))   # tmle()'s own expression gives the same double
hand <- function(g, A) {
  w <- numeric(length(g)); capt <- 0L; capc <- 0L; nb <- 0L
  for (i in seq_along(g)) {
    if (A[i] == 1) {
      den <- if (g[i] < B) B else g[i]
      if (g[i] < B) capt <- capt + 1L
    } else {
      den <- if (1 - g[i] < B) B else 1 - g[i]
      if (1 - g[i] < B) capc <- capc + 1L
    }
    w[i] <- 1 / den
    if (g[i] <= B + 1e-12) nb <- nb + 1L
    if (g[i] >= 1 - B - 1e-12) nb <- nb + 1L
  }
  st <- 0; st2 <- 0; sc <- 0; sc2 <- 0
  for (i in seq_along(g)) {
    if (A[i] == 1) { st <- st + w[i]; st2 <- st2 + w[i]^2 } else { sc <- sc + w[i]; sc2 <- sc2 + w[i]^2 }
  }
  list(et = st^2 / st2, ec = sc^2 / sc2, mw = max(w), fb = nb / length(g), capt = capt, capc = capc,
       nt = sum(A == 1), nc = sum(A == 0))
}
for (k in seq_len(nrow(x))) {
  key <- paste(x$scenario[k], x$Data_ID[k])
  tr <- TRUTH[[key]]
  h <- hand(tr$g, tr$A)
  check(paste(key, ": ESS treated and control by hand"), near(x$ess_treated_eff[k], h$et) && near(x$ess_control_eff[k], h$ec))
  check(paste(key, ": min ESS"), near(x$min_ess_eff[k], min(h$et, h$ec)))
  check(paste(key, ": max weight capped at 1/b (forced treated g = 0.001)"), near(x$max_weight_eff[k], h$mw) && near(h$mw, 1 / B))
  check(paste(key, ": bounded share"), near(x$frac_bounded_eff[k], h$fb))
  check(paste(key, ": capped counts (at least the forced 2 + 2)"),
        x$n_capped_treated[k] == h$capt && x$n_capped_control[k] == h$capc && h$capt >= 2 && h$capc >= 2)
  check(paste(key, ": arm sizes"), x$n_treated[k] == h$nt && x$n_control[k] == h$nc && x$n[k] == N)
  he <- hal_effective_ref(tr$g, tr$A)
  check(paste(key, ": equals report_lib.R hal_effective()"),
        near(x$ess_treated_eff[k], he$ess_treated_eff) && near(x$ess_control_eff[k], he$ess_control_eff) &&
          near(x$max_weight_eff[k], he$max_weight_eff) && near(x$frac_bounded_eff[k], he$frac_bounded_eff))
  if (x$ps_diag_checked[k]) {
    pd <- ps_summary(tr$g_raw, tr$A)
    check(paste(key, ": max_weight_eff = min(ps_diag max_weight, 1/b)"),
          near(x$max_weight_eff[k], min(pd$max_weight, 1 / B), 1e-6))
    check(paste(key, ": pre-bound ESS matches ps_diag up to rounding"),
          near(x$ess_treated_prebound[k], pd$ess_treated, 1e-6) && near(x$ess_control_prebound[k], pd$ess_control, 1e-6))
  }
}
# a forced control at g = 0.9995 has weight 1/b, not 1/0.0005 = 2000; without the bound the max weight is 2000
tr <- TRUTH[["higher 1"]]
check("the bound changes the weights (pre-bound max 1000 or more, effective 1/b)",
      x$max_weight_prebound[1] >= 1000 && near(x$max_weight_eff[1], 1 / B))

# ---- 4. the reporting layer reads it -----------------------------------------------------------
section("4. report_lib.R reader")
inp <- RL$rr_read_inputs(ROOT, route = "raw", n_sim = 3L, scenarios = SCEN)
check("rr_read_inputs loads results/hal_effective_psdiag.rds as inp$hal_eff",
      is.data.frame(inp$hal_eff) && identical(inp$hal_eff, readRDS(OUT)))
ct <- RL$rr_cell_table(inp)
check("toy hal cells complete for the layer", all(ct$Complete[ct$Method_Family == "hal"]))
for (s in SCEN) {
  sc <- tryCatch(RL$rr_scenario(inp, s, ct), error = function(e) { cat("  rr_scenario error: ", conditionMessage(e), "\n"); NULL })
  check(paste(s, ": rr_scenario runs"), !is.null(sc))
  if (is.null(sc)) next
  hg <- sc$psdiag[sc$psdiag$PS_model == "hal_g", , drop = FALSE]
  xs <- x[x$scenario == s & x$Data_ID %in% sc$C, , drop = FALSE]
  check(paste(s, ": common set C = replicates with both HAL rows finite"), identical(as.integer(sc$C), 1:2))
  check(paste(s, ": hal_g row on C uses the file"), nrow(hg) == 1 && identical(hg$Eff_ESS_Source, "results/hal_effective_psdiag.rds"))
  check(paste(s, ": median ESS_eff columns = medians of the file on C"),
        near(hg$median_ess_treated_eff, median(xs$ess_treated_eff)) &&
          near(hg$median_ess_control_eff, median(xs$ess_control_eff)) &&
          near(hg$median_min_ess_eff, median(pmin(xs$ess_treated_eff, xs$ess_control_eff))))
  check(paste(s, ": the layer's max_weight_eff (from ps_diag) agrees with the file"),
        near(hg$median_max_weight_eff, median(xs$max_weight_eff), 1e-6) && near(hg$max_max_weight_eff, max(xs$max_weight_eff), 1e-6))
  check(paste(s, ": the layer's bounded share (from ps_diag) agrees with the file"),
        near(hg$mean_frac_bounded_eff, mean(xs$frac_bounded_eff), 1e-9))
  check(paste(s, ": the layer's reps with a capped weight (ps_diag max_weight > 1/b) agree with the file's n_capped"),
        near(hg$pct_reps_capped_eff, 100 * mean(xs$n_capped_treated + xs$n_capped_control > 0)))
  check(paste(s, ": n_eff = every replicate of C"), hg$n_eff == length(sc$C))
}
# the reader uses the file only when its status is COMPLETE (or COMPLETE_RECORDED_FAILURES) and it covers
# every replicate of C: a PARTIAL file renamed by hand, a subset or a file without its attribute never passes
hg_with <- function(v) {
  saveRDS(v, OUT)
  inp_ <- RL$rr_read_inputs(ROOT, route = "raw", n_sim = 3L, scenarios = SCEN)
  sc_ <- RL$rr_scenario(inp_, "higher", RL$rr_cell_table(inp_))
  sc_$psdiag[sc_$psdiag$PS_model == "hal_g", , drop = FALSE]
}
x_ok <- readRDS(OUT)
xp <- x_ok; ip <- attr(xp, "hal_effective_info"); ip$status <- "PARTIAL"; attr(xp, "hal_effective_info") <- ip
h1 <- hg_with(xp)
check("reader: a PARTIAL file under the reader's name is not used (n_eff still counted)",
      identical(h1$Eff_ESS_Source, "not available") && is.na(h1$median_min_ess_eff) && h1$n_eff == 2)
xs1 <- x_ok[!(x_ok$scenario == "higher" & x_ok$Data_ID == 2), ]; attr(xs1, "hal_effective_info") <- attr(x_ok, "hal_effective_info")
h2 <- hg_with(xs1)
check("reader: a COMPLETE file missing a replicate of C is not used; n_eff counts what it covers",
      identical(h2$Eff_ESS_Source, "not available") && is.na(h2$median_ess_treated_eff) && h2$n_eff == 1)
xn <- x_ok; attr(xn, "hal_effective_info") <- NULL
h3 <- hg_with(xn)
check("reader: a file without its hal_effective_info attribute is not used",
      identical(h3$Eff_ESS_Source, "not available") && identical(RL$rr_hal_eff_status(xn), "UNKNOWN"))
xr <- x_ok; ir <- attr(xr, "hal_effective_info"); ir$status <- "COMPLETE_RECORDED_FAILURES"; attr(xr, "hal_effective_info") <- ir
h4 <- hg_with(xr)
check("reader: COMPLETE_RECORDED_FAILURES covering C is used",
      identical(h4$Eff_ESS_Source, "results/hal_effective_psdiag.rds") && h4$n_eff == 2)
saveRDS(x_ok, OUT)
# without the file the layer reports the ESS as not available (unchanged behaviour)
invisible(file.rename(OUT, paste0(OUT, ".away")))
inp0 <- RL$rr_read_inputs(ROOT, route = "raw", n_sim = 3L, scenarios = SCEN)
sc0 <- RL$rr_scenario(inp0, "higher", RL$rr_cell_table(inp0))
check("without the file: Eff_ESS_Source 'not available'",
      is.null(inp0$hal_eff) && identical(sc0$psdiag$Eff_ESS_Source[sc0$psdiag$PS_model == "hal_g"], "not available"))
# the _PARTIAL name is never read by the layer
saveRDS(x, OUT_PARTIAL)
check("a _PARTIAL file is not read by the layer", is.null(RL$rr_read_inputs(ROOT, route = "raw", n_sim = 3L, scenarios = SCEN)$hal_eff))
unlink(OUT_PARTIAL)
invisible(file.rename(paste0(OUT, ".away"), OUT))

# ---- 5. join verification ----------------------------------------------------------------------
section("5. join verification")
keep <- function(f) { b <- paste0(f, ".keep"); file.copy(f, b, overwrite = TRUE); invisible(b) }
restore <- function(f) { file.copy(paste0(f, ".keep"), f, overwrite = TRUE); unlink(paste0(f, ".keep")); invisible(NULL) }
d1 <- file.path(ROOT, "data", "sim", "lowerOut", "data_1.rds")
m1 <- file.path(ROOT, "data", "sim", "lowerOut", "manifest.rds")
r1f <- file.path(RES, "raw", "hal", "lowerOut", "rep_0001.rds")
for (f in c(d1, m1, r1f)) keep(f)
out_md5 <- unname(tools::md5sum(OUT))

# (a) a changed data file: md5 differs from the manifest
dd <- readRDS(d1); dd$exposure[1:10] <- 1L - dd$exposure[1:10]; saveRDS(dd, d1)
ra <- run(c(shQuote(ROOT), "--n-sim=3"), expect_status = 1L)
check("changed data file: exit 1, md5 named", ra$status == 1L && grepl("lowerOut rep 1: data file md5 differs from manifest.rds", ra$text, fixed = TRUE))
check("changed data file: output left as it was", identical(unname(tools::md5sum(OUT)), out_md5) && !length(dot_files()))

# (b) a permuted exposure with every md5 updated to match: the ps_diag cross-check catches it
dd <- readRDS(paste0(d1, ".keep")); set.seed(9); dd$exposure <- sample(dd$exposure); saveRDS(dd, d1)
nm <- unname(tools::md5sum(d1))
mf <- readRDS(m1); mf$data_md5[mf$rep == 1] <- nm; saveRDS(mf, m1)
rp <- readRDS(r1f); rp$meta$data_md5 <- nm; saveRDS(rp, r1f)
rb <- run(c(shQuote(ROOT), "--n-sim=3"), expect_status = 1L)
check("misaligned exposure (md5s consistent): exit 1 via the ps_diag check",
      rb$status == 1L && grepl("lowerOut rep 1: g1W joined to exposure does not reproduce ps_diag", rb$text, fixed = TRUE))

# (c) meta$data_md5 differs from the data file while the manifest matches
for (f in c(d1, m1)) invisible(file.copy(paste0(f, ".keep"), f, overwrite = TRUE))
rp <- readRDS(paste0(r1f, ".keep")); rp$meta$data_md5 <- "0000"; saveRDS(rp, r1f)
rc <- run(c(shQuote(ROOT), "--n-sim=3"), expect_status = 1L)
check("meta$data_md5 mismatch: exit 1", rc$status == 1L && grepl("differs from the rep file's meta$data_md5", rc$text, fixed = TRUE))

# (d) a missing data file
for (f in c(d1, m1, r1f)) restore(f)
keep(d1); unlink(d1)
rd_ <- run(c(shQuote(ROOT), "--n-sim=3"), expect_status = 1L)
check("missing data file: exit 1", rd_$status == 1L && grepl("data file missing: data/sim/lowerOut/data_1.rds", rd_$text, fixed = TRUE))
restore(d1)

# (e) one case per remaining replicate guard; each starts from the kept files and must leave the output alone
r2f <- file.path(RES, "raw", "hal", "lowerOut", "rep_0002.rds")
for (f in c(d1, m1, r1f, r2f)) keep(f)
reset <- function() for (f in c(d1, m1, r1f, r2f)) invisible(file.copy(paste0(f, ".keep"), f, overwrite = TRUE))
retag <- function() {   # after changing d1: the manifest and meta$data_md5 agree with it, so the md5 checks pass
  nm <- unname(tools::md5sum(d1))
  mf <- readRDS(m1); mf$data_md5[mf$rep == 1] <- nm; saveRDS(mf, m1)
  rp <- readRDS(r1f); rp$meta$data_md5 <- nm; saveRDS(rp, r1f)
}
out_md5 <- unname(tools::md5sum(OUT))
refused <- function(label, pattern, args = c(shQuote(ROOT), "--n-sim=3")) {
  rr <- run(args, expect_status = 1L)
  check(label, rr$status == 1L && grepl(pattern, rr$text, fixed = TRUE) &&
          identical(unname(tools::md5sum(OUT)), out_md5) && !file.exists(OUT_PARTIAL) && !length(dot_files()))
  reset()
}
rp <- readRDS(r1f); rp$meta$rep <- 2L; saveRDS(rp, r1f)
refused("meta rep differs from the file's place", "lowerOut rep 1: meta method/scenario/rep do not match the file's place")
rp <- readRDS(r1f); rp$meta$method <- "oal"; saveRDS(rp, r1f)
refused("meta method differs from the file's place", "lowerOut rep 1: meta method/scenario/rep do not match the file's place")
writeBin(charToRaw("not an rds file"), r1f)
refused("unreadable rep file", "lowerOut rep 1: rep file unreadable or without rows/extras/meta")
unlink(m1)
refused("missing manifest", "no readable data/sim/lowerOut/manifest.rds with rep, data_md5 and prev_A")
mf <- readRDS(m1); mf$prev_A <- NULL; saveRDS(mf, m1)
refused("manifest without prev_A", "no readable data/sim/lowerOut/manifest.rds with rep, data_md5 and prev_A")
mf <- readRDS(m1); saveRDS(mf[mf$rep != 1, ], m1)
refused("replicate not in the manifest", "lowerOut rep 1: replicate not in manifest.rds")
mf <- readRDS(m1); mf$prev_A[mf$rep == 1] <- 0.5; saveRDS(mf, m1)
refused("mean(exposure) differs from the manifest prev_A", "lowerOut rep 1: mean(exposure) differs from manifest prev_A")
dd <- readRDS(d1); names(dd)[names(dd) == "exposure"] <- "A"; saveRDS(dd, d1); retag()
refused("data file without the exposure column", "lowerOut rep 1: data file unreadable or without 'exposure'")
dd <- readRDS(d1); dd$outcome[5] <- NA; saveRDS(dd, d1); retag()
refused("outcome with NA", "lowerOut rep 1: outcome has NA")
dd <- readRDS(d1); saveRDS(dd[-N, ], d1); retag()
refused("length(exposure) differs from length(g1W)", sprintf("lowerOut rep 1: length(exposure) %d != length(g1W) %d", N - 1L, N))
dd <- readRDS(d1); dd$exposure[9] <- 2L; saveRDS(dd, d1); retag()
refused("exposure not 0/1", "lowerOut rep 1: exposure is not binary 0/1 with both values")
dd <- readRDS(d1); dd$exposure[] <- 1L; saveRDS(dd, d1); retag()
refused("exposure with a single value", "lowerOut rep 1: exposure is not binary 0/1 with both values")
rp <- readRDS(r1f); rp$extras$g1W[10] <- NA; saveRDS(rp, r1f)
refused("g1W with NA", "lowerOut rep 1: g1W has NA or values outside [0, 1]")
rp <- readRDS(r1f); rp$extras$g1W[10] <- 1.2; saveRDS(rp, r1f)
refused("g1W outside [0, 1]", "lowerOut rep 1: g1W has NA or values outside [0, 1]")
for (f in c(r1f, r2f)) { rp <- readRDS(f); rp$extras["g1W"] <- list(NULL); saveRDS(rp, f) }
refused("no replicate with a saved g1W (lowerOut only, PARTIAL allowed)", "no replicate with a saved g1W; nothing written",
        c(shQuote(ROOT), "--n-sim=3", "--scenarios=lowerOut", "--allow-partial"))
for (f in c(d1, m1, r1f, r2f)) restore(f)
check("toy tree restored", identical(before, all_md5()))
r4 <- run(c(shQuote(ROOT), "--n-sim=3"))
check("rerun after restore: exit 0, same numbers",
      r4$status == 0L && isTRUE(all.equal(readRDS(OUT), x, check.attributes = FALSE)))

# ---- 6. other refusals -----------------------------------------------------------------------------
section("6. refusals")
rx <- run(c(shQuote(ROOT), shQuote(file.path(RES, "raw", "hal", "x.rds")), "--n-sim=3"), expect_status = 1L)
check("output inside results/raw refused", rx$status == 1L && grepl("refusing to write inside", rx$text) &&
        !file.exists(file.path(RES, "raw", "hal", "x.rds")))
dir.create(file.path(RES, "combined"), showWarnings = FALSE)
ry <- run(c(shQuote(ROOT), shQuote(file.path(RES, "combined", "x.rds")), "--n-sim=3"), expect_status = 1L)
check("output inside results/combined refused", ry$status == 1L && !file.exists(file.path(RES, "combined", "x.rds")))
rz <- run(c(shQuote(ROOT), shQuote(file.path(ROOT, "data", "x.rds")), "--n-sim=3"), expect_status = 1L)
check("output inside data refused", rz$status == 1L && !file.exists(file.path(ROOT, "data", "x.rds")))
alt <- file.path(TMP, "elsewhere.rds")
ra2 <- run(c(shQuote(ROOT), shQuote(alt), "--n-sim=3"))
check("explicit output path elsewhere works", ra2$status == 0L && file.exists(alt) &&
        isTRUE(all.equal(readRDS(alt), x, check.attributes = FALSE)))
rn <- run(c(shQuote(ROOT), "--n-sim=3"), expect_status = 1L, allow_test = FALSE)
check("--n-sim other than 1000 needs HALEFF_ALLOW_TEST_NSIM=1", rn$status == 1L && grepl("toy tests only", rn$text))
rp1 <- run(c(shQuote(ROOT)), expect_status = 1L)
check("default n_sim 1000: the toy cells are partial, refused", rp1$status == 1L && grepl("fewer than 1000", rp1$text))
ru <- run(c(shQuote(ROOT), "--bogus"), expect_status = 1L)
check("unknown option refused", ru$status == 1L && grepl("unknown option", ru$text))
rr_ <- run(c(shQuote(file.path(TMP, "nowhere"))), expect_status = 1L)
check("missing root refused", rr_$status == 1L && grepl("bundle root not found", rr_$text))
out_md5 <- unname(tools::md5sum(OUT))
ru2 <- run(c("--n-sim=3"), expect_status = 1L)
check("no bundle root: usage", ru2$status == 1L && grepl("usage: Rscript hal_effective_psdiag.R <bundle_root>", ru2$text, fixed = TRUE))
rb2 <- run(c(shQuote(ROOT), "--n-sim=0"), expect_status = 1L)
check("--n-sim=0 refused", rb2$status == 1L && grepl("bad --n-sim", rb2$text, fixed = TRUE))
rh <- run(c(shQuote(TMP), "--n-sim=3"), expect_status = 1L)
check("a root without results/raw/hal refused", rh$status == 1L && grepl("no results/raw/hal under", rh$text, fixed = TRUE))
NOD <- file.path(TMP, "no_data"); dir.create(file.path(NOD, "results", "raw", "hal"), recursive = TRUE)
rnd <- run(c(shQuote(NOD), "--n-sim=3"), expect_status = 1L)
check("a root without data/sim refused", rnd$status == 1L && grepl("no data/sim under", rnd$text, fixed = TRUE))
dir.create(file.path(NOD, "data", "sim"), recursive = TRUE)
rng <- run(c(shQuote(NOD), "--n-sim=3"), expect_status = 1L)
check("no gated scenario and no --scenarios refused", rng$status == 1L && grepl("no expected scenario", rng$text, fixed = TRUE))
rtx <- run(c(shQuote(ROOT), shQuote(file.path(TMP, "x.txt")), "--n-sim=3"), expect_status = 1L)
check("an output not ending in .rds refused", rtx$status == 1L && grepl("must end in .rds", rtx$text, fixed = TRUE) &&
        !file.exists(file.path(TMP, "x.txt")))
rof <- run(c(shQuote(ROOT), shQuote(file.path(TMP, "no_such_folder", "x.rds")), "--n-sim=3"), expect_status = 1L)
check("an output folder that does not exist refused", rof$status == 1L && grepl("output folder does not exist", rof$text, fixed = TRUE))
check("top-level refusals left the output alone", identical(unname(tools::md5sum(OUT)), out_md5) && !length(dot_files()))

# ---- 7. --scenarios, the name by status, recorded failures ------------------------------------------
section("7. --scenarios, default name by status, recorded failures")
# leaving out a gated scenario makes the run PARTIAL: the reader expects every gated scenario
rs <- run(c(shQuote(ROOT), "--n-sim=3", "--scenarios=higher"), expect_status = 1L)
check("--scenarios leaving out a gated scenario: refused as PARTIAL, the scenario named, output untouched",
      rs$status == 1L && grepl("gated scenario(s) left out by --scenarios: lowerOut", rs$text, fixed = TRUE) &&
        identical(unname(tools::md5sum(OUT)), out_md5) && !file.exists(OUT_PARTIAL))
rs2 <- run(c(shQuote(ROOT), "--n-sim=3", "--scenarios=higher", "--allow-partial"))
ps2 <- if (file.exists(OUT_PARTIAL)) readRDS(OUT_PARTIAL) else NULL
check("... with --allow-partial: the _PARTIAL name, status PARTIAL, the left-out scenario recorded, reader's file untouched",
      rs2$status == 0L && !is.null(ps2) && identical(attr(ps2, "hal_effective_info")$status, "PARTIAL") &&
        identical(attr(ps2, "hal_effective_info")$scenarios_left_out, "lowerOut") && all(ps2$scenario == "higher") &&
        identical(unname(tools::md5sum(OUT)), out_md5))
unlink(OUT_PARTIAL)
rs3 <- run(c(shQuote(ROOT), shQuote(OUT), "--n-sim=3", "--scenarios=higher", "--allow-partial"), expect_status = 1L)
check("... and it may not take the reader's name", rs3$status == 1L && grepl("PARTIAL file may not take the name", rs3$text) &&
        identical(unname(tools::md5sum(OUT)), out_md5))
# the default name follows the status, not the flag
rap <- run(c(shQuote(ROOT), "--n-sim=3", "--allow-partial"))
check("--allow-partial with every cell complete: status COMPLETE under the reader's name, no _PARTIAL file",
      rap$status == 0L && !file.exists(OUT_PARTIAL) && identical(attr(readRDS(OUT), "hal_effective_info")$status, "COMPLETE") &&
        isTRUE(all.equal(readRDS(OUT), x, check.attributes = FALSE)))
# a deterministic failure: a marker and no rep file (the final collect then exits 5)
e2f <- file.path(RES, "raw", "hal", "lowerOut", "rep_0002.error.rds")
keep(r2f); unlink(r2f); saveRDS(list(error = "toy deterministic failure"), e2f)
re1 <- run(c(shQuote(ROOT), "--n-sim=3"), expect_status = 1L)
check("a missing replicate with a failure marker: refused by default, the marker and the flag named",
      re1$status == 1L && grepl("lowerOut (2 of 3)", re1$text, fixed = TRUE) &&
        grepl("1 missing replicate(s) have a deterministic-failure marker", re1$text, fixed = TRUE) &&
        grepl("--accept-recorded-failures", re1$text, fixed = TRUE))
re2 <- run(c(shQuote(ROOT), "--n-sim=3", "--accept-recorded-failures"))
xe <- readRDS(OUT); ie <- attr(xe, "hal_effective_info")
check("--accept-recorded-failures: the reader's name, status COMPLETE_RECORDED_FAILURES, the failure listed",
      re2$status == 0L && identical(ie$status, "COMPLETE_RECORDED_FAILURES") && isTRUE(ie$accept_recorded_failures) &&
        identical(paste(ie$recorded_failures$scenario, ie$recorded_failures$Data_ID), "lowerOut 2") &&
        all(xe$cell_complete) && identical(paste(xe$scenario, xe$Data_ID), c("higher 1", "higher 2", "higher 3", "lowerOut 1")) &&
        identical(ie$cells$recorded_failures_accepted, c(0L, 1L)) && !file.exists(OUT_PARTIAL))
check("... which the reader accepts", RL$rr_hal_eff_status(xe) %in% RL$RR_HAL_EFF_OK)
unlink(e2f)
re3 <- run(c(shQuote(ROOT), "--n-sim=3", "--accept-recorded-failures"), expect_status = 1L)
check("--accept-recorded-failures never accepts a missing replicate without a marker",
      re3$status == 1L && grepl("lowerOut (2 of 3)", re3$text, fixed = TRUE) && !grepl("deterministic-failure marker", re3$text))
restore(r2f)
rf <- run(c(shQuote(ROOT), "--n-sim=3"))
check("final state: complete file back, inputs unchanged", rf$status == 0L && identical(before, all_md5()) &&
        isTRUE(all.equal(readRDS(OUT), x, check.attributes = FALSE)))

cat(sprintf("\n%d passed, %d failed\n", PASS, length(FAILED)))
if (length(FAILED)) { cat("failed:", paste(FAILED, collapse = "; "), "\n"); quit(save = "no", status = 1) }
