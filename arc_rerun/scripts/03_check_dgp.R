# =============================================================================
# 03_check_dgp.R -- the GATE. Estimation jobs refuse to start for a scenario
# unless this script has passed for it. It writes data/dgp/GATE_PASSED_<s>
# holding the content checksum of the DGP and the checksum of the replicate
# manifest it checked (which lists every data and truth file's checksum), so
# any later change to either invalidates the gate.
#
#   Rscript scripts/03_check_dgp.R [scenarios]
#
# Hard checks (any failure => exit status 1, no GATE_PASSED file):
#   H0  INDEPENDENT recomputation: both anchor models are refit on a
#       row-permuted anchor and predicted back; P(A=1|W), P(Y=1|A=0,W) and
#       P(Y=1|A=1,W) must equal the DGP's vectors row by row. This is what
#       catches a Plasmode-0.1.0-style misalignment inside the generator.
#   H1  every replicate file and truth file exists and has n rows
#   H2  every replicate: all analysis covariates equal the anchor rows recorded
#       in truth_<r>.rds; the proxy count recomputed from the replicate's own
#       proxies equals the anchor's; the stored P(A=1|W) equals the
#       independently recomputed value for those rows
#   H3  the independently recomputed exposure score separates the simulated
#       exposure: mean AUC >= 0.65 (the 2025 defect gave 0.52; correct ~0.75)
#   H4  null scenarios have true RD exactly 0
# Statistical checks (need >= 50 replicates; |z| <= 4 against Monte Carlo error):
#   S1  mean exposure and outcome prevalence = targets
#   S2  mean AUC = the exact expected AUC
#   S3  mean crude RD = the exact expected crude RD
#   S4  oracle g-computation (true outcome model refit per replicate) is unbiased
#   S5  oracle IPTW (true exposure model refit per replicate) is unbiased
# Design checks (need >= 50 replicates; wide margins):
#   D1  null scenarios: crude bias / empirical SD of the crude RD >= 2
#       (correct design ~4-5.5; the 2025 data ~0.3)
#   D2  at least 10 of the 34 covariate columns have |SMD| > 0.1 between the
#       simulated exposure groups (correct ~20; the 2025 data 0)
# Reported only: coefficient recovery, PS range, the bias floor (01_build_dgp).
# The per-replicate oracle estimates are saved to data/dgp/oracle_<s>.rds.
# =============================================================================

source("R/setup.R")
cfg <- CFG
oalr_guard_reduced(cfg)
args <- commandArgs(trailingOnly = TRUE)
scen_names <- if (length(args)) strsplit(args[1], ",")[[1]] else cfg$scenario_names

anchor <- load_anchor(cfg)
fm <- dgp_formulas(anchor)
fd <- anchor$full
cmp_cols <- setdiff(anchor$analysis_cols, c("exposure", "outcome"))
cov_mm <- model.matrix(as.formula(paste("~", paste(cfg$inv_covs, collapse = "+"))), fd)[, -1]

z_ok <- function(x, target, code, text) {
  x <- x[!is.na(x)]
  m <- mean(x); mcse <- sd(x) / sqrt(length(x))
  z <- if (mcse > 0) (m - target) / mcse else if (abs(m - target) < 1e-12) 0 else Inf
  pass <- is.finite(z) && abs(z) <= 4
  list(pass = pass, line = sprintf("  %-4s %-34s mean %+.5f  target %+.5f  MCSE %.5f  z %+.2f  %s",
                                   code, text, m, target, mcse, z, if (pass) "PASS" else "FAIL"))
}
pf <- function(ok) if (isTRUE(ok)) "PASS" else "FAIL"

all_pass <- TRUE
for (s in scen_names) {
  flag <- file.path(cfg$dgp_dir, paste0("GATE_PASSED_", s))
  # The existing flag stays in place while the check runs (tasks starting now
  # are not disturbed); it is replaced on PASS and removed on FAIL.
  dgp <- read_dgp(cfg, s)
  mf <- tryCatch(readRDS(file.path(sim_dir(cfg, s), "manifest.rds")), error = function(e) NULL)
  scen <- dgp$scenario
  R <- cfg$n_sim
  lines <- sprintf("== %s (%s): %d replicates of n = %d   [%s] ==", s, scen$label, R,
                   cfg$replicate_size, format(Sys.time(), "%Y-%m-%d %H:%M"))
  pass <- TRUE
  t0 <- proc.time()

  # ---- H0: independent recomputation of the DGP vectors -----------------------
  ind <- dgp_recompute(dgp, anchor)
  dev <- c(lp_a = max(abs(ind$lp_a - dgp$lp_a)), pA = max(abs(ind$pA - dgp$pA)),
           pY0 = max(abs(ind$pY0 - dgp$pY0)), pY1 = max(abs(ind$pY1 - dgp$pY1)))
  h0 <- all(dev[c("pA", "pY0", "pY1")] < 1e-8) && dev[["lp_a"]] < 1e-6
  lines <- c(lines, sprintf("  H0   independent refit reproduces P(A=1|W), P(Y|A,W) row by row (max dev %.1e)   %s",
                            max(dev), pf(h0)))
  pass <- pass && h0

  # ---- H1, H2 (and the per-replicate statistics) -----------------------------------
  summ <- vector("list", R); h_fail <- character(0)
  smd_pool <- NULL
  oracle <- matrix(NA_real_, R, 2, dimnames = list(NULL, c("gcomp", "iptw")))
  coef_exp <- matrix(NA_real_, R, length(dgp$coef_exp_true))
  run_stats <- R >= 50
  for (r in seq_len(R)) {
    fdat <- data_file(cfg, s, r); ftru <- truth_file(cfg, s, r)
    if (!file.exists(fdat) || !file.exists(ftru)) { h_fail <- c(h_fail, sprintf("H1 rep %d missing", r)); next }
    if (!is.null(mf) && "data_md5" %in% names(mf)) {
      mrow <- mf[mf$rep == r, , drop = FALSE]
      if (nrow(mrow) != 1 || !identical(file_md5(fdat), mrow$data_md5) || !identical(file_md5(ftru), mrow$truth_md5)) {
        h_fail <- c(h_fail, sprintf("H1 rep %d differs from the manifest checksum", r)); next
      }
    }
    d <- readRDS(fdat); tr <- readRDS(ftru)
    if (nrow(d) != cfg$replicate_size || nrow(tr) != cfg$replicate_size) {
      h_fail <- c(h_fail, sprintf("H1 rep %d has wrong row count", r)); next
    }
    rows <- tr$anchor_row
    same_cov <- isTRUE(all.equal(d[, cmp_cols], fd[rows, cmp_cols], check.attributes = FALSE))
    same_count <- isTRUE(all(rowSums(d[anchor$sel.proxy]) == fd$simple.count[rows]))
    same_pA <- isTRUE(max(abs(tr$pA - ind$pA[rows])) < 1e-8)
    same_pY <- isTRUE(max(abs(tr$pY0 - ind$pY0[rows])) < 1e-8 && max(abs(tr$pY1 - ind$pY1[rows])) < 1e-8)
    if (!(same_cov && same_count && same_pA && same_pY)) {
      h_fail <- c(h_fail, sprintf("H2 rep %d misaligned (cov %s, count %s, pA %s, pY %s)",
                                  r, same_cov, same_count, same_pA, same_pY))
    }
    A <- d$exposure; Y <- d$outcome
    summ[[r]] <- data.frame(rep = r, prev_A = mean(A), prev_Y = mean(Y),
                            crude = mean(Y[A == 1]) - mean(Y[A == 0]),
                            auc = auc_binary(ind$lp_a[rows], A))
    if (r <= 20) {
      mm <- cov_mm[rows, , drop = FALSE]
      smd <- apply(mm, 2, function(v) {
        s2 <- (var(v[A == 1]) + var(v[A == 0])) / 2
        if (s2 > 0) (mean(v[A == 1]) - mean(v[A == 0])) / sqrt(s2) else NA
      })
      smd_pool <- rbind(smd_pool, smd)
    }
    if (run_stats) {
      od <- fd[rows, ]; od$exposure <- A; od$outcome <- Y
      fo <- suppressWarnings(glm(fm$out, family = binomial(), data = od))
      fe <- suppressWarnings(glm(fm$exp, family = binomial(), data = od))
      d1 <- od; d1$exposure <- 1; d0 <- od; d0$exposure <- 0
      oracle[r, "gcomp"] <- mean(predict(fo, d1, type = "response") - predict(fo, d0, type = "response"))
      ps <- fitted(fe)
      oracle[r, "iptw"] <- weighted.mean(Y[A == 1], 1 / ps[A == 1]) - weighted.mean(Y[A == 0], 1 / (1 - ps[A == 0]))
      cf <- coef(fe); if (length(cf) == ncol(coef_exp)) coef_exp[r, ] <- cf
    }
  }
  summ <- do.call(rbind, summ)
  if (length(h_fail)) {
    pass <- FALSE
    lines <- c(lines, sprintf("  H1/H2 FAIL: %d problem(s); first: %s", length(h_fail), paste(head(h_fail, 5), collapse = "; ")))
  } else {
    lines <- c(lines, "  H1   all files present, correct size                                            PASS",
               sprintf("  H2   every replicate: %d covariates, proxy count, P(A|W), P(Y|A,W) aligned          PASS",
                       length(cmp_cols)))
  }

  # ---- H3, H4 -----------------------------------------------------------------
  if (!is.null(summ) && nrow(summ)) {
    h3 <- mean(summ$auc, na.rm = TRUE) >= 0.65
    lines <- c(lines, sprintf("  H3   mean AUC(independent exposure score, simulated exposure) = %.4f (>= 0.65)  %s",
                              mean(summ$auc, na.rm = TRUE), pf(h3)))
    pass <- pass && h3
  }
  h4 <- scen$effect_or != 1 || abs(dgp$truth$RD) < 1e-12
  lines <- c(lines, sprintf("  H4   true RD = %.6f %s", dgp$truth$RD,
                            if (scen$effect_or == 1) paste("(null)", pf(h4)) else "(non-null scenario)"))
  pass <- pass && h4

  # ---- statistical and design checks -------------------------------------------
  smd_mean <- if (!is.null(smd_pool)) abs(colMeans(smd_pool)) else NULL
  if (!is.null(summ) && nrow(summ) >= 50 && !length(h_fail)) {
    chk <- list(
      z_ok(summ$prev_A, scen$exposure_prev, "S1a", "exposure prevalence"),
      z_ok(summ$prev_Y, scen$outcome_prev, "S1b", "outcome prevalence"),
      z_ok(summ$auc, dgp$expected$auc_true_ps, "S2", "AUC vs exact expectation"),
      z_ok(summ$crude, dgp$expected$crude_RD, "S3", "crude RD vs exact expectation"),
      z_ok(oracle[, "gcomp"], dgp$truth$RD, "S4", "oracle g-computation vs truth"),
      z_ok(oracle[, "iptw"], dgp$truth$RD, "S5", "oracle IPTW vs truth"))
    for (k in seq_along(chk)) { lines <- c(lines, chk[[k]]$line); pass <- pass && chk[[k]]$pass }
    ratio <- (mean(summ$crude) - dgp$truth$RD) / sd(summ$crude)
    d1 <- scen$effect_or != 1 || ratio >= 2
    lines <- c(lines, sprintf("  D1   crude bias / SD of crude RD = %.2f (>= 2 in null scenarios)              %s",
                              ratio, if (scen$effect_or != 1) "(non-null: reported)" else pf(d1)))
    n_imb <- sum(smd_mean > 0.1, na.rm = TRUE)
    d2 <- n_imb >= 10
    lines <- c(lines, sprintf("  D2   covariate columns with |SMD| > 0.1 between simulated arms: %d of %d (>= 10)   %s",
                              n_imb, length(smd_mean), pf(d2)))
    pass <- pass && d1 && d2
    b_true <- c(dgp$delta_a, dgp$coef_exp_true[-1])   # calibrated intercept + fitted slopes
    zc <- (colMeans(coef_exp, na.rm = TRUE) - b_true) /
      (apply(coef_exp, 2, sd, na.rm = TRUE) / sqrt(colSums(!is.na(coef_exp))))
    names(zc) <- names(dgp$coef_exp_true)
    top <- head(sort(abs(zc), decreasing = TRUE), 3)
    lines <- c(lines, sprintf("  info coefficient recovery, exposure model: max |z| = %.2f over %d coefficients; largest: %s (reported only)",
                              max(abs(zc), na.rm = TRUE), length(zc),
                              paste(sprintf("%s %.1f", names(top), top), collapse = ", ")))
    save_atomic(data.frame(rep = seq_len(R), oracle_gcomp = oracle[, "gcomp"], oracle_iptw = oracle[, "iptw"],
                           crude = summ$crude[match(seq_len(R), summ$rep)], true_RD = dgp$truth$RD),
                file.path(cfg$dgp_dir, paste0("oracle_", s, ".rds")))
  } else {
    lines <- c(lines, sprintf("  S1-S5, D1-D2 skipped (%d replicates; need >= 50)", if (is.null(summ)) 0 else nrow(summ)))
  }

  # ---- descriptive -----------------------------------------------------------
  if (!is.null(summ) && nrow(summ) > 1) {
    lines <- c(lines,
      sprintf("  info expected crude bias %+.5f; empirical SD of crude RD %.5f",
              dgp$expected$crude_bias, sd(summ$crude)),
      sprintf("  info mean exposure prev %.4f, outcome prev %.4f, AUC %.4f (expected %.4f)",
              mean(summ$prev_A), mean(summ$prev_Y), mean(summ$auc, na.rm = TRUE), dgp$expected$auc_true_ps))
  }
  if (!is.null(smd_mean)) {
    lines <- c(lines, sprintf("  info covariate |SMD| between simulated arms (first %d reps): median %.3f",
                              nrow(smd_pool), median(smd_mean, na.rm = TRUE)))
  }
  if (!is.null(dgp$floor$bias_gcomp)) {
    lines <- c(lines, sprintf("  info bias floor after proxy screening: g-comp %+.5f, IPTW %+.5f, AIPW %+.5f",
                              dgp$floor$bias_gcomp, dgp$floor$bias_iptw, dgp$floor$bias_aipw))
  }
  lines <- c(lines,
    sprintf("  info true PS range %.5f to %.5f; share of anchor rows with PS < 0.01: %.4f",
            min(dgp$pA), max(dgp$pA), mean(dgp$pA < 0.01)),
    sprintf("  time %ds", round(elapsed_since(t0))),
    sprintf("  RESULT: %s", if (pass) "PASS" else "FAIL"), "")
  cat(lines, sep = "\n")
  writeLines(lines, file.path(cfg$dgp_dir, paste0("dgp_check_", s, ".txt")))
  if (pass) {
    tmp <- paste0(flag, ".tmp")
    writeLines(c(paste0("dgp_md5=", dgp_content_md5(dgp)),
                 paste0("manifest_md5=", file_md5(file.path(sim_dir(cfg, s), "manifest.rds"))),
                 paste0("replicates=", R), paste0("time=", format(Sys.time()))), tmp)
    file.rename(tmp, flag)
  } else {
    unlink(flag)
    all_pass <- FALSE
  }
}
# combined report over every scenario checked so far
parts <- file.path(cfg$dgp_dir, paste0("dgp_check_", cfg$scenario_names, ".txt"))
parts <- parts[file.exists(parts)]
flag_state <- vapply(cfg$scenario_names, function(s) {
  f <- file.path(cfg$dgp_dir, paste0("GATE_PASSED_", s))
  if (!file.exists(dgp_file(cfg, s))) return("no DGP")
  if (!file.exists(f)) return("NOT GATED")
  kv <- readLines(f); kv <- setNames(sub("^[^=]*=", "", kv), sub("=.*$", "", kv))
  ok <- identical(unname(kv["dgp_md5"]), dgp_content_md5(read_dgp(cfg, s))) &&
    identical(unname(kv["manifest_md5"]), file_md5(file.path(sim_dir(cfg, s), "manifest.rds")))
  if (ok) "gated" else "NOT GATED (data or DGP changed since the check)"
}, character(1))
writeLines(c(sprintf("DGP gate report (assembled %s)", format(Sys.time())),
             "Current gate status (authoritative; the sections below are the latest check of each scenario):",
             sprintf("  %-9s %s", names(flag_state), flag_state), "",
             unlist(lapply(parts, readLines))), file.path(cfg$dgp_dir, "dgp_check_report.txt"))
log_msg("gate report: ", file.path(cfg$dgp_dir, "dgp_check_report.txt"))
if (!all_pass) { log_msg("GATE FAILED"); quit(status = 1) }
log_msg("GATE PASSED for: ", paste(scen_names, collapse = ", "))
