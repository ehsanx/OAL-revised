# =============================================================================
# 01_build_dgp.R -- fit the generating models on the anchor and calibrate each
# scenario. Writes data/dgp/dgp_<scenario>.rds and data/dgp/dgp_report.txt
# (the report always covers every DGP present in data/dgp).
#
#   Rscript scripts/01_build_dgp.R [scenarios]     (default: all four)
# Runs in seconds. Rebuilding a scenario with a DIFFERENT result invalidates its
# gate; an identical rebuild leaves the existing file (and gate) untouched.
# =============================================================================

source("R/setup.R")
cfg <- CFG
oalr_guard_reduced(cfg)
args <- commandArgs(trailingOnly = TRUE)
scen_names <- if (length(args)) strsplit(args[1], ",")[[1]] else cfg$scenario_names

anchor <- load_anchor(cfg)
log_msg("anchor: n = ", nrow(anchor$full), ", md5 ", anchor$md5,
        ", observed exposure prevalence ", round(mean(anchor$full$exposure), 4),
        ", observed outcome prevalence ", round(mean(anchor$full$outcome), 4))
dir.create(cfg$dgp_dir, recursive = TRUE, showWarnings = FALSE)

for (s in scen_names) {
  scen <- get_scenario(cfg, s)
  dgp <- build_dgp(anchor, scen, cfg)
  old <- if (file.exists(dgp_file(cfg, s))) tryCatch(readRDS(dgp_file(cfg, s)), error = function(e) NULL) else NULL
  if (!is.null(old) && identical(dgp_content_md5(old), dgp_content_md5(dgp))) {
    log_msg(s, ": DGP unchanged; existing file and gate kept")
    next
  }
  # a changed DGP invalidates its gate, gate report and oracle file
  unlink(file.path(cfg$dgp_dir, c(paste0("GATE_PASSED_", s), paste0("dgp_check_", s, ".txt"),
                                  paste0("oracle_", s, ".rds"))))
  save_atomic(dgp, dgp_file(cfg, s))
  log_msg("built ", s, ": true RD ", signif(dgp$truth$RD, 6), ", expected crude bias ",
          round(dgp$expected$crude_bias, 5), ", expected AUC ", round(dgp$expected$auc_true_ps, 4))
}

# ---- report over every DGP on disk ------------------------------------------------
report <- c(sprintf("DGP report  (%s)", format(Sys.time())),
            sprintf("anchor n = %d, md5 = %s", nrow(anchor$full), anchor$md5),
            sprintf("replicate size = %d, replicates = %d, min_freq screen = %d",
                    cfg$replicate_size, cfg$n_sim, cfg$min_freq), "")
for (s in cfg$scenario_names) {
  f <- dgp_file(cfg, s)
  if (!file.exists(f)) next
  dgp <- readRDS(f); scen <- dgp$scenario; e <- dgp$expected; tr <- dgp$truth; fl <- dgp$floor
  report <- c(report,
    sprintf("== %s (%s) ==", s, scen$label),
    sprintf("  targets: exposure %.3f, outcome %.3f, conditional OR %.2f", scen$exposure_prev, scen$outcome_prev, scen$effect_or),
    sprintf("  expected: exposure %.4f, outcome %.4f", e$exposure_prev, e$outcome_prev),
    sprintf("  intercepts: exposure %.4f, outcome %.4f; simple.count outcome coef %.4f (x%g of fitted %.4f)",
            dgp$delta_a, dgp$delta_y, dgp$coef_out_true["simple.count"], dgp$mm_out_simple_count,
            dgp$coef_out_fitted["simple.count"]),
    sprintf("  TRUE marginal RD = %.6f   RR = %.4f   marginal OR = %.4f", tr$RD, tr$RR, tr$OR_marginal),
    sprintf("  expected crude RD = %.5f  => expected crude (confounding) bias = %+.5f", e$crude_RD, e$crude_bias),
    sprintf("  expected AUC of the true exposure score for the simulated exposure = %.4f", e$auc_true_ps),
    sprintf("  (same score vs the OBSERVED anchor exposure, in-sample = %.4f)", e$auc_true_ps_anchor_observed),
    sprintf("  true PS quantiles (0, .1%%, 1%%, 5%%, 50%%, 95%%, 99%%, 99.9%%, 100%%): %s",
            paste(sprintf("%.4f", e$ps_quantiles), collapse = " ")),
    sprintf("  outcome side: AUC of the outcome score %.4f; P(Y=1) < 0.01 for %.1f%% and > 0.99 for %.1f%% of anchor rows",
            e$auc_outcome_score, 100 * e$share_pY_below_0.01, 100 * e$share_pY_above_0.99),
    sprintf("  proxy count: OR per proxy %.2f in the outcome model (after x%g), %.2f in the exposure model",
            e$simple_count_OR_outcome, dgp$mm_out_simple_count, e$simple_count_OR_exposure),
    sprintf("  expected duplicated rows per replicate (resampling with replacement): %.0f of %d",
            e$expected_duplicate_rows, dgp$replicate_size),
    if (!is.null(fl$bias_gcomp)) c(sprintf(
      "  bias floor after screening (%d of %d count proxies survive in a typical replicate): g-comp %+.5f, IPTW %+.5f, AIPW %+.5f",
      fl$n_count_proxies_kept, fl$n_count_proxies, fl$bias_gcomp, fl$bias_iptw, fl$bias_aipw),
      sprintf("  same floor if the working models also had the six lab transforms l1-l6: g-comp %+.5f, IPTW %+.5f, AIPW %+.5f",
              fl$labs_bias_gcomp, fl$labs_bias_iptw, fl$labs_bias_aipw))
    else paste("  bias floor: not computed:", fl$error),
    "")
}
writeLines(report, file.path(cfg$dgp_dir, "dgp_report.txt"))
cat(report, sep = "\n")
log_msg("wrote ", file.path(cfg$dgp_dir, "dgp_report.txt"))
