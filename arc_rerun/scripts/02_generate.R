# =============================================================================
# 02_generate.R -- write the replicate datasets.
#
#   Rscript scripts/02_generate.R [scenarios] [reps]
#     scenarios  comma-separated (default: all four)
#     reps       "1-1000" style (default: 1..n_sim)
#
# For replicate r of scenario s writes
#   data/sim/<s>/data_<r>.rds   the analysis dataset (same columns as the 2025
#                               replicates: id, investigator covariates, the 142
#                               proxies, exposure, outcome)
#   data/sim/<s>/truth_<r>.rds  anchor row, true P(A=1|W), P(Y=1|A=0,W), P(Y=1|A=1,W)
# and data/sim/<s>/manifest.rds with one summary row per replicate.
# Each replicate depends only on (dgp_seed, scenario id, r): rerunning any
# subset reproduces the same files, so the manifest (which records each file's
# checksum) and therefore the gate stay valid. If anything differs, the
# manifest changes and run_method.R refuses to start until the gate is re-run.
# =============================================================================

source("R/setup.R")
cfg <- CFG
oalr_guard_reduced(cfg)
args <- commandArgs(trailingOnly = TRUE)
scen_names <- if (length(args) >= 1) strsplit(args[1], ",")[[1]] else cfg$scenario_names
reps <- if (length(args) >= 2) parse_reps(args[2]) else seq_len(cfg$n_sim)
if (any(reps < 1 | reps > cfg$n_sim)) stop("replicates must lie in 1..", cfg$n_sim)

anchor <- load_anchor(cfg)
for (s in scen_names) {
  dgp <- read_dgp(cfg, s)
  if (!identical(dgp$anchor_md5, anchor$md5)) stop("DGP for ", s, " was built from a different anchor")
  if (dgp$replicate_size != cfg$replicate_size) stop("DGP for ", s, " has a different replicate size; rebuild it")
  dir.create(sim_dir(cfg, s), recursive = TRUE, showWarnings = FALSE)
  t0 <- proc.time()
  summ <- vector("list", length(reps))
  for (k in seq_along(reps)) {
    g <- generate_replicate(dgp, anchor, reps[k], cfg)
    save_atomic(g$data, data_file(cfg, s, reps[k]))
    save_atomic(g$truth, truth_file(cfg, s, reps[k]))
    g$summary$data_md5 <- file_md5(data_file(cfg, s, reps[k]))
    g$summary$truth_md5 <- file_md5(truth_file(cfg, s, reps[k]))
    summ[[k]] <- g$summary
  }
  summ <- do.call(rbind, summ)
  # Merge with any existing manifest (rows for other replicates are kept).
  mf <- file.path(sim_dir(cfg, s), "manifest.rds")
  if (file.exists(mf)) {
    old <- readRDS(mf)
    summ <- rbind(old[!old$rep %in% summ$rep, , drop = FALSE], summ)
  }
  summ <- summ[order(summ$rep), ]
  rownames(summ) <- NULL   # deterministic: regenerating identical data gives an identical manifest
  save_atomic(summ, mf)
  log_msg(s, ": wrote ", length(reps), " replicates in ", round(elapsed_since(t0)), "s; ",
          "mean exposure prev ", round(mean(summ$prev_A), 4), ", outcome prev ", round(mean(summ$prev_Y), 4),
          ", crude RD ", round(mean(summ$crude_RD, na.rm = TRUE), 5),
          ", AUC(true PS) ", round(mean(summ$auc_true_ps, na.rm = TRUE), 4))
}
