# =============================================================================
# m_oal.R -- outcome-adaptive LASSO (Shortreed & Ertefaie 2017), IPTW. One row:
#   OAL_IPTW
#
# Ported from run_outcome_adaptive_lasso() in reference/original_scripts/oal_nhanes_scenario.R.
# Unchanged:
#   - adaptive weights |beta_xy|^(-gamma) from lm(Y ~ A + W);
#   - lqa adaptive-lasso PS over lambda = n^(-26, -24, ..., -18), gamma = 2(2 - l + 1);
#   - tuning by weighted absolute mean difference (wAMD);
#   - Hajek IPTW risk difference, NO PS truncation;
#   - 200 nonparametric bootstrap resamples that repeat the whole selection;
#     SE = SD of the draws; interval = 2.5th/97.5th percentiles.
# Changes:
#   [CHANGED, robustness] an lqa fit that fails at one lambda of the grid (the
#     Cholesky error 'leading minor of order k is not positive') now gives that
#     lambda wAMD = Inf, so the best remaining lambda is used. In 2025 such a
#     failure made the point estimate fail (about 1% of replicates were lost)
#     and made the bootstrap draw NA (most replicates lost a few of their 200
#     draws). The same rule applies to the point fit and to every bootstrap
#     resample, so the bootstrap SE and interval can differ from 2025 even when
#     the point fit is unaffected. Recorded: N_Lambda_Failed (point fit),
#     N_Boot_Draws_With_Lambda_Fallback and N_Boot_Lambda_Failed (bootstrap).
#     Fits without any lqa failure are unchanged (tests/test_equivalence.R).
#   the bootstrap loop checkpoints (resumes after interruption, same draws);
#   PS overlap diagnostics, selected variables and the PS vector are recorded;
#   Wald interval columns added; bootstrap error count and first message kept.
# =============================================================================

method_oal <- function(sim_data, prep, cfg, ckpt_prefix = NULL) {
  suppressPackageStartupMessages(library(lqa))
  data <- prep$analysis_df
  cov_names <- prep$cov_names
  proxy_cov_names <- prep$proxy_names
  exposure_var <- "exposure"; outcome_var <- "outcome"
  n_boot <- cfg$n_boot
  lambda_grid <- cfg$oal_lambda_grid
  gamma_factor <- cfg$oal_gamma_factor
  start_time <- proc.time()

  specified_cov <- setdiff(cov_names, proxy_cov_names)

  calculate_ate_oal <- function(current_data, covs, is_point_estimate = FALSE) {
    Y <- current_data[[outcome_var]]
    A <- current_data[[exposure_var]]
    W <- current_data[, covs, drop = FALSE]
    n <- nrow(current_data)

    outcome_formula <- as.formula(paste("Y ~ A + ."))
    lm_outcome <- lm(outcome_formula, data = data.frame(Y, A, W))
    beta_xy <- coef(lm_outcome)[-c(1, 2)]
    beta_xy[is.na(beta_xy)] <- 0

    gamma_vals <- 2 * (gamma_factor - lambda_grid + 1)
    wAMD_vec <- numeric(length(lambda_grid))
    ps_formula <- as.formula(paste("A ~ ."))

    n_lambda_failed <- 0L
    for (i in seq_along(lambda_grid)) {
      wAMD_vec[i] <- tryCatch({
        al_weights <- abs(beta_xy)^(-gamma_vals[i])
        al_weights[!is.finite(al_weights)] <- 1e9
        oal_penalty <- lqa::adaptive.lasso(lambda = n^(lambda_grid[i]), al.weights = al_weights)
        logit_oal <- lqa::lqa.formula(ps_formula, data = data.frame(A, W), penalty = oal_penalty, family = binomial(logit))
        propensity_scores <- predict(logit_oal, type = "response")
        weights <- ifelse(A == 1, 1 / propensity_scores, 1 / (1 - propensity_scores))
        diff_vec <- sapply(W, function(cov) abs(weighted.mean(cov[A == 1], weights[A == 1]) - weighted.mean(cov[A == 0], weights[A == 0])))
        sum(diff_vec * abs(beta_xy), na.rm = TRUE)
      }, error = function(e) { n_lambda_failed <<- n_lambda_failed + 1L; Inf })
    }
    if (all(!is.finite(wAMD_vec))) stop("OAL: the lqa fit failed at every lambda of the grid")

    optimal_lambda_val <- lambda_grid[which.min(wAMD_vec)]
    optimal_gamma <- gamma_vals[which.min(wAMD_vec)]
    final_al_weights <- abs(beta_xy)^(-optimal_gamma)
    final_al_weights[!is.finite(final_al_weights)] <- 1e9
    final_oal_penalty <- lqa::adaptive.lasso(lambda = n^(optimal_lambda_val), al.weights = final_al_weights)
    final_logit_oal <- lqa::lqa.formula(ps_formula, data = data.frame(A, W), penalty = final_oal_penalty, family = binomial(logit))
    final_propensity_scores <- predict(final_logit_oal, type = "response")
    final_weights <- ifelse(A == 1, 1 / final_propensity_scores, 1 / (1 - final_propensity_scores))

    y1_mean <- weighted.mean(Y[A == 1], final_weights[A == 1])
    y0_mean <- weighted.mean(Y[A == 0], final_weights[A == 0])
    ate <- y1_mean - y0_mean

    if (!is_point_estimate) attr(ate, "n_lambda_failed") <- n_lambda_failed
    if (is_point_estimate) {
      model_coefs <- coef(final_logit_oal)
      selected_vars <- names(model_coefs[model_coefs != 0])
      n_specified_cov <- length(intersect(selected_vars, specified_cov))
      n_proxies <- length(intersect(selected_vars, proxy_cov_names))
      return(list(ate = ate, n_specified_cov = n_specified_cov, n_proxies = n_proxies,
                  ps = as.numeric(final_propensity_scores), A = A,
                  lambda = optimal_lambda_val, n_lambda_failed = n_lambda_failed,
                  selected = selected_vars))
    }
    return(ate)
  }

  point_results <- calculate_ate_oal(data, cov_names, is_point_estimate = TRUE)
  ate_point <- point_results$ate
  ps_diag <- tryCatch(cbind(PS_model = "oal", ps_summary(point_results$ps, point_results$A)),
                      error = function(e) NULL)

  point_sec <- elapsed_since(start_time)
  # sample() runs outside the error handler, exactly as in 2025.
  boot_stat <- function() {
    idx <- sample(nrow(data), replace = TRUE)
    v <- tryCatch(calculate_ate_oal(data[idx, ], cov_names), error = function(e) {
      stat_errors$n <- stat_errors$n + 1L
      if (is.na(stat_errors$first)) stat_errors$first <- conditionMessage(e)
      NA
    })
    nf <- attr(v, "n_lambda_failed")
    if (!is.null(nf) && nf > 0) {
      stat_errors$lambda_failed <- stat_errors$lambda_failed + nf
      stat_errors$draws_fallback <- stat_errors$draws_fallback + 1L
    }
    as.numeric(v)
  }
  stat_errors <- new.env(); stat_errors$n <- 0L; stat_errors$first <- NA_character_
  stat_errors$lambda_failed <- 0L; stat_errors$draws_fallback <- 0L
  ckpt_file <- if (is.null(ckpt_prefix)) NULL else paste0(ckpt_prefix, "_oal_boot.rds")
  ate_boots <- boot_loop(n_boot, boot_stat, ckpt_file = ckpt_file,
                         every = cfg$boot_checkpoint_every,
                         fingerprint = list(method = "oal", n = nrow(data), point = ate_point,
                                            n_boot = n_boot, code = cfg$code_md5),
                         state = stat_errors)
  boot_elapsed <- attr(ate_boots, "elapsed_total")
  resumed_from <- attr(ate_boots, "resumed_from")
  ate_boots <- as.numeric(ate_boots)
  success_boots <- sum(!is.na(ate_boots))
  draws_ok <- ate_boots[!is.na(ate_boots)]
  ci <- pct_ci(draws_ok)

  # point fit + bootstrap, the bootstrap including any time before a resume
  comp_time <- point_sec + boot_elapsed
  rows <- result_row("OAL_IPTW", "oal_iptw", ate_point, sd(draws_ok), ci[1], ci[2],
                     "percentile-bootstrap", comp_time,
                     N_Selected_Specified_Cov = point_results$n_specified_cov,
                     N_Specified_Cov_Considered = length(specified_cov),
                     N_Selected_Proxies = point_results$n_proxies,
                     N_Proxies_Considered = length(proxy_cov_names),
                     N_Successful_Boots = success_boots,
                     N_Boot_Errors = stat_errors$n, Boot_First_Error = stat_errors$first,
                     Boot_Resumed_From = resumed_from,
                     Lambda_Exponent = point_results$lambda,
                     N_Lambda_Failed = point_results$n_lambda_failed,
                     N_Boot_Draws_With_Lambda_Fallback = stat_errors$draws_fallback,
                     N_Boot_Lambda_Failed = stat_errors$lambda_failed)
  # The checkpoint is deleted by the runner only AFTER the result file is saved.
  list(rows = rows, extras = list(boot_draws = ate_boots, ps_diag = ps_diag,
                                  selected = point_results$selected,
                                  ps = store_prob(point_results$ps)))
}
