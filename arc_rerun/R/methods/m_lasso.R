# =============================================================================
# m_lasso.R -- "LASSO" pipelines: outcome-LASSO screening, then an UNPENALIZED
# propensity-score model, then IPTW or TMLE. Four rows:
#   LASSO_IPTW (deviance), LASSO_TMLE (deviance), LASSO_IPTW (mse), LASSO_TMLE (mse)
#
# Ported from run_lasso_suite() in reference/original_scripts/lasso_nhanes_scenario.R.
# The statistical steps are unchanged:
#   1. cv.glmnet (binomial, alpha = 1, 10 folds, lambda.min) of Y on (A, all
#      covariates) -- used ONLY to choose which proxies to keep.
#   2. Unpenalized logistic PS model (WeightIt, method "ps") on ALL investigator
#      covariates (always forced in) + the selected proxies.
#   3. PS truncated to [5/(sqrt(n) log n), 1 - 5/(sqrt(n) log n)].
#   4a. IPTW: weighted linear regression of Y on A; sandwich (HC0) SE;
#       interval = estimate -/+ 1.96 SE.
#   4b. TMLE: unpenalized logistic Q model on A + PS covariates, then
#       tmle(..., g1W = truncated PS, family = "binomial", target.gwt = TRUE),
#       i.e. the tmle 2.0.1.1 default used in 2025 (see run_tmle in R/utils.R).
# Additions: Wald interval columns; the other TMLE targeting variant; PS
# overlap diagnostics, selected proxies and PS vectors (extras); timings:
#   Computation_Time_sec  the whole suite (as in the 2025 simulation results)
#   Shared_Time_sec       outcome-LASSO screen + PS fit for this type.measure
#   Estimator_Time_sec    the IPTW or TMLE step alone (as in the 2025 empirical
#                         runtime table, motivating_example/lasso.R)
#   Pipeline_Time_sec     Shared + Estimator: the standalone cost of the pipeline
# =============================================================================

method_lasso <- function(sim_data, prep, cfg, ckpt_prefix = NULL) {
  suppressPackageStartupMessages({
    library(glmnet); library(Matrix); library(tmle); library(WeightIt); library(sandwich)
  })
  data <- prep$analysis_df
  investigator_covs <- prep$investigator_covs
  proxy_names <- prep$proxy_names
  exposure_var <- "exposure"; outcome_var <- "outcome"
  v_folds <- cfg$v_folds
  start_time <- proc.time()

  Y <- data[[outcome_var]]
  A <- data[[exposure_var]]
  all_covs <- c(investigator_covs, proxy_names)
  Wmat <- as.matrix(data[, all_covs])
  bound <- 5 / (sqrt(length(A)) * log(length(A)))

  all_results <- list()
  ps_diag <- list(); selected <- list(); ps_store <- list()

  for (tm in cfg$lasso_type_measures) {
    t_shared <- proc.time()
    # 2. proxy selection via outcome-based LASSO
    X_Q <- cbind(A, Wmat)
    lasso_q_fit <- glmnet::cv.glmnet(x = X_Q, y = Y, type.measure = tm,
                                     family = "binomial", alpha = 1, nfolds = v_folds)
    coefs_q <- coef(lasso_q_fit, s = "lambda.min")
    sel_vars_q <- rownames(coefs_q)[which(as.numeric(coefs_q) != 0)]
    sel_proxies_lasso <- intersect(proxy_names, sel_vars_q)

    # 3. propensity score (unpenalized refit) and truncation
    covs_for_ps_lasso <- c(investigator_covs, sel_proxies_lasso)
    ps_formula_lasso <- as.formula(paste(exposure_var, "~", paste(covs_for_ps_lasso, collapse = "+")))
    ps_lasso <- WeightIt::weightit(ps_formula_lasso, data = data, estimand = "ATE", method = "ps")$ps
    score_lasso <- ps_trunc(ps_lasso)
    shared_sec <- elapsed_since(t_shared)
    ps_diag[[tm]] <- cbind(PS_model = paste0("lasso_", tm), ps_summary(score_lasso, A),
                           frac_raw_below_bound = mean(ps_lasso < bound),
                           frac_raw_above_bound = mean(ps_lasso > 1 - bound))
    selected[[tm]] <- sel_proxies_lasso
    ps_store[[tm]] <- store_prob(ps_lasso)

    # 4a. IPTW
    t_est <- proc.time()
    wts_lasso <- 1 / score_lasso * A + 1 / (1 - score_lasso) * (1 - A)
    fit_iptw <- glm(as.formula(paste(outcome_var, "~", exposure_var)), data = data,
                    weights = wts_lasso, family = gaussian(link = "identity"))
    est_iptw <- as.numeric(summary(fit_iptw)$coef["exposure", "Estimate"])
    se_iptw <- sqrt(sandwich::sandwich(fit_iptw)[2, 2])
    ci_iptw <- c(est_iptw - 1.96 * se_iptw, est_iptw + 1.96 * se_iptw)
    est_sec <- elapsed_since(t_est)
    all_results[[paste0("lasso_iptw_", tm)]] <- result_row(
      paste0("LASSO_IPTW (", tm, ")"), paste0("lasso_iptw_", tm),
      est_iptw, se_iptw, ci_iptw[1], ci_iptw[2], "wald-sandwich", NA,
      N_Investigator_Considered = length(investigator_covs),
      N_Investigator_Selected = length(investigator_covs),
      N_Proxies_Considered = length(proxy_names),
      N_Proxies_Selected = length(sel_proxies_lasso),
      Lambda = lasso_q_fit$lambda.min,
      Shared_Time_sec = shared_sec, Estimator_Time_sec = est_sec,
      Pipeline_Time_sec = shared_sec + est_sec)

    # 4b. TMLE
    t_est <- proc.time()
    W_ps_lasso <- data[, covs_for_ps_lasso]
    W_ps_lasso_A0 <- W_ps_lasso_A1 <- W_ps_lasso
    W_ps_lasso_A0[[exposure_var]] <- 0
    W_ps_lasso_A1[[exposure_var]] <- 1
    q_fit_tmle <- glm(as.formula(paste(outcome_var, "~", paste(c(exposure_var, covs_for_ps_lasso), collapse = "+"))),
                      data = data, family = "binomial")
    Q_0 <- predict(q_fit_tmle, newdata = W_ps_lasso_A0, type = "response")
    Q_1 <- predict(q_fit_tmle, newdata = W_ps_lasso_A1, type = "response")
    tt <- run_tmle(Y = Y, A = A, W = W_ps_lasso, Q = cbind(Q_0, Q_1), g1W = score_lasso,
                   family = "binomial", cfg = cfg)
    est_sec <- elapsed_since(t_est) - tt$alt_sec   # excludes the diagnostic alternative targeting
    all_results[[paste0("lasso_tmle_", tm)]] <- do.call(result_row, c(list(
      paste0("LASSO_TMLE (", tm, ")"), paste0("lasso_tmle_", tm),
      tt$ate$psi, tt$ate$var.psi^.5, tt$ate$CI[1], tt$ate$CI[2], "wald-ic", NA,
      N_Investigator_Considered = length(investigator_covs),
      N_Investigator_Selected = length(investigator_covs),
      N_Proxies_Considered = length(proxy_names),
      N_Proxies_Selected = length(sel_proxies_lasso),
      Lambda = lasso_q_fit$lambda.min,
      Shared_Time_sec = shared_sec, Estimator_Time_sec = est_sec,
      Pipeline_Time_sec = shared_sec + est_sec), tmle_alt_cols(tt)))
  }

  # As in the 2025 simulation scripts: one elapsed time for the whole suite.
  comp_time <- elapsed_since(start_time)
  final_df <- bind_rows_fill(all_results)
  final_df$Computation_Time_sec <- comp_time
  list(rows = final_df,
       extras = list(ps_diag = bind_rows_fill(ps_diag), selected_proxies = selected, ps = ps_store))
}
