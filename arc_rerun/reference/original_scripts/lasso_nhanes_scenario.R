library(glmnet)
library(Matrix)
library(tmle)
library(WeightIt)
library(sandwich)
library(future)
library(future.apply)

set.seed(123)

plan(multisession, workers = 39)

inv_covs <- c("age.cat", "sex", "education",
              "race", "marital", "income", "born",
              "year", "diabetes.family.history",
              "medical.access", "smoking",
              "diet.healthy", "physical.activity",
              "sleep", "uric.acid", "protein.total",
              "bilirubin.total", "phosphorus", "sodium",
              "potassium", "globulin", "calcium.total",
              "systolicBP", "diastolicBP", "high.cholesterol")

data_dir <- "../../data/nhanes/scenario"
results_dir <- "results"
n_sim <- 1000

create_analysis_data <- function(data, exposure_var, outcome_var, cov_names, proxy_prefix = "rec_dx_", min_freq = 20) {
  if (!requireNamespace("caret", quietly = TRUE)) stop("Package 'caret' is required.")
  
  message("Step 1: Creating model matrix from formula...")
  X_form <- as.formula(paste("~", paste(cov_names, collapse = "+")))
  X_mat <- model.matrix(X_form, data = data)[, -1]
  
  message("Step 2: Checking for and removing zero-variance predictors...")
  nzv_info <- caret::nearZeroVar(X_mat, saveMetrics = TRUE)
  zv_cols_indices <- which(nzv_info$zeroVar)
  
  message(paste("Step 3: Checking for proxy variables with frequency <", min_freq))
  
  proxy_col_names <- colnames(X_mat)[startsWith(colnames(X_mat), proxy_prefix)]
  
  low_freq_cols_indices <- integer(0)
  if (length(proxy_col_names) > 0) {
    proxy_frequencies <- colSums(X_mat[, proxy_col_names, drop = FALSE])
    
    low_freq_proxies <- names(proxy_frequencies[proxy_frequencies < min_freq])
    
    low_freq_cols_indices <- which(colnames(X_mat) %in% low_freq_proxies)
  }
  
  cols_to_remove_indices <- union(zv_cols_indices, low_freq_cols_indices)
  
  if (length(cols_to_remove_indices) > 0) {
    message(paste("Found", length(zv_cols_indices), "zero-variance column(s)."))
    message(paste("Found", length(low_freq_cols_indices), "low-frequency proxy column(s) to remove."))
    message(paste("Total unique columns to remove:", length(cols_to_remove_indices)))
    X_mat_filtered <- X_mat[, -cols_to_remove_indices, drop = FALSE]
  } else {
    message("No columns met removal criteria.")
    X_mat_filtered <- X_mat
  }
  
  message("Step 5: Scaling remaining covariates...")
  X_scaled <- scale(X_mat_filtered)
  X_scaled[is.nan(X_scaled)] <- 0
  
  colnames(X_scaled) <- make.names(colnames(X_scaled))
  final_cov_names <- colnames(X_scaled)
  
  analysis_df <- data.frame(
    outcome = data[[outcome_var]],
    exposure = data[[exposure_var]]
  )
  analysis_df <- cbind(analysis_df, as.data.frame(X_scaled))
  
  message(paste("Pre-processing complete. Final dataset has", ncol(X_scaled), "covariates."))
  
  return(list(analysis_df = analysis_df, final_cov_names = final_cov_names))
}

ps_trunc <- function(score){
  n<- length(score)
  lower_limit<- 5/(sqrt(n) * log(n))
  upper_limit<- 1-lower_limit
  score[score < lower_limit]<- lower_limit
  score[score > upper_limit]<- upper_limit
  return(score)
}

run_lasso_suite <- function(data,
                            exposure_var = "exposure",
                            outcome_var = "outcome",
                            investigator_covs,
                            proxy_names,
                            methods = c("lasso_iptw", "lasso_tmle"),
                            type_measures = c("deviance"),
                            v_folds = 10) {
  start_time <- proc.time()
  
  message("--------------------------------------------------")
  message("1. INITIALIZING DATA & SETUP")
  message("--------------------------------------------------")
  Y <- data[[outcome_var]]
  A <- data[[exposure_var]]
  all_covs <- c(investigator_covs, proxy_names)
  W_df <- data[, all_covs]
  Wmat <- as.matrix(W_df)
  
  message(paste("Outcome:", outcome_var, "| Exposure:", exposure_var))
  message(paste("Total observations:", nrow(data)))
  message(paste("Investigator-specified covariates:", length(investigator_covs)))
  message(paste("Proxy variables:", length(proxy_names)))
  
  all_results <- list()
  saved_objects <- list()
  
  for (tm in type_measures) {
    message(paste("\n\n===== Starting Analysis for type.measure =", tm, "====="))
    
    message("\n--------------------------------------------------")
    message(paste("2. PROXY SELECTION VIA OUTCOME-BASED LASSO (", tm, ")", sep=""))
    message("--------------------------------------------------")
    
    X_Q <- cbind(A, Wmat)
    
    lasso_q_fit <- glmnet::cv.glmnet(x = X_Q, y = Y, type.measure = tm, 
                                     family = "binomial", alpha = 1, nfolds = v_folds)
    
    saved_objects[[paste0("proxy_selection_model_", tm)]] <- lasso_q_fit
    
    coefs_q <- coef(lasso_q_fit, s = "lambda.min")
    sel_vars_q <- rownames(coefs_q)[which(as.numeric(coefs_q) != 0)]
    sel_proxies_lasso <- intersect(proxy_names, sel_vars_q)
    
    message(paste("LASSO selection complete. Optimal lambda:", round(lasso_q_fit$lambda.min, 5)))
    message(paste("Selected", length(sel_proxies_lasso), "out of", length(proxy_names), "proxies."))
    
    message("\n--------------------------------------------------")
    message("3. PROPENSITY SCORE ESTIMATION")
    message("--------------------------------------------------")
    
    covs_for_ps_lasso <- c(investigator_covs, sel_proxies_lasso)
    ps_formula_lasso <- as.formula(paste(exposure_var, "~", paste(covs_for_ps_lasso, collapse = "+")))
    
    message(paste("Fitting PS model using", length(investigator_covs), "investigator-specified covariates and", length(sel_proxies_lasso), "selected proxies..."))
    
    ps_lasso <- WeightIt::weightit(ps_formula_lasso, data = data, estimand = "ATE", method = "ps")$ps
    score_lasso <- ps_trunc(ps_lasso)
    saved_objects[[paste0("propensity_scores_", tm)]] <- score_lasso
    
    message("PS estimation and truncation complete. Summary of PS:")
    print(summary(score_lasso))
    
    if ("lasso_iptw" %in% methods) {
      message("\n--------------------------------------------------")
      message(paste("4a. ATE ESTIMATION: LASSO-IPTW (", tm, ")", sep=""))
      message("--------------------------------------------------")
      
      wts_lasso <- 1 / score_lasso * A + 1 / (1 - score_lasso) * (1 - A)
      
      fit_iptw <- glm(as.formula(paste(outcome_var, "~", exposure_var)), data = data, 
                      weights = wts_lasso, family = gaussian(link = "identity"))
      
      est_iptw <- as.numeric(summary(fit_iptw)$coef["exposure", "Estimate"])
      se_iptw <- sqrt(sandwich::sandwich(fit_iptw)[2,2])
      ci_iptw <- c(est_iptw - 1.96 * se_iptw, est_iptw + 1.96 * se_iptw)
      
      all_results[[paste0("lasso_iptw_", tm)]] <- data.frame(
        Method = paste0("LASSO_IPTW (", tm, ")"), Estimate = est_iptw, SE = se_iptw, 
        CI.Lower = ci_iptw[1], CI.Upper = ci_iptw[2],
        N_Investigator_Considered = length(investigator_covs),
        N_Investigator_Selected = length(investigator_covs),
        N_Proxies_Considered = length(proxy_names),
        N_Proxies_Selected = length(sel_proxies_lasso)
      )
      message("LASSO-IPTW analysis complete.")
    }
    
    if ("lasso_tmle" %in% methods) {
      message("\n--------------------------------------------------")
      message(paste("4b. ATE ESTIMATION: LASSO-TMLE (", tm, ")", sep=""))
      message("--------------------------------------------------")
      
      message("Fitting outcome model (Q-model) for TMLE...")
      W_ps_lasso <- data[, covs_for_ps_lasso]
      
      W_ps_lasso_A0 <- W_ps_lasso_A1 <- W_ps_lasso
      W_ps_lasso_A0[[exposure_var]] <- 0
      W_ps_lasso_A1[[exposure_var]] <- 1
      
      q_fit_tmle <- glm(as.formula(paste(outcome_var, "~", paste(c(exposure_var, covs_for_ps_lasso), collapse="+"))), 
                        data = data, family = "binomial")
      
      Q_0 <- predict(q_fit_tmle, newdata = W_ps_lasso_A0, type = "response")
      Q_1 <- predict(q_fit_tmle, newdata = W_ps_lasso_A1, type = "response")
      
      message("Q-model fit. Running TMLE...")
      tmle_fit_lasso <- tmle(Y = Y, A = A, W = W_ps_lasso,
                             Q = cbind(Q_0, Q_1), g1W = score_lasso,
                             family = "binomial")
      
      all_results[[paste0("lasso_tmle_", tm)]] <- data.frame(
        Method = paste0("LASSO_TMLE (", tm, ")"), Estimate = tmle_fit_lasso$estimates$ATE$psi, 
        SE = tmle_fit_lasso$estimates$ATE$var.psi^.5,
        CI.Lower = tmle_fit_lasso$estimates$ATE$CI[1], 
        CI.Upper = tmle_fit_lasso$estimates$ATE$CI[2],
        N_Investigator_Considered = length(investigator_covs),
        N_Investigator_Selected = length(investigator_covs),
        N_Proxies_Considered = length(proxy_names),
        N_Proxies_Selected = length(sel_proxies_lasso)
      )
      message("LASSO-TMLE analysis complete.")
    }
  }
  
  end_time <- proc.time()
  comp_time <- (end_time - start_time)["elapsed"]
  
  final_df <- do.call(rbind, all_results)
  final_df$Computation_Time_sec <- as.numeric(comp_time)
  rownames(final_df) <- NULL
  
  message("\n==================================================")
  message("ANALYSIS SUITE COMPLETE")
  message(paste("Total computation time:", round(comp_time, 2), "seconds."))
  message("==================================================")
  
  return(list(results = final_df, saved_objects = saved_objects))
}

run_one_sim <- function(i) {
  tryCatch({
    library(Matrix)
    message(paste(">>> Running simulation", i))
    sim_data <- readRDS(file.path(data_dir, paste0("data_", i, ".rds")))
    proxy_names <- names(sim_data)[startsWith(names(sim_data), "rec_dx_")]
    initial_cov_names <- c(inv_covs, proxy_names)
    
    processed_data_list <- create_analysis_data(
      data = sim_data,
      exposure_var = "exposure",
      outcome_var = "outcome",
      cov_names = initial_cov_names,
      min_freq = 20
    )
    analysis_df <- processed_data_list$analysis_df
    final_cov_names <- processed_data_list$final_cov_names
    final_proxy_names <- final_cov_names[startsWith(final_cov_names, "rec_dx_")]
    final_investigator_covs <- setdiff(final_cov_names, final_proxy_names)
    
    res <- run_lasso_suite(data = analysis_df,
                    investigator_covs = final_investigator_covs,
                    proxy_names = final_proxy_names,
                    methods = c("lasso_iptw", "lasso_tmle"),
                    type_measures = c("deviance", "mse"))
    res$Data_ID <- i
    return(res)
  }, error = function(e) {
    message(paste("Simulation", i, "failed:", e$message))
    return(list(
      results = NA,
      error_message = e$message,
      Data_ID = i
    ))
  })
}

message("Starting parallel simulations...")
all_results <- future_lapply(1:n_sim, run_one_sim, future.seed = TRUE)

valid_results <- lapply(all_results, function(x) {
  if (is.data.frame(x$results)) {
    df <- x$results
    df$Data_ID <- x$Data_ID
    df <- df[, c("Data_ID", setdiff(names(df), "Data_ID"))]
    return(df)
  } else {
    return(NULL)
  }
})
summary_df <- do.call(rbind, Filter(Negate(is.null), valid_results))

saveRDS(all_results, file = file.path(results_dir, "lasso_nhanes_scenario.rds"))
saveRDS(summary_df, file = file.path(results_dir, "lasso_nhanes_scenario_df.rds"))
message("All simulations complete.")
