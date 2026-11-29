library(hal9001)
library(tmle)
library(Matrix)
library(future)
library(future.apply)

set.seed(123)

plan(multisession, workers = 39)

args <- commandArgs(trailingOnly = TRUE)
start_index <- as.numeric(args[1])
end_index <- as.numeric(args[2])
message(sprintf("Running HAL simulations for data_%d to data_%d", start_index, end_index))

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

get_hal_selected_vars <- function(hal_fit) {
  if (is.null(hal_fit$coefs) || length(hal_fit$coefs) <= 1) return(character(0))
  selected_coef_indices <- which(hal_fit$coefs[-1] != 0)
  if (length(selected_coef_indices) == 0) return(character(0))
  var_col_indices <- unique(unlist(lapply(selected_coef_indices, function(i) hal_fit$basis_list[[i]]$cols)))
  if (length(var_col_indices) == 0) return(character(0))
  return(hal_fit$X_colnames[var_col_indices])
}

fit_hal_Q_model <- function(Y, A, W, max_degree = 1, family = "binomial") {
  X_Q <- cbind(A, W)
  colnames(X_Q)[1] <- "A"
  hal_fit <- hal9001::fit_hal(X = X_Q, Y = Y, family = family, max_degree = max_degree)
  Q0W <- predict(hal_fit, new_data = cbind(A = 0, as.data.frame(W)))
  Q1W <- predict(hal_fit, new_data = cbind(A = 1, as.data.frame(W)))
  return(list(Q0W = Q0W, Q1W = Q1W, hal_fit = hal_fit))
}

fit_hal_g_model <- function(A, W, max_degree = 1, family = "binomial") {
  hal_fit <- hal9001::fit_hal(X = W, Y = A, family = family, max_degree = max_degree)
  g1W <- predict(hal_fit, new_data = W)
  return(list(g1W = g1W, hal_fit = hal_fit))
}

run_hal_analysis <- function(data, 
                             exposure_var = "exposure", 
                             outcome_var = "outcome", 
                             cov_names, 
                             proxy_cov_names, 
                             n_boot = 500, 
                             max_degree = 1,
                             methods = c("gcomp", "tmle")) {
  start_time <- proc.time()
  
  investigator_specified_cov <- setdiff(cov_names, proxy_cov_names)
  
  results <- list()
  
  W <- as.matrix(data[, cov_names])
  A <- data[[exposure_var]]
  Y <- data[[outcome_var]]
  
  outcome_family <- ifelse(length(unique(Y)) == 2, "binomial", "gaussian")
  
  message(sprintf("\n--- Starting HAL Analysis (max_degree=%d) ---", max_degree))
  message(sprintf("Data dimensions: %d observations, %d covariates.", nrow(data), length(cov_names)))
  message(sprintf("Outcome family: %s", outcome_family))
  
  if ("gcomp" %in% methods) {
    message("\n--- Running HAL G-Computation ---")
    message("HAL-GCOMP: Fitting Q-model...")
    fit_q <- fit_hal_Q_model(Y, A, W, max_degree, family = outcome_family)
    
    pred_Y1 <- fit_q$Q1W
    pred_Y0 <- fit_q$Q0W
    hal_gcomp_estimate <- mean(pred_Y1 - pred_Y0)
    
    gcomp_selected_vars <- get_hal_selected_vars(fit_q$hal_fit)
    hal_gcomp_n_sel_covs <- length(intersect(gcomp_selected_vars, investigator_specified_cov))
    hal_gcomp_n_sel_proxies <- length(intersect(gcomp_selected_vars, proxy_cov_names))
    message(sprintf("HAL-GCOMP Q-model: Selected %d of %d investigator-specified covariates.", hal_gcomp_n_sel_covs, length(investigator_specified_cov)))
    message(sprintf("HAL-GCOMP Q-model: Selected %d proxy variables.", hal_gcomp_n_sel_proxies))
    
    message(sprintf("HAL-GCOMP: Starting bootstrap with %d replicates...", n_boot))
    
    bootstrap_ates <- replicate(n_boot, {
      boot_idx <- sample(seq_len(nrow(data)), replace = TRUE)
      Y_b <- Y[boot_idx]; A_b <- A[boot_idx]; W_b <- W[boot_idx, , drop = FALSE]
      tryCatch({
        fit_b <- fit_hal_Q_model(Y_b, A_b, W_b, max_degree, family = outcome_family)
        mean(fit_b$Q1W - fit_b$Q0W)
      }, error = function(e) NA)
    })
    
    gcomp_success_boots <- sum(!is.na(bootstrap_ates))
    message(sprintf("HAL-GCOMP: %d / %d bootstrap replicates succeeded.", gcomp_success_boots, n_boot))
    bootstrap_ates <- bootstrap_ates[!is.na(bootstrap_ates)]
    hal_gcomp_se <- sd(bootstrap_ates)
    hal_gcomp_ci <- quantile(bootstrap_ates, probs = c(0.025, 0.975))
    
    message("\nHAL-GCOMP Result:")
    message(sprintf("  ATE Estimate: %.4f, SE: %.4f, 95%% CI: (%.4f, %.4f)", 
                    hal_gcomp_estimate, hal_gcomp_se, hal_gcomp_ci[1], hal_gcomp_ci[2]))
    
    results$gcomp <- data.frame(
      hal_gcomp_estimate = hal_gcomp_estimate,
      hal_gcomp_se = hal_gcomp_se,
      hal_gcomp_ci_lower = hal_gcomp_ci[1],
      hal_gcomp_ci_upper = hal_gcomp_ci[2],
      hal_gcomp_n_sel_specified_covs = hal_gcomp_n_sel_covs,
      hal_gcomp_n_sel_proxies = hal_gcomp_n_sel_proxies
    )
  }
  
  if ("tmle" %in% methods) {
    message("\n--- Running HAL-TMLE ---")
    message("HAL-TMLE: Fitting initial Q-model...")
    fit_q_tmle <- fit_hal_Q_model(Y, A, W, max_degree, family = outcome_family)
    Q_init <- cbind(fit_q_tmle$Q0W, fit_q_tmle$Q1W)
    
    q_tmle_selected_vars <- get_hal_selected_vars(fit_q_tmle$hal_fit)
    hal_tmle_q_n_sel_covs <- length(intersect(q_tmle_selected_vars, investigator_specified_cov))
    hal_tmle_q_n_sel_proxies <- length(intersect(q_tmle_selected_vars, proxy_cov_names))
    message(sprintf("HAL-TMLE Q-model: Selected %d of %d investigator-specified covariates.", hal_tmle_q_n_sel_covs, length(investigator_specified_cov)))
    message(sprintf("HAL-TMLE Q-model: Selected %d of %d proxy variables.", hal_tmle_q_n_sel_proxies, length(proxy_cov_names)))
    
    message("HAL-TMLE: Fitting g-model (propensity score)...")
    fit_g <- fit_hal_g_model(A, W, max_degree)
    g1W <- fit_g$g1W
    
    g_tmle_selected_vars <- get_hal_selected_vars(fit_g$hal_fit)
    hal_tmle_g_n_sel_covs <- length(intersect(g_tmle_selected_vars, investigator_specified_cov))
    hal_tmle_g_n_sel_proxies <- length(intersect(g_tmle_selected_vars, proxy_cov_names))
    message(sprintf("HAL-TMLE g-model: Selected %d of %d investigator-specified covariates.", hal_tmle_g_n_sel_covs, length(investigator_specified_cov)))
    message(sprintf("HAL-TMLE g-model: Selected %d of %d proxy variables.", hal_tmle_g_n_sel_proxies, length(proxy_cov_names)))
    
    message("HAL-TMLE: Running targeting step...")
    tmle_fit <- tmle(Y = Y, A = A, W = as.data.frame(W), Q = Q_init, g1W = g1W, family = outcome_family)
    
    message("\n--- TMLE Fit Summary ---")
    print(summary(tmle_fit))
    message("------------------------")
    
    tmle_est <- tmle_fit$estimates$ATE
    hal_tmle_estimate <- tmle_est$psi
    hal_tmle_se <- sqrt(tmle_est$var.psi)
    hal_tmle_ci <- tmle_est$CI
    
    message("\nHAL-TMLE Result:")
    message(sprintf("  ATE Estimate: %.4f, SE: %.4f, 95%% CI: (%.4f, %.4f)", 
                    hal_tmle_estimate, hal_tmle_se, hal_tmle_ci[1], hal_tmle_ci[2]))
    
    results$tmle <- data.frame(
      hal_tmle_estimate = hal_tmle_estimate,
      hal_tmle_se = hal_tmle_se,
      hal_tmle_ci_lower = hal_tmle_ci[1],
      hal_tmle_ci_upper = hal_tmle_ci[2],
      hal_tmle_q_n_sel_specified_covs = hal_tmle_q_n_sel_covs,
      hal_tmle_q_n_sel_proxies = hal_tmle_q_n_sel_proxies,
      hal_tmle_g_n_sel_specified_covs = hal_tmle_g_n_sel_covs,
      hal_tmle_g_n_sel_proxies = hal_tmle_g_n_sel_proxies
    )
  }
  
  end_time <- proc.time()
  comp_time_sec <- as.numeric((end_time - start_time)["elapsed"])
  message(sprintf("\nTotal computation time: %.2f seconds.", comp_time_sec))
  
  final_result_df <- do.call(cbind, results)
  rownames(final_result_df) <- NULL
  
  if (!is.null(final_result_df) && nrow(final_result_df) > 0) {
    final_result_df$comp_time_sec <- comp_time_sec
  } else {
    final_result_df <- data.frame(comp_time_sec = comp_time_sec)
  }
  
  detailed_results <- list(
    summary_df = final_result_df
  )
  
  if ("gcomp" %in% methods) {
    detailed_results$gcomp_model <- fit_q$hal_fit
    detailed_results$gcomp_bootstrap_dist <- bootstrap_ates
    detailed_results$gcomp_selected_vars <- gcomp_selected_vars
  }
  
  if ("tmle" %in% methods) {
    detailed_results$tmle_full_fit <- tmle_fit
    detailed_results$tmle_q_model <- fit_q_tmle$hal_fit
    detailed_results$tmle_g_model <- fit_g$hal_fit
    detailed_results$tmle_propensity_scores <- g1W
    detailed_results$tmle_q_selected_vars <- q_tmle_selected_vars
    detailed_results$tmle_g_selected_vars <- g_tmle_selected_vars
  }
  
  return(detailed_results)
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
    
    res <- run_hal_analysis(data = analysis_df,
                            cov_names = final_cov_names,
                            proxy_cov_names = final_proxy_names,
                            n_boot = 200,
                            max_degree = 1,
                            methods = c("gcomp", "tmle"))
    res$Data_ID <- i
    return(res)
  }, error = function(e) {
    message(paste("Simulation", i, "failed:", e$message))
    return(list(
      summary_df = NA,
      error_message = e$message,
      Data_ID = i
    ))
  })
}

message("Starting parallel simulations...")
all_results <- future_lapply(start_index:end_index, run_one_sim, future.seed = TRUE)

valid_results <- lapply(all_results, function(x) {
  if (is.data.frame(x$summary_df)) {
    df <- x$summary_df
    df$Data_ID <- x$Data_ID
    df <- df[, c("Data_ID", setdiff(names(df), "Data_ID"))]
    return(df)
  } else {
    return(NULL)
  }
})
summary_df <- do.call(rbind, Filter(Negate(is.null), valid_results))

saveRDS(all_results, file = file.path(results_dir, paste0("hal_nhanes_scenario_", start_index, "-", end_index, ".rds")))
saveRDS(summary_df, file = file.path(results_dir, paste0("hal_nhanes_scenario_df_", start_index, "-", end_index, ".rds")))
message("All simulations complete.")
