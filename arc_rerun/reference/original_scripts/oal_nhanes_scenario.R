library(lqa)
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
  analysis_df <- as.data.frame(analysis_df)
  message(paste("Pre-processing complete. Final dataset has", ncol(X_scaled), "covariates."))
  
  return(list(analysis_df = analysis_df, final_cov_names = final_cov_names))
}

run_outcome_adaptive_lasso <- function(data, exposure_var = "exposure", outcome_var = "outcome", cov_names, proxy_cov_names,
                                       n_boot,
                                       lambda_grid = seq(-26, -18, by = 2),
                                       gamma_factor = 2) {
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
    
    for (i in seq_along(lambda_grid)) {
      al_weights <- abs(beta_xy)^(-gamma_vals[i])
      al_weights[!is.finite(al_weights)] <- 1e9
      
      oal_penalty <- lqa::adaptive.lasso(lambda = n^(lambda_grid[i]), al.weights = al_weights)
      logit_oal <- lqa::lqa.formula(ps_formula, data = data.frame(A, W), penalty = oal_penalty, family = binomial(logit))
      propensity_scores <- predict(logit_oal, type = "response")
      weights <- ifelse(A == 1, 1 / propensity_scores, 1 / (1 - propensity_scores))
      
      diff_vec <- sapply(W, function(cov) abs(weighted.mean(cov[A == 1], weights[A == 1]) - weighted.mean(cov[A == 0], weights[A == 0])))
      wAMD_vec[i] <- sum(diff_vec * abs(beta_xy), na.rm = TRUE)
    }
    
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
    
    if (is_point_estimate) {
      model_coefs <- coef(final_logit_oal)
      selected_vars <- names(model_coefs[model_coefs != 0])
      n_specified_cov <- length(intersect(selected_vars, specified_cov))
      n_proxies <- length(intersect(selected_vars, proxy_cov_names))
      return(list(ate = ate, n_specified_cov = n_specified_cov, n_proxies = n_proxies))
    }
    
    return(ate)
  }
  
  message("OAL: Calculating point estimate...")
  point_results <- calculate_ate_oal(data, cov_names, is_point_estimate = TRUE)
  ate_point <- point_results$ate
  n_selected_specified_cov <- point_results$n_specified_cov
  n_selected_proxies <- point_results$n_proxies
  
  message(paste("OAL: Selected", n_selected_specified_cov, "investigator-specified covariates."))
  message(paste("OAL: Selected", n_selected_proxies, "proxy covariates."))
  
  message(paste("OAL: Starting bootstrap with", n_boot, "replicates..."))
  
  ate_boots <- replicate(n_boot, {
    idx <- sample(nrow(data), replace = TRUE)
    tryCatch({ calculate_ate_oal(data[idx, ], cov_names) }, error = function(e) NA)
  })
  
  success_boots <- sum(!is.na(ate_boots))
  ate_boots <- ate_boots[!is.na(ate_boots)]
  
  end_time <- proc.time()
  comp_time <- (end_time - start_time)["elapsed"]
  
  result_df <- data.frame(
    Method = "OAL_IPTW", 
    Estimate = ate_point, 
    SE = sd(ate_boots),
    CI.Lower = quantile(ate_boots, 0.025), 
    CI.Upper = quantile(ate_boots, 0.975),
    N_Selected_Specified_Cov = n_selected_specified_cov,
    N_Specified_Cov_Considered = length(specified_cov),
    N_Selected_Proxies = n_selected_proxies,
    N_Proxies_Considered = length(proxy_cov_names),
    N_Successful_Boots = success_boots,
    Computation_Time_sec = as.numeric(comp_time)
  )
  rownames(result_df) <- NULL
  return(result_df)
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
    
    res <- run_outcome_adaptive_lasso(
      data = analysis_df,
      exposure_var = "exposure",
      outcome_var = "outcome",
      cov_names = final_cov_names,
      proxy_cov_names = final_proxy_names,
      n_boot = 200,
      lambda_grid = seq(-26, -18, by = 2)
    )
    res$Data_ID <- i
    return(res)
  }, error = function(e) {
    message(paste("Simulation", i, "failed:", e$message))
    return(NULL)
  })
}

all_results <- future_lapply(1:n_sim, run_one_sim, future.seed = TRUE)

failed_ids <- which(sapply(all_results, is.null))
message("Failed simulations: ", paste(failed_ids, collapse = ", "))

all_results_df <- do.call(rbind, Filter(Negate(is.null), all_results))
all_results_df <- all_results_df[, c("Data_ID", setdiff(names(all_results_df), "Data_ID"))]

saveRDS(all_results_df, file = file.path(results_dir, "oal_nhanes_scenario.rds"))
message("All simulations complete.")
