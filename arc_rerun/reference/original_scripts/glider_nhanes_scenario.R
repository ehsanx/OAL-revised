library(glmnet)
library(Matrix)
library(future)
library(future.apply)

set.seed(123)

plan(multisession, workers = 39)

args <- commandArgs(trailingOnly = TRUE)
start_index <- as.numeric(args[1])
end_index <- as.numeric(args[2])
message(sprintf("Running GLiDeR simulations for data_%d to data_%d", start_index, end_index))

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

run_glider_analysis <- function(data, 
                                exposure_var = "exposure", 
                                outcome_var = "outcome", 
                                investigator_covs, 
                                proxy_names,
                                n_boot = 500) {
  start_time <- proc.time()
  
  message("--------------------------------------------------")
  message("1. INITIALIZING DATA & SETUP FOR GLiDeR")
  message("--------------------------------------------------")
  
  Y <- data[[outcome_var]]
  A <- data[[exposure_var]]
  all_covs <- c(investigator_covs, proxy_names)
  X_mat <- as.matrix(data[, all_covs])
  
  message(paste("Outcome:", outcome_var, "| Exposure:", exposure_var))
  message(paste("Total observations:", nrow(data)))
  message(paste("Investigator-specified covariates:", length(investigator_covs)))
  message(paste("Proxy variables:", length(proxy_names)))
  
  source("../../sources/GLiDeR_Rfunctions.txt")
  
  message("\n--------------------------------------------------")
  message("2. FITTING MODELS & SELECTING VARIABLES WITH GLiDeR")
  message("--------------------------------------------------")
  message("Running GLiDeR to get point estimate and select optimal lambda...")
  
  fit_glider <- GLiDeR(Xorig = X_mat, Yorig = Y, Aorig = A)
  ate_point <- fit_glider$delta
  lambda_star <- fit_glider$lambda_star
  
  message(paste("Point estimation complete. Optimal lambda selected via GCV:", round(lambda_star, 5)))
  
  names(fit_glider$alpha)  <- all_covs
  names(fit_glider$gamma)  <- all_covs
  sel_alpha <- names(fit_glider$alpha[fit_glider$alpha != 0])
  sel_gamma <- names(fit_glider$gamma[fit_glider$gamma != 0])
  selected_vars <- union(sel_alpha, sel_gamma)
  
  sel_investigator <- intersect(selected_vars, investigator_covs)
  sel_proxies <- intersect(selected_vars, proxy_names)
  
  message(paste("GLiDeR selected", length(sel_investigator), "of", length(investigator_covs), "investigator covariates."))
  message(paste("GLiDeR selected", length(sel_proxies), "of", length(proxy_names), "proxy covariates."))
  
  message("\n--------------------------------------------------")
  message("3. DERIVING INFERENCE VIA BOOTSTRAP")
  message("--------------------------------------------------")
  message(paste("Starting bootstrap with", n_boot, "replicates..."))
  
  boot_mat <- GLiDeR_bootstrap(Xorig = X_mat, Yorig = Y, Aorig = A, lambda_star = lambda_star, B = n_boot)
  
  boot_vec <- drop(boot_mat)
  success_boots <- sum(!is.na(boot_vec))
  message(sprintf("Bootstrap complete: %d / %d replicates succeeded.", success_boots, n_boot))
  
  boot_samples_clean <- boot_vec[!is.na(boot_vec)]
  
  end_time <- proc.time()
  comp_time <- (end_time - start_time)["elapsed"]
  
  result_df <- data.frame(
    Method = "GLiDeR", 
    Estimate = ate_point, 
    SE = sd(boot_samples_clean),
    CI.Lower = unname(quantile(boot_samples_clean, 0.025)), 
    CI.Upper = unname(quantile(boot_samples_clean, 0.975)),
    N_Investigator_Considered = length(investigator_covs),
    N_Investigator_Selected = length(sel_investigator),
    N_Proxies_Considered = length(proxy_names),
    N_Proxies_Selected = length(sel_proxies),
    Computation_Time_sec = as.numeric(comp_time)
  )
  rownames(result_df) <- NULL
  
  saved_objects <- list(
    glider_fit_object = fit_glider,
    glider_bootstrap_samples = boot_samples_clean
  )
  
  message("\n==================================================")
  message("GLiDeR ANALYSIS COMPLETE")
  message(paste("Total computation time:", round(comp_time, 2), "seconds."))
  message("==================================================")
  
  return(list(results = result_df, saved_objects = saved_objects))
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
    
    res <- run_glider_analysis(data = analysis_df, 
                               investigator_covs = final_investigator_covs,
                               proxy_names = final_proxy_names,
                               n_boot = 200)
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
all_results <- future_lapply(start_index:end_index, run_one_sim, future.seed = TRUE)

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

saveRDS(all_results, file = file.path(results_dir, paste0("glider_nhanes_scenario_", start_index, "-", end_index, ".rds")))
saveRDS(summary_df, file = file.path(results_dir, paste0("glider_nhanes_scenario_df_", start_index, "-", end_index, ".rds")))
message("All simulations complete.")
