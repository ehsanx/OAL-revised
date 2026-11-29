library(future)
library(future.apply)
library(glmnet)
library(Matrix)
library(ctmle)
library(tmle)
library(pROC)
library(caret)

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

stratifyCVFoldsByYandID <- function (V, Y, id = NULL) {
  if (is.null(id)) id <- 1:length(Y)
  case_status_by_id <- by(Y, id, sum)
  case_ids <- names(case_status_by_id)[ case_status_by_id > 0]
  noncase_ids <- names(case_status_by_id)[ case_status_by_id == 0]
  if (V > min(length(case_ids), length(noncase_ids))) {
    stop("number of observations in minority class is less than the number of folds")
  }
  valSet.case_ids <- split(sample(case_ids), rep(1:V, length = length(case_ids)))
  valSet.noncase_ids <- split(sample(noncase_ids), rep(1:V, length = length(noncase_ids)))
  validRows <- vector("list", length = V)
  names(validRows) <- paste(seq(V))
  fold_id <- rep(NA, length(Y))
  for (v in seq(V)){
    validRows[[v]] <- which(as.character(id) %in% c(valSet.case_ids[[v]], valSet.noncase_ids[[v]]))
    fold_id[validRows[[v]]] <- v
  } 
  return(list(validRows = validRows, fold_id = fold_id))
}

ps_trunc <- function(score){
  n<- length(score)
  lower_limit<- 5/(sqrt(n) * log(n))
  upper_limit<- 1-lower_limit
  score[score < lower_limit]<- lower_limit
  score[score > upper_limit]<- upper_limit
  return(score)
}

.ps_summary <- function(score, A) {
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
    max_weight = max(ifelse(A == 1, 1 / score, 1 / (1 - score)))
  )
}

run_cclasso_tmle_analysis <- function(data,
                                      exposure_var = "exposure",
                                      outcome_var = "outcome",
                                      covariate_names,
                                      proxy_names,
                                      v_folds = 10) {
  start_time <- proc.time()
  
  Y <- data[[outcome_var]]
  A <- data[[exposure_var]]
  
  regular_covariate_names <- setdiff(covariate_names, proxy_names)
  all_covariate_data <- data[, c(regular_covariate_names, proxy_names)]
  Wmat <- as.matrix(all_covariate_data)
  sx <- Matrix(Wmat, sparse = TRUE)
  
  message("--------------------------------------------------")
  message("1. INITIAL SETUP & SHARED COMPUTATIONS")
  message("--------------------------------------------------")
  
  message(paste("Creating", v_folds, "stratified cross-validation folds..."))
  cvfolds <- stratifyCVFoldsByYandID(V = v_folds, Y = Y)
  folds <- cvfolds$validRows
  foldid <- cvfolds$fold_id
  message("Folds created successfully.")
  
  message("\nFitting initial LASSO model for propensity score (g)...")
  glmnet.g <- cv.glmnet(x = sx, y = A, family = "binomial", type.measure = "deviance",
                        alpha = 1, nlambda = 100, foldid = foldid, keep = TRUE)
  message(paste("Propensity score model fit. Optimal lambda (lambda.min) for prediction:", round(glmnet.g$lambda.min, 5)))
  
  message("\nFitting initial LASSO model for outcome (Q)...")
  glmnet.y <- cv.glmnet(x = Matrix(cbind(Wmat, A), sparse = TRUE), y = Y, family = "binomial",
                        type.measure = "deviance", alpha = 1, nlambda = 100, foldid = foldid,
                        penalty.factor = c(rep(1, ncol(Wmat)), 0), keep = TRUE)
  r0A <- predict(glmnet.y, newx = Matrix(cbind(Wmat, A = 0), sparse = TRUE), 
                 s = "lambda.min", type = "response")
  r1A <- predict(glmnet.y, newx = Matrix(cbind(Wmat, A = 1), sparse = TRUE), 
                 s = "lambda.min", type = "response")
  message("Outcome model fit. Predictions generated for Q.")
  
  all_results <- list()
  
  message("\n--------------------------------------------------")
  message("2. ANALYSIS: C-TMLE Algorithm 1 (Collaborative)")
  message("--------------------------------------------------")
  gns <- predict(glmnet.g, newx = sx, s = glmnet.g$lambda, type = "response")
  gns_cv <- plogis(glmnet.g$fit.preval[, 1:ncol(gns)])
  Q_crude <- cbind(rep(mean(Y[A == 0]), length(Y)), rep(mean(Y[A == 1]), length(Y)))
  
  message("Constructing undersmoothed lambda grid for collaborative learning...")
  aucs <- apply(gns, 2, function(p) auc(A, p, quiet = TRUE))
  n.lambda.start <- which(glmnet.g$lambda == glmnet.g$lambda.min)
  n.lambda.end <- max(which(aucs <= 0.999))
  lambda.steps <- floor(quantile(n.lambda.start:n.lambda.end, probs = seq(0, 1, .1)))
  message(paste("Grid of", length(lambda.steps), "candidate lambdas created for CTMLE."))
  
  message("Running collaborative selection (ctmleGeneral)...")
  lctmle_fit <- ctmleGeneral(Y = Y, A = A, W = all_covariate_data, Q = Q_crude,
                             gn_candidates = gns[, lambda.steps],
                             gn_candidates_cv = gns_cv[, lambda.steps],
                             ctmletype = 1, gbound = 0, PEN = FALSE,
                             family = "binomial", folds = folds, V = v_folds)
  
  best_lambda_idx_c <- lambda.steps[lctmle_fit$best_k]
  score_c <- ps_trunc(gns[, best_lambda_idx_c])
  message(paste("Collaborative selection complete. Best lambda:", round(glmnet.g$lambda[best_lambda_idx_c], 5)))
  
  message("Running final TMLE estimation...")
  tmle_fit_c <- tmle(Y = Y, A = A, W = as.data.frame(Wmat), family = "binomial",
                     Q = as.matrix(cbind(r0A, r1A)), g1W = score_c)
  
  coefs_g_c <- coef(glmnet.g, s = glmnet.g$lambda[best_lambda_idx_c])
  selected_vars_c <- rownames(coefs_g_c)[which(coefs_g_c != 0)][-1]
  
  all_results$c_tmle1 <- data.frame(
    Method = "C-TMLE1 (Collaborative)",
    Estimate = tmle_fit_c$estimates$ATE$psi, SE = tmle_fit_c$estimates$ATE$var.psi^.5,
    CI.Lower = tmle_fit_c$estimates$ATE$CI[1], CI.Upper = tmle_fit_c$estimates$ATE$CI[2],
    best_lambda = glmnet.g$lambda[best_lambda_idx_c],
    N_Selected_Covariates = length(intersect(selected_vars_c, regular_covariate_names)),
    N_Covariates_Considered = length(regular_covariate_names),
    N_Selected_Proxies = length(intersect(selected_vars_c, proxy_names)),
    N_Proxies_Considered = length(proxy_names)
  )
  message("C-TMLE1 analysis complete.")
  
  message("\n--------------------------------------------------")
  message("3. ANALYSIS: Standard TMLE with CV-LASSO")
  message("--------------------------------------------------")
  score_0 <- ps_trunc(predict(glmnet.g, newx = sx, s = "lambda.min", type = "response"))
  message(paste("Using propensity score from CV-optimal lambda (", round(glmnet.g$lambda.min, 5), ")."))
  
  message("Running final TMLE estimation...")
  tmle_fit_0 <- tmle(Y = Y, A = A, W = as.data.frame(Wmat), family = "binomial",
                     Q = as.matrix(cbind(r0A, r1A)), g1W = score_0)
  
  coefs_g_0 <- coef(glmnet.g, s = "lambda.min")
  selected_vars_0 <- rownames(coefs_g_0)[which(coefs_g_0 != 0)][-1]
  
  all_results$c_tmle0 <- data.frame(
    Method = "TMLE (CV-LASSO)",
    Estimate = tmle_fit_0$estimates$ATE$psi, SE = tmle_fit_0$estimates$ATE$var.psi^.5,
    CI.Lower = tmle_fit_0$estimates$ATE$CI[1], CI.Upper = tmle_fit_0$estimates$ATE$CI[2],
    best_lambda = glmnet.g$lambda.min,
    N_Selected_Covariates = length(intersect(selected_vars_0, regular_covariate_names)),
    N_Covariates_Considered = length(regular_covariate_names),
    N_Selected_Proxies = length(intersect(selected_vars_0, proxy_names)),
    N_Proxies_Considered = length(proxy_names)
  )
  message("Standard TMLE analysis complete.")
  
  end_time <- proc.time()
  comp_time <- (end_time - start_time)["elapsed"]
  
  final_df <- do.call(rbind, all_results)
  final_df$Computation_Time_sec <- as.numeric(comp_time)
  rownames(final_df) <- NULL

  ps_diag <- tryCatch(
    rbind(
      cbind(PS_model = "collaborative", .ps_summary(as.numeric(score_c), A)),
      cbind(PS_model = "standard",      .ps_summary(as.numeric(score_0), A))
    ),
    error = function(e) NULL
  )

  message("\n--------------------------------------------------")
  message("ANALYSIS COMPLETE")
  message(paste("Total computation time:", round(comp_time, 2), "seconds."))
  message("--------------------------------------------------")
  
  return(
    list(
      summary_results = final_df,
      g_model_fit = glmnet.g,
      q_model_fit = glmnet.y,
      ctmle_selector_fit = lctmle_fit,
      tmle_fit_collaborative = tmle_fit_c,
      tmle_fit_standard = tmle_fit_0,
      selected_variables_collaborative = selected_vars_c,
      selected_variables_standard = selected_vars_0,
      propensity_scores_collaborative = score_c,
      propensity_scores_standard = score_0,
      ps_diag = ps_diag
    )
  )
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
    
    res <- run_cclasso_tmle_analysis(data = analysis_df,
                                     covariate_names = final_cov_names,
                                     proxy_names = final_proxy_names)
    res$Data_ID <- i
    return(res)
  }, error = function(e) {
    message(paste("Simulation", i, "failed:", e$message))
    return(list(
      summary_results = NA,
      error_message = e$message,
      Data_ID = i
    ))
  })
}

message("Starting parallel TMLE simulations...")
all_results <- future_lapply(1:n_sim, run_one_sim, future.seed = TRUE)

valid_results <- lapply(all_results, function(x) {
  if (is.data.frame(x$summary_results)) {
    df <- x$summary_results
    df$Data_ID <- x$Data_ID
    df <- df[, c("Data_ID", setdiff(names(df), "Data_ID"))]
    return(df)
  } else {
    return(NULL)
  }
})
summary_df <- do.call(rbind, Filter(Negate(is.null), valid_results))

valid_psdiag <- lapply(all_results, function(x) {
  if (is.data.frame(x$ps_diag)) {
    df <- x$ps_diag
    df$Data_ID <- x$Data_ID
    df[, c("Data_ID", setdiff(names(df), "Data_ID"))]
  } else {
    NULL
  }
})
psdiag_df <- do.call(rbind, Filter(Negate(is.null), valid_psdiag))

saveRDS(all_results, file = file.path(results_dir, "cclasso_nhanes_scenario.rds"))
saveRDS(summary_df, file = file.path(results_dir, "cclasso_nhanes_scenario_df.rds"))
if (!is.null(psdiag_df)) saveRDS(psdiag_df, file = file.path(results_dir, "cclasso_nhanes_scenario_psdiag.rds"))
message("All simulations complete.")
