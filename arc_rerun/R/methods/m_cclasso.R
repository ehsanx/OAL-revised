# =============================================================================
# m_cclasso.R -- collaborative-controlled LASSO pipelines. Two rows:
#   C-TMLE1 (Collaborative), TMLE (CV-LASSO)
#
# Ported from run_cclasso_tmle_analysis() in
# reference/original_scripts/cclasso_nhanes_scenario.R (the
# version with the binomial final targeting step). Unchanged:
#   - 10 stratified CV folds shared by both LASSO fits;
#   - PS: cv.glmnet(binomial, deviance) of A on all covariates;
#   - Q: cv.glmnet(binomial, deviance) of Y on (all covariates, A) with A
#     UNPENALIZED (penalty.factor 0); predictions at lambda.min;
#   - C-TMLE1: ctmleGeneral (ctmletype = 1, gbound = 0, PEN = FALSE) chooses
#     the PS penalty from an undersmoothed grid, using a crude (arm-mean)
#     initial Q for the selection step only; the final estimate is
#     tmle(Q = LASSO Q, g1W = truncated PS at the chosen lambda, binomial);
#   - Standard TMLE: same, with the PS at lambda.min;
#   - PS truncated to [5/(sqrt(n) log n), 1 - 5/(sqrt(n) log n)];
#   - tmle() targeting: target.gwt = TRUE, the tmle 2.0.1.1 default used in
#     2025 (see run_tmle in R/utils.R).
# Additions: Wald interval columns; the other TMLE targeting variant; PS
# overlap diagnostics (as before), selected variables and PS vectors; timings:
#   Computation_Time_sec  the whole suite (as in the 2025 simulation results)
#   Shared_Time_sec       folds + the two shared cv.glmnet fits
#   Estimator_Time_sec    the pipeline's own steps (as in the 2025 empirical
#                         runtime table, motivating_example/cclasso.R)
#   Pipeline_Time_sec     Shared + Estimator
# =============================================================================

stratifyCVFoldsByYandID <- function(V, Y, id = NULL) {
  if (is.null(id)) id <- 1:length(Y)
  case_status_by_id <- by(Y, id, sum)
  case_ids <- names(case_status_by_id)[case_status_by_id > 0]
  noncase_ids <- names(case_status_by_id)[case_status_by_id == 0]
  if (V > min(length(case_ids), length(noncase_ids))) {
    stop("number of observations in minority class is less than the number of folds")
  }
  valSet.case_ids <- split(sample(case_ids), rep(1:V, length = length(case_ids)))
  valSet.noncase_ids <- split(sample(noncase_ids), rep(1:V, length = length(noncase_ids)))
  validRows <- vector("list", length = V)
  names(validRows) <- paste(seq(V))
  fold_id <- rep(NA, length(Y))
  for (v in seq(V)) {
    validRows[[v]] <- which(as.character(id) %in% c(valSet.case_ids[[v]], valSet.noncase_ids[[v]]))
    fold_id[validRows[[v]]] <- v
  }
  return(list(validRows = validRows, fold_id = fold_id))
}

method_cclasso <- function(sim_data, prep, cfg, ckpt_prefix = NULL) {
  suppressPackageStartupMessages({
    library(glmnet); library(Matrix); library(ctmle); library(tmle); library(pROC)
  })
  data <- prep$analysis_df
  covariate_names <- prep$cov_names
  proxy_names <- prep$proxy_names
  exposure_var <- "exposure"; outcome_var <- "outcome"
  v_folds <- cfg$v_folds
  start_time <- proc.time()

  Y <- data[[outcome_var]]
  A <- data[[exposure_var]]
  regular_covariate_names <- setdiff(covariate_names, proxy_names)
  all_covariate_data <- data[, c(regular_covariate_names, proxy_names)]
  Wmat <- as.matrix(all_covariate_data)
  sx <- Matrix::Matrix(Wmat, sparse = TRUE)

  t_shared <- proc.time()
  cvfolds <- stratifyCVFoldsByYandID(V = v_folds, Y = Y)
  folds <- cvfolds$validRows
  foldid <- cvfolds$fold_id

  glmnet.g <- glmnet::cv.glmnet(x = sx, y = A, family = "binomial", type.measure = "deviance",
                                alpha = 1, nlambda = 100, foldid = foldid, keep = TRUE)
  glmnet.y <- glmnet::cv.glmnet(x = Matrix::Matrix(cbind(Wmat, A), sparse = TRUE), y = Y, family = "binomial",
                                type.measure = "deviance", alpha = 1, nlambda = 100, foldid = foldid,
                                penalty.factor = c(rep(1, ncol(Wmat)), 0), keep = TRUE)
  r0A <- predict(glmnet.y, newx = Matrix::Matrix(cbind(Wmat, A = 0), sparse = TRUE),
                 s = "lambda.min", type = "response")
  r1A <- predict(glmnet.y, newx = Matrix::Matrix(cbind(Wmat, A = 1), sparse = TRUE),
                 s = "lambda.min", type = "response")
  shared_sec <- elapsed_since(t_shared)

  all_results <- list()

  # --- C-TMLE Algorithm 1 (collaborative) ---
  t_c <- proc.time()
  gns <- predict(glmnet.g, newx = sx, s = glmnet.g$lambda, type = "response")
  gns_cv <- plogis(glmnet.g$fit.preval[, 1:ncol(gns)])
  Q_crude <- cbind(rep(mean(Y[A == 0]), length(Y)), rep(mean(Y[A == 1]), length(Y)))
  aucs <- apply(gns, 2, function(p) pROC::auc(A, p, quiet = TRUE))
  n.lambda.start <- which(glmnet.g$lambda == glmnet.g$lambda.min)
  n.lambda.end <- max(which(aucs <= 0.999))
  lambda.steps <- floor(quantile(n.lambda.start:n.lambda.end, probs = seq(0, 1, .1)))
  lctmle_fit <- ctmle::ctmleGeneral(Y = Y, A = A, W = all_covariate_data, Q = Q_crude,
                                    gn_candidates = gns[, lambda.steps],
                                    gn_candidates_cv = gns_cv[, lambda.steps],
                                    ctmletype = 1, gbound = 0, PEN = FALSE,
                                    family = "binomial", folds = folds, V = v_folds)
  best_lambda_idx_c <- lambda.steps[lctmle_fit$best_k]
  score_c <- ps_trunc(gns[, best_lambda_idx_c])
  tt_c <- run_tmle(Y = Y, A = A, W = as.data.frame(Wmat), Q = as.matrix(cbind(r0A, r1A)),
                   g1W = score_c, family = "binomial", cfg = cfg)
  coefs_g_c <- coef(glmnet.g, s = glmnet.g$lambda[best_lambda_idx_c])
  selected_vars_c <- rownames(coefs_g_c)[which(coefs_g_c != 0)][-1]
  c_sec <- elapsed_since(t_c) - tt_c$alt_sec   # excludes the diagnostic alternative targeting
  all_results$c_tmle1 <- do.call(result_row, c(list(
    "C-TMLE1 (Collaborative)", "ctmle_collab",
    tt_c$ate$psi, tt_c$ate$var.psi^.5, tt_c$ate$CI[1], tt_c$ate$CI[2], "wald-ic", NA,
    best_lambda = glmnet.g$lambda[best_lambda_idx_c],
    N_Selected_Covariates = length(intersect(selected_vars_c, regular_covariate_names)),
    N_Covariates_Considered = length(regular_covariate_names),
    N_Selected_Proxies = length(intersect(selected_vars_c, proxy_names)),
    N_Proxies_Considered = length(proxy_names),
    Shared_Time_sec = shared_sec, Estimator_Time_sec = c_sec,
    Pipeline_Time_sec = shared_sec + c_sec), tmle_alt_cols(tt_c)))

  # --- Standard TMLE using CV-LASSO ---
  t_0 <- proc.time()
  score_0 <- ps_trunc(predict(glmnet.g, newx = sx, s = "lambda.min", type = "response"))
  tt_0 <- run_tmle(Y = Y, A = A, W = as.data.frame(Wmat), Q = as.matrix(cbind(r0A, r1A)),
                   g1W = score_0, family = "binomial", cfg = cfg)
  coefs_g_0 <- coef(glmnet.g, s = "lambda.min")
  selected_vars_0 <- rownames(coefs_g_0)[which(coefs_g_0 != 0)][-1]
  s0_sec <- elapsed_since(t_0) - tt_0$alt_sec
  all_results$c_tmle0 <- do.call(result_row, c(list(
    "TMLE (CV-LASSO)", "tmle_cvlasso",
    tt_0$ate$psi, tt_0$ate$var.psi^.5, tt_0$ate$CI[1], tt_0$ate$CI[2], "wald-ic", NA,
    best_lambda = glmnet.g$lambda.min,
    N_Selected_Covariates = length(intersect(selected_vars_0, regular_covariate_names)),
    N_Covariates_Considered = length(regular_covariate_names),
    N_Selected_Proxies = length(intersect(selected_vars_0, proxy_names)),
    N_Proxies_Considered = length(proxy_names),
    Shared_Time_sec = shared_sec, Estimator_Time_sec = s0_sec,
    Pipeline_Time_sec = shared_sec + s0_sec), tmle_alt_cols(tt_0)))

  comp_time <- elapsed_since(start_time)
  final_df <- bind_rows_fill(all_results)
  final_df$Computation_Time_sec <- comp_time

  ps_diag <- tryCatch(
    rbind(
      cbind(PS_model = "collaborative", ps_summary(as.numeric(score_c), A)),
      cbind(PS_model = "standard",      ps_summary(as.numeric(score_0), A))
    ),
    error = function(e) NULL
  )
  list(rows = final_df,
       extras = list(ps_diag = ps_diag,
                     selected = list(collaborative = selected_vars_c, standard = selected_vars_0),
                     ps = list(collaborative = store_prob(score_c), standard = store_prob(score_0))))
}
