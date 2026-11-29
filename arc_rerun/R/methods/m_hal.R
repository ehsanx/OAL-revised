# =============================================================================
# m_hal.R -- highly adaptive LASSO pipelines. Two rows:
#   HAL_GCOMP  (G-computation, percentile-bootstrap interval)
#   HAL_TMLE   (TMLE, influence-curve interval)
#
# Ported from run_hal_analysis() in reference/original_scripts/hal_nhanes_scenario.R.
# What HAL does here:
#   - hal9001::fit_hal builds first-order spline basis functions of the
#     predictors (max_degree = 1: main terms only, no interactions) and fits an
#     L1-penalized logistic model, lambda by 10-fold CV. The penalized fit is
#     used DIRECTLY for prediction; selected basis functions are NOT refit.
#   - G-computation: mean over subjects of Q(1, W) - Q(0, W) from that fit.
#     SE and interval from 200 bootstrap resamples, each refitting HAL.
#   - TMLE: initial Q from the outcome fit above, a SEPARATE HAL propensity
#     model fit_hal(W -> A), then tmle(..., family = "binomial", target.gwt =
#     TRUE, the tmle 2.0.1.1 default used in 2025); the tmle() default bound
#     5/(sqrt(n) log n) applies to the propensity score.
#
# Changes from 2025 (see config.R):
#   [CHANGED] hal_unpenalize_A = TRUE: the treatment enters the outcome fit as
#     an unpenalized covariate (X_unpenalized). In 2025 it was penalized and
#     was shrunk to exactly zero in most null replicates (Finding B).
#   [CHANGED] hal_tmle_share_Q = TRUE: TMLE reuses the G-computation outcome
#     fit instead of a second, independently cross-validated fit of the same
#     model (same estimator in distribution).
#   [NEW] hal_penalized_A_diagnostic: the 2025-specification point estimate is
#     recorded on the HAL_GCOMP row (GCOMP_PenalizedA_Estimate), and the
#     HAL-TMLE built on that outcome fit on the HAL_TMLE row
#     (TMLE_PenalizedQ_Estimate/SE). One extra HAL fit, no bootstrap.
#   [NEW] bootstrap error count and first message; Q0W, Q1W and g1W are saved
#     so HAL-TMLE can be re-targeted later without refitting HAL.
#   [CHANGED] Order: point fits and TMLE run first and the 200-fit bootstrap
#     last, so an error in them surfaces within minutes; a HAL-TMLE failure is
#     written to the progress log at once. The bootstrap checkpoints and resumes.
#   [FIXED] get_hal_selected_vars() ignores unpenalized coefficients, which
#     hal9001 appends after the basis coefficients.
# =============================================================================

get_hal_selected_vars <- function(hal_fit) {
  if (is.null(hal_fit$coefs) || length(hal_fit$coefs) <= 1) return(character(0))
  cf <- as.numeric(hal_fit$coefs)[-1]
  n_basis <- length(hal_fit$basis_list)
  cf <- cf[seq_len(min(length(cf), n_basis))]
  selected_coef_indices <- which(cf != 0)
  if (length(selected_coef_indices) == 0) return(character(0))
  var_col_indices <- unique(unlist(lapply(selected_coef_indices, function(i) hal_fit$basis_list[[i]]$cols)))
  if (length(var_col_indices) == 0) return(character(0))
  return(hal_fit$X_colnames[var_col_indices])
}

fit_hal_Q_model <- function(Y, A, W, max_degree = 1, family = "binomial", unpenalize_A = FALSE) {
  if (!unpenalize_A) {
    # [ORIGINAL] 2025 specification: treatment penalized like any covariate.
    X_Q <- cbind(A, W)
    colnames(X_Q)[1] <- "A"
    hal_fit <- hal9001::fit_hal(X = X_Q, Y = Y, family = family, max_degree = max_degree)
    Q0W <- predict(hal_fit, new_data = cbind(A = 0, as.data.frame(W)))
    Q1W <- predict(hal_fit, new_data = cbind(A = 1, as.data.frame(W)))
    coef_A <- NA_real_
  } else {
    XA <- matrix(as.numeric(A), ncol = 1, dimnames = list(NULL, "A"))
    hal_fit <- hal9001::fit_hal(X = W, Y = Y, X_unpenalized = XA, family = family,
                                max_degree = max_degree)
    X0 <- matrix(0, nrow = nrow(W), ncol = 1, dimnames = list(NULL, "A"))
    X1 <- matrix(1, nrow = nrow(W), ncol = 1, dimnames = list(NULL, "A"))
    Q0W <- predict(hal_fit, new_data = W, new_X_unpenalized = X0)
    Q1W <- predict(hal_fit, new_data = W, new_X_unpenalized = X1)
    cf <- as.numeric(hal_fit$coefs)
    coef_A <- cf[length(cf)]   # hal9001 appends unpenalized coefficients last
  }
  return(list(Q0W = as.numeric(Q0W), Q1W = as.numeric(Q1W), hal_fit = hal_fit, coef_A = coef_A))
}

fit_hal_g_model <- function(A, W, max_degree = 1, family = "binomial") {
  hal_fit <- hal9001::fit_hal(X = W, Y = A, family = family, max_degree = max_degree)
  g1W <- predict(hal_fit, new_data = W)
  return(list(g1W = as.numeric(g1W), hal_fit = hal_fit))
}

method_hal <- function(sim_data, prep, cfg, ckpt_prefix = NULL) {
  suppressPackageStartupMessages({ library(hal9001); library(tmle); library(Matrix) })
  data <- prep$analysis_df
  cov_names <- prep$cov_names
  proxy_cov_names <- prep$proxy_names
  exposure_var <- "exposure"; outcome_var <- "outcome"
  n_boot <- cfg$n_boot
  max_degree <- cfg$hal_max_degree
  unpen <- isTRUE(cfg$hal_unpenalize_A)

  investigator_specified_cov <- setdiff(cov_names, proxy_cov_names)
  W <- as.matrix(data[, cov_names])
  A <- data[[exposure_var]]
  Y <- data[[outcome_var]]
  outcome_family <- ifelse(length(unique(Y)) == 2, "binomial", "gaussian")

  # ---- 1. outcome fit and G-computation point estimate ----------------------
  t0 <- proc.time()
  fit_q <- fit_hal_Q_model(Y, A, W, max_degree, family = outcome_family, unpenalize_A = unpen)
  t_q <- elapsed_since(t0)
  hal_gcomp_estimate <- mean(fit_q$Q1W - fit_q$Q0W)
  gcomp_selected_vars <- get_hal_selected_vars(fit_q$hal_fit)

  # ---- 2. diagnostic: the 2025 (penalized-treatment) point estimate ---------
  pen_est <- NA_real_; pen_err <- NA_character_; t_diag <- 0; fp <- NULL
  if (unpen && isTRUE(cfg$hal_penalized_A_diagnostic)) {
    t0 <- proc.time()
    fp <- tryCatch(fit_hal_Q_model(Y, A, W, max_degree, family = outcome_family, unpenalize_A = FALSE),
                   error = function(e) { pen_err <<- conditionMessage(e); NULL })
    if (!is.null(fp)) pen_est <- mean(fp$Q1W - fp$Q0W)
    t_diag <- elapsed_since(t0)
  }

  # ---- 3. HAL-TMLE ------------------------------------------------------------
  # Wrapped so that a failure keeps the G-computation result; the failure is
  # written to the progress log at once, not only after the bootstrap.
  t0 <- proc.time()
  g1W_keep <- NULL
  tmle_row <- tryCatch({
    if (isTRUE(cfg$hal_tmle_share_Q)) {
      fit_q_tmle <- fit_q
    } else {
      fit_q_tmle <- fit_hal_Q_model(Y, A, W, max_degree, family = outcome_family, unpenalize_A = unpen)
    }
    Q_init <- cbind(fit_q_tmle$Q0W, fit_q_tmle$Q1W)
    q_tmle_selected_vars <- get_hal_selected_vars(fit_q_tmle$hal_fit)
    fit_g <- fit_hal_g_model(A, W, max_degree)
    g1W <- fit_g$g1W
    g1W_keep <- g1W
    g_tmle_selected_vars <- get_hal_selected_vars(fit_g$hal_fit)
    tt <- run_tmle(Y = Y, A = A, W = as.data.frame(W), Q = Q_init, g1W = g1W,
                   family = outcome_family, cfg = cfg)
    tmle_est <- tt$ate
    # Standalone cost of HAL-TMLE: its outcome fit (shared or own) + PS fit + targeting.
    tmle_sec <- (if (isTRUE(cfg$hal_tmle_share_Q)) t_q else 0) + elapsed_since(t0) - tt$alt_sec
    # [NEW] HAL-TMLE on the 2025 (penalized-treatment) outcome fit, same PS.
    pen_tmle <- if (is.null(fp)) NULL else with_preserved_rng(tryCatch(
      run_tmle(Y = Y, A = A, W = as.data.frame(W), Q = cbind(fp$Q0W, fp$Q1W), g1W = g1W,
               family = outcome_family, cfg = cfg)$ate,
      error = function(e) NULL))
    ps_diag <- tryCatch(cbind(PS_model = "hal_g", ps_summary(g1W, A)), error = function(e) NULL)
    list(row = do.call(result_row, c(list(
      "HAL_TMLE", "hal_tmle", tmle_est$psi, sqrt(tmle_est$var.psi),
      tmle_est$CI[1], tmle_est$CI[2], "wald-ic", tmle_sec,
      Q_model_N_Sel_Specified_Cov = length(intersect(q_tmle_selected_vars, investigator_specified_cov)),
      Q_model_N_Sel_Proxies = length(intersect(q_tmle_selected_vars, proxy_cov_names)),
      G_model_N_Sel_Specified_Cov = length(intersect(g_tmle_selected_vars, investigator_specified_cov)),
      G_model_N_Sel_Proxies = length(intersect(g_tmle_selected_vars, proxy_cov_names)),
      N_Specified_Cov_Considered = length(investigator_specified_cov),
      N_Proxies_Considered = length(proxy_cov_names),
      Q_Shared_With_GCOMP = isTRUE(cfg$hal_tmle_share_Q),
      Treatment_Unpenalized = unpen,
      TMLE_PenalizedQ_Estimate = if (is.null(pen_tmle)) NA_real_ else pen_tmle$psi,
      TMLE_PenalizedQ_SE = if (is.null(pen_tmle)) NA_real_ else sqrt(pen_tmle$var.psi)),
      tmle_alt_cols(tt))),
      ps_diag = ps_diag,
      selected = list(tmle_Q = q_tmle_selected_vars, tmle_g = g_tmle_selected_vars))
  }, error = function(e) {
    oalr_note("HAL-TMLE ERROR (G-computation continues): ", conditionMessage(e))
    list(row = result_row("HAL_TMLE", "hal_tmle", NA, NA, NA, NA, "wald-ic", elapsed_since(t0),
                          Error = conditionMessage(e)),
         ps_diag = NULL, selected = NULL)
  })

  # ---- 4. bootstrap for G-computation (the expensive part, last) -----------
  n <- nrow(data)
  boot_err <- new.env(); boot_err$n <- 0L; boot_err$first <- NA_character_
  boot_stat <- function() {
    boot_idx <- sample(seq_len(n), replace = TRUE)
    Y_b <- Y[boot_idx]; A_b <- A[boot_idx]; W_b <- W[boot_idx, , drop = FALSE]
    tryCatch({
      fit_b <- fit_hal_Q_model(Y_b, A_b, W_b, max_degree, family = outcome_family, unpenalize_A = unpen)
      mean(fit_b$Q1W - fit_b$Q0W)
    }, error = function(e) {
      boot_err$n <- boot_err$n + 1L
      if (is.na(boot_err$first)) boot_err$first <- conditionMessage(e)
      NA
    })
  }
  ckpt_file <- if (is.null(ckpt_prefix)) NULL else paste0(ckpt_prefix, "_hal_boot.rds")
  boot_raw <- boot_loop(
    n_boot, boot_stat, ckpt_file = ckpt_file, every = cfg$boot_checkpoint_every,
    fingerprint = list(method = "hal", n = n, point = hal_gcomp_estimate,
                       unpen = unpen, n_boot = n_boot, code = cfg$code_md5),
    state = boot_err)
  t_boot <- attr(boot_raw, "elapsed_total")          # includes time before a resume
  resumed_from <- attr(boot_raw, "resumed_from")
  bootstrap_ates <- as.numeric(boot_raw)
  gcomp_success_boots <- sum(!is.na(bootstrap_ates))
  draws_ok <- bootstrap_ates[!is.na(bootstrap_ates)]
  ci <- pct_ci(draws_ok)
  if (gcomp_success_boots < n_boot) {
    oalr_note("HAL G-computation: ", n_boot - gcomp_success_boots, " of ", n_boot,
              " bootstrap fits failed; first error: ", boot_err$first)
  }

  gcomp_row <- result_row(
    "HAL_GCOMP", "hal_gcomp", hal_gcomp_estimate, sd(draws_ok), ci[1], ci[2],
    "percentile-bootstrap", t_q + t_boot,
    Q_model_N_Sel_Specified_Cov = length(intersect(gcomp_selected_vars, investigator_specified_cov)),
    Q_model_N_Sel_Proxies = length(intersect(gcomp_selected_vars, proxy_cov_names)),
    N_Specified_Cov_Considered = length(investigator_specified_cov),
    N_Proxies_Considered = length(proxy_cov_names),
    N_Successful_Boots = gcomp_success_boots,
    N_Boot_Errors = boot_err$n, Boot_First_Error = boot_err$first,
    Boot_Resumed_From = resumed_from,
    Boot_Draws_Exactly_Zero = sum(draws_ok == 0),
    Treatment_Unpenalized = unpen,
    A_Coef_LogOdds = fit_q$coef_A,
    GCOMP_PenalizedA_Estimate = pen_est,
    GCOMP_PenalizedA_Error = pen_err,
    GCOMP_PenalizedA_Time_sec = t_diag)

  rows <- bind_rows_fill(list(gcomp_row, tmle_row$row))
  # Q and g predictions are kept so HAL-TMLE can be re-targeted later without
  # refitting HAL (the fits themselves are the expensive part).
  list(rows = rows,
       extras = list(boot_draws = bootstrap_ates, ps_diag = tmle_row$ps_diag,
                     selected = c(list(gcomp_Q = gcomp_selected_vars), tmle_row$selected),
                     Q0W = store_prob(fit_q$Q0W), Q1W = store_prob(fit_q$Q1W),
                     g1W = if (is.null(g1W_keep)) NULL else store_prob(g1W_keep)))
}
