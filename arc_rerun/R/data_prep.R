# =============================================================================
# data_prep.R -- per-replicate pre-processing, identical to create_analysis_data()
# in every 2025 simulation script, with one dependency change:
#
#   caret::nearZeroVar(X, saveMetrics = TRUE)$zeroVar  is replaced by
#   zero_var_cols(X), which applies caret's definition (fewer than two distinct
#   non-missing values). tests/test_equivalence.R checks the two agree.
#
# Steps: model matrix of investigator covariates + proxies -> drop zero-variance
# columns -> drop proxies with fewer than `min_freq` events in this replicate ->
# standardise every remaining column -> make.names() on column names.
# =============================================================================

zero_var_cols <- function(X) {
  which(apply(X, 2, function(v) length(unique(v[!is.na(v)])) <= 1L))
}

create_analysis_data <- function(data, exposure_var, outcome_var, cov_names,
                                 proxy_prefix = "rec_dx_", min_freq = 20) {
  X_form <- as.formula(paste("~", paste(cov_names, collapse = "+")))
  X_mat <- model.matrix(X_form, data = data)[, -1]

  zv_cols_indices <- zero_var_cols(X_mat)

  proxy_col_names <- colnames(X_mat)[startsWith(colnames(X_mat), proxy_prefix)]
  low_freq_cols_indices <- integer(0)
  if (length(proxy_col_names) > 0) {
    proxy_frequencies <- colSums(X_mat[, proxy_col_names, drop = FALSE])
    low_freq_proxies <- names(proxy_frequencies[proxy_frequencies < min_freq])
    low_freq_cols_indices <- which(colnames(X_mat) %in% low_freq_proxies)
  }

  cols_to_remove_indices <- union(zv_cols_indices, low_freq_cols_indices)
  if (length(cols_to_remove_indices) > 0) {
    X_mat_filtered <- X_mat[, -cols_to_remove_indices, drop = FALSE]
  } else {
    X_mat_filtered <- X_mat
  }

  X_scaled <- scale(X_mat_filtered)
  X_scaled[is.nan(X_scaled)] <- 0

  colnames(X_scaled) <- make.names(colnames(X_scaled))
  final_cov_names <- colnames(X_scaled)

  analysis_df <- data.frame(
    outcome = data[[outcome_var]],
    exposure = data[[exposure_var]]
  )
  analysis_df <- cbind(analysis_df, as.data.frame(X_scaled))

  list(analysis_df = analysis_df, final_cov_names = final_cov_names)
}

# Wraps the block that opens run_one_sim() in every 2025 script.
prepare_replicate <- function(sim_data, cfg) {
  proxy_names <- names(sim_data)[startsWith(names(sim_data), cfg$proxy_prefix)]
  initial_cov_names <- c(cfg$inv_covs, proxy_names)
  pd <- create_analysis_data(data = sim_data, exposure_var = "exposure",
                             outcome_var = "outcome", cov_names = initial_cov_names,
                             proxy_prefix = cfg$proxy_prefix, min_freq = cfg$min_freq)
  final_cov_names <- pd$final_cov_names
  final_proxy_names <- final_cov_names[startsWith(final_cov_names, cfg$proxy_prefix)]
  list(
    analysis_df = pd$analysis_df,
    cov_names = final_cov_names,
    proxy_names = final_proxy_names,
    investigator_covs = setdiff(final_cov_names, final_proxy_names),
    n_proxies_raw = length(proxy_names)
  )
}
