# =============================================================================
# m_crude.R -- [NEW] unadjusted (crude) risk difference.
# A reference showing how much
# confounding bias each adjusted pipeline removes.
#   Estimate = mean(Y | A = 1) - mean(Y | A = 0)
#   SE       = sqrt(p1 (1 - p1) / n1 + p0 (1 - p0) / n0)   (unpooled Wald)
# Uses the raw replicate (no covariates), so it ignores `prep`.
# =============================================================================

method_crude <- function(sim_data, prep, cfg, ckpt_prefix = NULL) {
  t0 <- proc.time()
  Y <- sim_data$outcome
  A <- sim_data$exposure
  n1 <- sum(A == 1); n0 <- sum(A == 0)
  if (n1 == 0 || n0 == 0) stop("crude: one exposure arm is empty")
  p1 <- mean(Y[A == 1]); p0 <- mean(Y[A == 0])
  est <- p1 - p0
  se <- sqrt(p1 * (1 - p1) / n1 + p0 * (1 - p0) / n0)
  z <- stats::qnorm(0.975)
  rows <- result_row("Crude (unadjusted)", "crude", est, se,
                     est - z * se, est + z * se, "wald-unpooled",
                     elapsed_since(t0), N_Exposed = n1, N_Unexposed = n0)
  list(rows = rows, extras = list())
}
