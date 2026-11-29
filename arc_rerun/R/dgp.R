# =============================================================================
# dgp.R -- the corrected plasmode data-generating process.
#
# WHAT IT IMPLEMENTS
# The design the 2025 study intended (5b-plasmode.qmd), a "generate-treatment"
# plasmode (Shaw et al., Stat Med 2026;45:e70676), written directly instead of
# through Plasmode::PlasmodeBin 0.1.0:
#
#   1. On the anchor cohort (NHANES, n = 7,585) fit, by logistic regression,
#        exposure ~ demographics + l1..l6 + simple.count
#        outcome  ~ exposure + demographics + l1..l6 + simple.count
#      (simple.count = number of the 94 selected proxies present; l1..l6 are the
#      nonlinear laboratory transforms from 5a-labModified.qmd.)        [ORIGINAL]
#   2. Outcome coefficients: multiply the simple.count coefficient by 5
#      (Plasmode's MMOut = c(1, ..., 1, 5)); set the exposure coefficient to
#      log(effect OR) (0 under the null).                               [ORIGINAL]
#   3. Shift the two intercepts so that, over the anchor distribution, the
#      expected exposure and outcome prevalences equal their targets.  [ORIGINAL intent]
#   4. For each replicate: resample n = 4,500 anchor rows at random with
#      replacement; draw exposure from the exposure model evaluated ON THOSE
#      ROWS; draw the outcome from the outcome model evaluated on those rows
#      and on the SIMULATED exposure.                                   [CHANGED]
#
# WHY IT DIFFERS FROM PlasmodeBin 0.1.0 (both-formulas branch)
#   (a) Alignment. PlasmodeBin built the exposure design matrix on the input
#       data in its original order but indexed it with row numbers of an
#       exposure-sorted copy, so each sampled subject received another
#       subject's exposure probability (Finding A; arXiv:2609.24053). Here every
#       probability vector is indexed by the same anchor row number as the
#       covariates it is paired with (see generate_replicate()).
#   (b) Outcome-exposure coupling. PlasmodeBin generated the outcome from the
#       OBSERVED exposure and returned a separately simulated exposure. Here
#       the outcome model uses the simulated exposure. Under the null (OR = 1)
#       this makes no difference; it matters for the non-null scenario.
#   (c) Resampling. PlasmodeBin sampled within observed-exposure strata in
#       proportions set by the target exposure prevalence, which distorts the
#       covariate distribution and miscalibrates prevalences. Here covariate
#       rows are resampled by simple random sampling, so each replicate's
#       covariates follow the anchor distribution and the intercept
#       calibration in step 3 holds exactly in expectation.
#
# TRUTH
#   The super-population is the anchor's empirical covariate distribution, so
#   the true marginal risk difference is computed exactly:
#     RD = mean over anchor rows of [ P(Y=1 | A=1, W) - P(Y=1 | A=0, W) ]
#   which is exactly 0 when OR = 1.
# =============================================================================

load_anchor <- function(cfg) {
  if (!file.exists(cfg$anchor_file)) stop("anchor file not found: ", cfg$anchor_file)
  md5 <- unname(tools::md5sum(cfg$anchor_file))
  if (!identical(md5, cfg$anchor_md5)) {
    stop("anchor checksum mismatch: expected ", cfg$anchor_md5, ", got ", md5)
  }
  e <- new.env()
  load(cfg$anchor_file, envir = e)
  needed <- c("full.data", "demoform", "labform", "sel.proxy", "proxy.list")
  miss <- setdiff(needed, ls(e))
  if (length(miss)) stop("anchor object lacks: ", paste(miss, collapse = ", "))
  fd <- e$full.data
  if (anyNA(fd[, c("exposure", "outcome")])) stop("anchor exposure/outcome has NA")
  # [ORIGINAL] 5b-plasmode.qmd: full.data$simple.count <- apply(full.data[sel.proxy], 1, sum)
  fd$simple.count <- rowSums(fd[e$sel.proxy])
  # Columns delivered to analysts: as in the 2025 replicate files, everything
  # except the observed exposure/outcome aliases, the six lab transforms and
  # the proxy count (the analysts see raw labs and individual proxies).
  drop <- c("diabetes", "obese", paste0("l", 1:6), "simple.count")
  list(full = fd, analysis_cols = setdiff(names(fd), drop),
       demoform = e$demoform, labform = e$labform, sel.proxy = e$sel.proxy,
       proxy.list = e$proxy.list, md5 = md5)
}

dgp_formulas <- function(anchor) {
  rhs <- paste0(c(anchor$demoform, anchor$labform, "simple.count"), collapse = "+")
  list(out = as.formula(paste0("outcome ~ exposure +", rhs)),
       exp = as.formula(paste0("exposure ~ ", rhs)))
}

# Expected AUC of `score` for a label drawn as Bernoulli(p), over the anchor
# distribution: P(score_i > score_j) for i drawn with weight p, j with 1 - p
# (ties count one half). Direction is fixed: higher score = more likely label 1.
auc_weighted <- function(score, p) {
  o <- order(score)
  s <- score[o]; w1 <- p[o]; w0 <- 1 - p[o]
  g <- cumsum(c(TRUE, diff(s) != 0))
  W1 <- as.numeric(tapply(w1, g, sum))
  W0 <- as.numeric(tapply(w0, g, sum))
  below0 <- cumsum(W0) - W0
  sum(W1 * (below0 + 0.5 * W0)) / (sum(w1) * sum(w0))
}

# Empirical AUC with fixed direction (no automatic flipping).
auc_binary <- function(score, label) {
  label <- as.integer(label)
  n1 <- sum(label == 1L); n0 <- sum(label == 0L)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  r <- rank(score)
  (sum(r[label == 1L]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

build_dgp <- function(anchor, scen, cfg) {
  fd <- anchor$full
  fm <- dgp_formulas(anchor)
  ctrl <- glm.control(epsilon = 1e-10, maxit = 100)
  m_out <- glm(fm$out, family = binomial(), data = fd, control = ctrl)
  m_exp <- glm(fm$exp, family = binomial(), data = fd, control = ctrl)
  if (!m_out$converged || !m_exp$converged) stop("anchor model did not converge")
  b_out <- coef(m_out); b_exp <- coef(m_exp)
  if (anyNA(b_out) || anyNA(b_exp)) stop("aliased coefficient in an anchor model")

  X_out <- model.matrix(fm$out, fd)
  X_exp <- model.matrix(fm$exp, fd)
  stopifnot(identical(colnames(X_out), names(b_out)),
            identical(colnames(X_exp), names(b_exp)),
            nrow(X_out) == nrow(fd), nrow(X_exp) == nrow(fd))

  # Plasmode MMOut = c(rep(1, p - 1), 5): the 5 falls on the LAST term, which is
  # simple.count. Assert that, then apply the multiplier by name.
  if (tail(names(b_out), 1) != "simple.count") stop("simple.count is not the last outcome term")
  b_true <- b_out
  b_true["simple.count"] <- cfg$mm_out_simple_count * b_out["simple.count"]
  beta_A <- log(scen$effect_or)
  b_true["exposure"] <- beta_A

  w_cols <- setdiff(names(b_true), c("(Intercept)", "exposure"))
  lp_y <- drop(X_out[, w_cols, drop = FALSE] %*% b_true[w_cols])   # covariate part, no intercept
  lp_a <- drop(X_exp[, -1, drop = FALSE] %*% b_exp[-1])            # covariate part, no intercept

  delta_a <- uniroot(function(d) mean(plogis(d + lp_a)) - scen$exposure_prev,
                     c(-40, 40), tol = 1e-12)$root
  pA <- plogis(delta_a + lp_a)
  fy <- function(d) {
    mean(pA * plogis(d + beta_A + lp_y) + (1 - pA) * plogis(d + lp_y)) - scen$outcome_prev
  }
  delta_y <- uniroot(fy, c(-40, 40), tol = 1e-12)$root
  pY0 <- plogis(delta_y + lp_y)
  pY1 <- plogis(delta_y + beta_A + lp_y)

  m1 <- mean(pY1); m0 <- mean(pY0)
  truth <- list(RD = mean(pY1 - pY0), RR = m1 / m0,
                OR_marginal = (m1 / (1 - m1)) / (m0 / (1 - m0)),
                OR_conditional = scen$effect_or, EY1 = m1, EY0 = m0)
  crude_rd <- sum(pA * pY1) / sum(pA) - sum((1 - pA) * pY0) / sum(1 - pA)
  expected <- list(
    exposure_prev = mean(pA),
    outcome_prev = mean(pA * pY1 + (1 - pA) * pY0),
    crude_RD = crude_rd,
    crude_bias = crude_rd - truth$RD,
    auc_true_ps = auc_weighted(lp_a, pA),
    auc_true_ps_anchor_observed = auc_binary(lp_a, fd$exposure),
    ps_quantiles = quantile(pA, c(0, .001, .01, .05, .5, .95, .99, .999, 1)),
    pY_quantiles = quantile(pA * pY1 + (1 - pA) * pY0, c(0, .01, .5, .99, 1))
  )
  if (scen$effect_or == 1 && abs(truth$RD) > 1e-12) stop("null scenario has non-zero true RD")

  # Outcome-side and design descriptors (reported, not used by the generator).
  pY <- pA * pY1 + (1 - pA) * pY0
  N <- nrow(fd); n <- cfg$replicate_size
  expected$auc_outcome_score <- auc_weighted(lp_y, pY)
  expected$share_pY_below_0.01 <- mean(pY < 0.01)
  expected$share_pY_above_0.99 <- mean(pY > 0.99)
  expected$simple_count_OR_outcome <- exp(b_true[["simple.count"]])
  expected$simple_count_OR_exposure <- exp(b_exp[["simple.count"]])
  expected$expected_duplicate_rows <- n - N * (1 - (1 - 1 / N)^n)

  dgp <- list(
    scenario = scen, n_anchor = nrow(fd), anchor_md5 = anchor$md5,
    formulas = lapply(fm, function(f) paste(deparse(f, width.cutoff = 500L), collapse = "")),
    coef_out_fitted = b_out, coef_out_true = b_true, coef_exp_true = b_exp,
    delta_a = delta_a, delta_y = delta_y, beta_A = beta_A,
    lp_a = lp_a, lp_y = lp_y, pA = pA, pY0 = pY0, pY1 = pY1,
    truth = truth, expected = expected,
    mm_out_simple_count = cfg$mm_out_simple_count,
    replicate_size = cfg$replicate_size, dgp_seed = cfg$dgp_seed,
    session = session_stamp()
  )
  dgp$floor <- tryCatch(dgp_floor(dgp, anchor, cfg), error = function(e) list(error = conditionMessage(e)))
  dgp
}

# Bias "floor": the population-limit bias of main-terms logistic working models
# restricted to what analysts can see, i.e. the investigator covariates plus the
# proxies that survive the min_freq screen in a typical replicate (kept with
# probability >= 0.5). About a third of the 94 count proxies are too rare to
# survive at n = 4,500, so even a perfect estimator on the screened covariates
# keeps a small bias. Computed exactly over the anchor distribution: weighted
# fractional-response fits of P(A=1|W) and of P(Y=1|A,W).
dgp_floor <- function(dgp, anchor, cfg) {
  fd <- anchor$full
  n <- cfg$replicate_size
  prox <- anchor$proxy.list
  p_keep <- 1 - stats::pbinom(cfg$min_freq - 1, n, colMeans(fd[prox]))
  kept <- prox[p_keep >= 0.5]
  X <- model.matrix(as.formula(paste("~", paste(c(cfg$inv_covs, kept), collapse = "+"))), fd)[, -1]
  X <- X[, apply(X, 2, function(v) length(unique(v)) > 1), drop = FALSE]
  pA <- dgp$pA; pY0 <- dgp$pY0; pY1 <- dgp$pY1
  fit_frac <- function(M, y, w = NULL) {
    f <- suppressWarnings(stats::glm.fit(M, y, weights = if (is.null(w)) rep(1, length(y)) else w,
                                         family = stats::quasibinomial()))
    b <- f$coefficients; b[is.na(b)] <- 0; b
  }
  bp <- fit_frac(cbind(1, X), pA)
  ps <- plogis(drop(cbind(1, X) %*% bp))
  bq <- fit_frac(rbind(cbind(1, 1, X), cbind(1, 0, X)), c(pY1, pY0), c(pA, 1 - pA))
  q1 <- plogis(drop(cbind(1, 1, X) %*% bq)); q0 <- plogis(drop(cbind(1, 0, X) %*% bq))
  truth <- dgp$truth$RD
  limits <- function(q1, q0, ps) {
    c(gcomp = mean(q1 - q0) - truth,
      iptw = sum(pA * pY1 / ps) / sum(pA / ps) - sum((1 - pA) * pY0 / (1 - ps)) / sum((1 - pA) / (1 - ps)) - truth,
      aipw = mean(q1 - q0 + pA * (pY1 - q1) / ps - (1 - pA) * (pY0 - q0) / (1 - ps)) - truth)
  }
  b <- limits(q1, q0, ps)
  # the same, if the working models also had the six lab transforms
  XL <- cbind(X, as.matrix(fd[, paste0("l", 1:6)]))
  bpl <- fit_frac(cbind(1, XL), pA); psl <- plogis(drop(cbind(1, XL) %*% bpl))
  bql <- fit_frac(rbind(cbind(1, 1, XL), cbind(1, 0, XL)), c(pY1, pY0), c(pA, 1 - pA))
  bl <- limits(plogis(drop(cbind(1, 1, XL) %*% bql)), plogis(drop(cbind(1, 0, XL) %*% bql)), psl)
  list(n_proxies_kept = length(kept), n_count_proxies_kept = sum(anchor$sel.proxy %in% kept),
       n_count_proxies = length(anchor$sel.proxy),
       bias_gcomp = b[["gcomp"]], bias_iptw = b[["iptw"]], bias_aipw = b[["aipw"]],
       labs_bias_gcomp = bl[["gcomp"]], labs_bias_iptw = bl[["iptw"]], labs_bias_aipw = bl[["aipw"]])
}

# Independent recomputation of a DGP's probability vectors: refit both anchor
# models on a row-permuted copy of the anchor and predict back onto the anchor
# in its own order. Used by the gate to prove that pA, pY0 and pY1 belong to
# the anchor rows they are indexed by (the property Plasmode 0.1.0 violated).
dgp_recompute <- function(dgp, anchor) {
  fd <- anchor$full
  fm <- dgp_formulas(anchor)
  N <- nrow(fd)
  perm <- c(seq(2L, N, by = 2L), rev(seq(1L, N, by = 2L)))
  fdp <- fd[perm, ]
  ctrl <- glm.control(epsilon = 1e-10, maxit = 100)
  me <- glm(fm$exp, family = binomial(), data = fdp, control = ctrl)
  mo <- glm(fm$out, family = binomial(), data = fdp, control = ctrl)
  lp_a <- predict(me, newdata = fd) - coef(me)[["(Intercept)"]]
  bo <- coef(mo)
  bo[["simple.count"]] <- dgp$mm_out_simple_count * bo[["simple.count"]]
  d0 <- fd; d0$exposure <- 0
  Xo <- model.matrix(fm$out, d0)
  w_cols <- setdiff(colnames(Xo), c("(Intercept)", "exposure"))
  lp_y <- drop(Xo[, w_cols, drop = FALSE] %*% bo[w_cols])
  list(lp_a = unname(lp_a), lp_y = unname(lp_y),
       pA = plogis(dgp$delta_a + unname(lp_a)),
       pY0 = plogis(dgp$delta_y + lp_y),
       pY1 = plogis(dgp$delta_y + dgp$beta_A + lp_y))
}

dgp_file <- function(cfg, scenario_name) file.path(cfg$dgp_dir, paste0("dgp_", scenario_name, ".rds"))
sim_dir <- function(cfg, scenario_name) file.path(cfg$data_dir, scenario_name)
data_file <- function(cfg, scenario_name, r) file.path(sim_dir(cfg, scenario_name), sprintf("data_%d.rds", as.integer(r)))
truth_file <- function(cfg, scenario_name, r) file.path(sim_dir(cfg, scenario_name), sprintf("truth_%d.rds", as.integer(r)))

# Checksum of a DGP's CONTENT (everything except the build-time session
# stamp), so rebuilding an identical DGP does not look like a change.
dgp_content_md5 <- function(dgp) {
  tf <- tempfile(); on.exit(unlink(tf))
  writeBin(serialize(dgp[setdiff(names(dgp), "session")], NULL, version = 2), tf)
  unname(tools::md5sum(tf))
}

read_dgp <- function(cfg, scenario_name) {
  f <- dgp_file(cfg, scenario_name)
  if (!file.exists(f)) stop("DGP not built for scenario '", scenario_name, "': run scripts/01_build_dgp.R")
  readRDS(f)
}

# One replicate. Every probability is looked up with the SAME row index used
# to pick the covariates, so exposure and outcome probabilities always belong
# to the subject whose covariates they are paired with.
generate_replicate <- function(dgp, anchor, r, cfg) {
  if (dgp$n_anchor != nrow(anchor$full)) stop("DGP and anchor row counts differ")
  seed <- rep_seed(cfg$dgp_seed, dgp$scenario$id, r)
  set_rep_seed(seed)
  N <- dgp$n_anchor
  n <- cfg$replicate_size
  rows <- sample.int(N, n, replace = TRUE)
  A <- stats::rbinom(n, 1L, dgp$pA[rows])
  pY <- ifelse(A == 1L, dgp$pY1[rows], dgp$pY0[rows])
  Y <- stats::rbinom(n, 1L, pY)

  dat <- anchor$full[rows, anchor$analysis_cols, drop = FALSE]
  dat$exposure <- A
  dat$outcome <- Y
  rownames(dat) <- NULL

  truth <- data.frame(anchor_row = rows, pA = dgp$pA[rows],
                      pY0 = dgp$pY0[rows], pY1 = dgp$pY1[rows])
  summary <- data.frame(
    scenario = dgp$scenario$name, rep = as.integer(r), seed = seed, n = n,
    prev_A = mean(A), prev_Y = mean(Y),
    SATE_RD = mean(truth$pY1 - truth$pY0),
    crude_RD = if (any(A == 1L) && any(A == 0L)) mean(Y[A == 1L]) - mean(Y[A == 0L]) else NA_real_,
    auc_true_ps = auc_binary(dgp$lp_a[rows], A),
    stringsAsFactors = FALSE
  )
  list(data = dat, truth = truth, summary = summary)
}
