# =============================================================================
# test_tmle_version.R -- show that tmle 2.1.1 with target.gwt = TRUE reproduces
# tmle 2.0.1.1 (the version used in the 2025 runs) exactly.
#
#   Rscript tests/test_tmle_version.R
#
# Needs internet once: it downloads tmle_2.0.1.1.tar.gz from the CRAN archive
# into a temporary library. It builds 12 full-size TMLE input sets (Q and g1W)
# from the corrected DGP, then runs tmle() in three child R processes:
#   A  tmle 2.0.1.1, defaults                         (the 2025 estimator)
#   B  tmle 2.1.1, defaults                           (would silently differ)
#   C  tmle 2.1.1, target.gwt = TRUE, evalATT = FALSE (what this code uses)
# PASS if A and C agree to 1e-12 on the ATE, its variance and its interval.
# =============================================================================

source("R/setup.R")
cfg <- CFG
tmp <- file.path(tempdir(), "tmle_version_test"); dir.create(tmp, showWarnings = FALSE)
lib_old <- file.path(tmp, "lib_2.0.1.1"); dir.create(lib_old, showWarnings = FALSE)
if (!dir.exists(file.path(lib_old, "tmle"))) {
  tf <- file.path(tmp, "tmle_2.0.1.1.tar.gz")
  utils::download.file("https://cran.r-project.org/src/contrib/Archive/tmle/tmle_2.0.1.1.tar.gz", tf, mode = "wb", quiet = TRUE)
  install.packages(tf, lib = lib_old, repos = NULL, type = "source", quiet = TRUE)
}

anchor <- load_anchor(cfg)
inp <- list()
for (s in c("higher", "lowerExp", "lowerOut")) {
  dgp <- build_dgp(anchor, get_scenario(cfg, s), cfg)
  for (r in 1:4) {
    g <- generate_replicate(dgp, anchor, r, cfg)
    prep <- prepare_replicate(g$data, cfg)
    d <- prep$analysis_df
    covs <- c(prep$investigator_covs, head(prep$proxy_names, 30))
    q <- glm(as.formula(paste("outcome ~ exposure +", paste(covs, collapse = "+"))), data = d, family = binomial)
    d0 <- d; d0$exposure <- 0; d1 <- d; d1$exposure <- 1
    ps <- ps_trunc(fitted(glm(as.formula(paste("exposure ~", paste(covs, collapse = "+"))), data = d, family = binomial)))
    inp[[paste(s, r)]] <- list(Y = d$outcome, A = d$exposure, W = d[, covs],
                               Q = cbind(predict(q, d0, type = "response"), predict(q, d1, type = "response")), g1W = ps)
  }
}
inp_file <- file.path(tmp, "inputs.rds"); saveRDS(inp, inp_file)

child <- file.path(tmp, "child.R")
writeLines(c(
  "a <- commandArgs(TRUE); if (a[1] != 'default') .libPaths(c(a[1], .libPaths()))",
  "suppressPackageStartupMessages(library(tmle))",
  "inp <- readRDS(a[3])",
  "res <- t(sapply(inp, function(z) {",
  "  f <- if (a[2] == 'pinned') tmle::tmle(Y = z$Y, A = z$A, W = z$W, Q = z$Q, g1W = z$g1W, family = 'binomial', target.gwt = TRUE, evalATT = FALSE)",
  "       else tmle::tmle(Y = z$Y, A = z$A, W = z$W, Q = z$Q, g1W = z$g1W, family = 'binomial')",
  "  e <- f$estimates$ATE; c(psi = e$psi, var = e$var.psi, lo = e$CI[1], hi = e$CI[2]) }))",
  "saveRDS(list(version = as.character(packageVersion('tmle')), res = res), a[4])"), child)
rs <- file.path(R.home("bin"), "Rscript")
run <- function(lib, mode, out) { system2(rs, c(child, lib, mode, inp_file, out)); readRDS(out) }
A <- run(lib_old, "defaults", file.path(tmp, "A.rds"))
B <- run("default", "defaults", file.path(tmp, "B.rds"))
C <- run("default", "pinned", file.path(tmp, "C.rds"))
dAC <- max(abs(A$res - C$res)); dAB <- max(abs(A$res - B$res))
cat(sprintf("A: tmle %s defaults | B: tmle %s defaults | C: tmle %s target.gwt=TRUE, evalATT=FALSE\n",
            A$version, B$version, C$version))
cat(sprintf("max |A - C| = %.2e   (must be < 1e-12)\nmax |A - B| = %.2e   (the silent change the pin prevents)\n", dAC, dAB))
ok <- A$version == "2.0.1.1" && dAC < 1e-12
cat(if (ok) "TMLE VERSION TEST PASSED\n" else "TMLE VERSION TEST FAILED\n")
quit(status = if (ok) 0 else 1)
