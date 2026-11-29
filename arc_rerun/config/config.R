# =============================================================================
# config.R -- every setting of the re-run, in one place.
#
# Tags used below:
#   [ORIGINAL]  unchanged from the 2025 runs reported in the submitted manuscript
#   [CHANGED]   differs from the 2025 runs; the reason is given on the same line
#   [NEW]       did not exist in the 2025 runs
#
# A few values can be overridden through environment variables prefixed OALR_.
# They exist ONLY for the smoke test and the pilot. Never set them for the
# production run: scripts/run_method.R refuses to write production results when
# any of OALR_SIZE, OALR_NSIM or OALR_NBOOT is set (see oalr_is_reduced()).
# =============================================================================

oalr_config <- function(root = getwd()) {
  env_int <- function(name, default) {
    v <- Sys.getenv(name, "")
    if (nzchar(v)) as.integer(v) else default
  }
  env_chr <- function(name, default) {
    v <- Sys.getenv(name, "")
    if (nzchar(v)) v else default
  }

  cfg <- list(
    root = root,

    # ---- inputs -------------------------------------------------------------
    # Anchor cohort: NHANES 2013-2018, n = 7,585 [ORIGINAL]; built by the scripts
    # in anchor_build/ at the repository root.
    anchor_file   = file.path(root, "data", "anchor", "MasterPlasmodeData.RData"),
    anchor_md5    = "96a7806bb412788e890f3686c36b4757",  # checked by scripts/01_build_dgp.R
    glider_source = file.path(root, "R", "third_party", "GLiDeR_Rfunctions.txt"),
    # Koch, Vock & Wolfson (2018), unmodified. md5 of the text with carriage
    # returns removed, so LF and CRLF copies of the same file both pass.
    glider_md5    = "bbb1a79c5ff0798ccbd6511efdabc6ff",

    # ---- outputs ------------------------------------------------------------
    dgp_dir     = env_chr("OALR_DGP_DIR",     oalr_default_dirs(root)$dgp_dir),
    data_dir    = env_chr("OALR_DATA_DIR",    oalr_default_dirs(root)$data_dir),
    results_dir = env_chr("OALR_RESULTS_DIR", oalr_default_dirs(root)$results_dir),

    # ---- simulation size ----------------------------------------------------
    replicate_size = env_int("OALR_SIZE", 4500L),  # [ORIGINAL] n per replicate
    n_sim          = env_int("OALR_NSIM", 1000L),  # [ORIGINAL] replicates per scenario
    n_boot         = env_int("OALR_NBOOT", 200L),  # [ORIGINAL] bootstrap resamples (OAL, GLiDeR, HAL G-comp)

    # ---- seeds --------------------------------------------------------------
    # [CHANGED] Seeds are now derived per scenario AND per replicate, so a
    # replicate's data and analysis do not depend on how replicates are split
    # across Slurm tasks or workers. Scenarios get independent data (the 2025
    # run reused set.seed(111) for every scenario, so two scenarios shared
    # individuals and exposure draws; see the simulation workflow in the repository README).
    dgp_seed      = 20261001L,
    analysis_seed = 123L,   # [ORIGINAL] base value; now offset per scenario/replicate

    # ---- data-generating process (see R/dgp.R) ----------
    # [CHANGED] Plasmode 0.1.0 is no longer used. R/dgp.R implements the same
    # intended design (generate-treatment plasmode; Shaw et al. 2026) directly:
    # covariate rows are resampled at random from the anchor, exposure is drawn
    # from the fitted exposure model evaluated on THOSE rows, and the outcome is
    # drawn from the fitted outcome model evaluated on those rows and on the
    # SIMULATED exposure.
    mm_out_simple_count = 5,  # [ORIGINAL] 5x multiplier on the proxy-burden count (MMOut)
    scenarios = list(
      # Names: [CHANGED] "frequent / rare exposure / rare outcome" are renamed
      # "higher prevalence / lower exposure prevalence / lower outcome
      # prevalence". Target prevalences [ORIGINAL].
      higher = list(id = 1L, label = "Higher prevalence",
                    exposure_prev = 0.30, outcome_prev = 0.30, effect_or = 1.0,
                    legacy = "scenario", core = TRUE),
      lowerExp = list(id = 2L, label = "Lower exposure prevalence",
                      exposure_prev = 0.10, outcome_prev = 0.30, effect_or = 1.0,
                      legacy = "scenarioER", core = TRUE),
      lowerOut = list(id = 3L, label = "Lower outcome prevalence",
                      exposure_prev = 0.30, outcome_prev = 0.10, effect_or = 1.0,
                      legacy = "scenarioOR", core = TRUE),
      # [NEW, OPTIONAL] one non-null arm. Conditional
      # odds ratio 1.5 for the simulated exposure; the true marginal risk
      # difference is computed exactly in R/dgp.R and stored with the DGP.
      nonnull = list(id = 4L, label = "Higher prevalence, non-null (OR 1.5)",
                     exposure_prev = 0.30, outcome_prev = 0.30, effect_or = 1.5,
                     legacy = "scenarioNN", core = FALSE)
    ),

    # ---- analysis (identical to the 2025 scripts unless tagged) -------------
    inv_covs = c("age.cat", "sex", "education",
                 "race", "marital", "income", "born",
                 "year", "diabetes.family.history",
                 "medical.access", "smoking",
                 "diet.healthy", "physical.activity",
                 "sleep", "uric.acid", "protein.total",
                 "bilirubin.total", "phosphorus", "sodium",
                 "potassium", "globulin", "calcium.total",
                 "systolicBP", "diastolicBP", "high.cholesterol"),  # [ORIGINAL]
    proxy_prefix = "rec_dx_",   # [ORIGINAL]
    min_freq     = 20L,         # [ORIGINAL] proxies with < 20 events in a replicate are dropped
    v_folds      = 10L,         # [ORIGINAL]
    lasso_type_measures = c("deviance", "mse"),        # [ORIGINAL]
    oal_lambda_grid  = seq(-26, -18, by = 2),          # [ORIGINAL]
    oal_gamma_factor = 2,                              # [ORIGINAL]
    hal_max_degree   = 1L,                             # [ORIGINAL]

    # [CHANGED] HAL outcome model: the treatment indicator is now passed as an
    # UNPENALIZED covariate (hal9001 X_unpenalized). In the 2025 runs it was
    # penalized, and under the null its single basis function was shrunk to
    # exactly zero in 69-87% of replicates, so HAL G-computation returned
    # exactly 0 (Finding B). Set FALSE to reproduce the 2025 specification.
    hal_unpenalize_A = TRUE,
    # [NEW] Also record, as a diagnostic column, the G-computation point
    # estimate under the 2025 (penalized-treatment) specification. One extra
    # HAL fit per replicate; no bootstrap.
    hal_penalized_A_diagnostic = TRUE,
    # [CHANGED] HAL-TMLE reuses the HAL G-computation outcome fit as its
    # initial Q instead of refitting an identical model (the 2025 script fit
    # the same Q twice). Saves one HAL fit; the estimator is unchanged.
    hal_tmle_share_Q = TRUE,

    # [ORIGINAL estimator, now explicit] TMLE targeting step. The 2025 runs used
    # tmle 2.0.1.1, whose default is the weighted-regression targeting
    # (target.gwt = TRUE); tmle 2.1.1 changed the default to FALSE. TRUE
    # reproduces the 2025 estimator exactly (tests/test_equivalence.R); the other
    # variant is stored too (TMLE_AltTarget_* columns).
    tmle_target_gwt = TRUE,

    # ---- execution ----------------------------------------------------------
    boot_checkpoint_every = 10L,  # [NEW] OAL, GLiDeR and HAL bootstraps resume after interruption
    methods = c("crude", "lasso", "cclasso", "oal", "glider", "hal")
  )
  cfg$scenario_names <- names(cfg$scenarios)
  cfg
}

oalr_default_dirs <- function(root) {
  list(dgp_dir = file.path(root, "data", "dgp"),
       data_dir = file.path(root, "data", "sim"),
       results_dir = file.path(root, "results"))
}

# TRUE when any smoke-test override is active.
oalr_is_reduced <- function() {
  any(nzchar(Sys.getenv(c("OALR_SIZE", "OALR_NSIM", "OALR_NBOOT"), "")))
}
