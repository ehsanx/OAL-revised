# =============================================================================
# slurm/config.sh -- cluster settings (account, modules, resources). The
# statistical settings, including the number of replicates, live in
# config/config.R; the submit scripts read n_sim from there.
#
# Jobs get their resources and mail from this file, on the sbatch command line
# of slurm/submit_all.sh, submit_pilot.sh and submit_empirical.sh;
# submit_equivalence.sh takes only ACCOUNT and MAIL_USER from here (its 1 CPU,
# 16G, 04:00:00 and END,FAIL are set in the script). The job_*.sbatch headers
# carry --account, --nodes, --ntasks and the log paths (plus job_collect's job
# name and job_empirical's single CPU), so never sbatch a job_*.sbatch bare: it
# would run with Slurm's default CPUs, memory and time, and send no e-mail.
# This is the one file meant to be edited after unpacking: setup_login.sh
# reports it as "edited (allowed)" against MD5SUMS.txt; any other edit stops it.
# Set ACCOUNT and MAIL_USER below, and the account in the job_*.sbatch headers,
# before you build the zip: run tools/make_zip.py and deploy it as README.md,
# "A rebuilt zip", says.
#
# Deliberate deviations from the usual Sockeye job pattern (README.md too):
#  - resources and mail per submission, not in the #SBATCH headers: profiles
#    differ per cell, and a resubmitted task is sized to what it has left;
#  - the final collect depends with afterany, not afterok: a method task exits 1
#    on any failed replicate, so afterok would strand the collect and no "done"
#    e-mail would come; the collect's exit code says whether the campaign is
#    complete. It waits for every live job of the campaign and is a singleton;
#  - sparse arrays (only the tasks with missing replicates) instead of asserting
#    SLURM_ARRAY_TASK_COUNT: submit_all.sh and run_method.R share one
#    task-to-replicate formula, and the collect's completeness gate backs it up;
#  - CPUS-1 future multisession workers per task (31 of 32 cores; the
#    coordinator keeps one) instead of mclapply;
#  - the library is R's default user library, derived by R for whoever runs
#    setup, shared with other projects, with a version guard:
#    slurm/env.sh makes every job use only it and R's own, and jobs and submit
#    scripts refuse when a package differs from setup_record.txt
#    (setup_login.sh, scripts/check_setup.R).
# =============================================================================

ACCOUNT="<allocation>"            # Sockeye allocation code (the job_*.sbatch headers repeat it)
MAIL_USER=""                      # empty = no e-mail
MAIL_TYPE="FAIL"                  # arrays and stages: FAIL only (END would mail once per array, ~30 arrays)
MAIL_TYPE_FINAL="END,FAIL"        # the one "done" e-mail: the final collect, else a final smoke/data stage
# The collect's e-mail reads COMPLETED only when every expected cell is complete
# with no failed rows and the summary ran; otherwise FAILED with a nonzero exit
# code (meanings: slurm/job_collect.sbatch, scripts/04_collect.R), or TIMEOUT or
# OUT_OF_MEMORY when Slurm killed it. Interim collects (README.md) normally end
# FAILED 1 and deliberately send no e-mail. Pilots and empirical jobs are single
# long jobs and each sends END,FAIL.
R_MODULES="gcc/9.4.0 r/4.4.0"     # the modules the 2025 runs used on Sockeye

# Which cells to run. "nonnull" is the optional non-null arm; it
# costs about a third more compute. Add it here, or submit it
# later with: SCENARIOS="nonnull" STAGES="data methods collect" bash slurm/submit_all.sh
SCENARIOS="${SCENARIOS:-higher lowerExp lowerOut}"
METHODS="${METHODS:-crude lasso cclasso oal glider hal}"

# Resource profile per method: "CPUS MEM WALLTIME REPLICATES_PER_ARRAY_TASK".
# A scenario-specific profile overrides it: PROFILE_<method>_<scenario>.
# One array task runs REPLICATES_PER_ARRAY_TASK replicates on CPUS-1 parallel
# R workers. 32 CPUs fits Sockeye's skylake nodes (40 forces the scarcer
# cascade nodes).
# WALLTIME. Elapsed time per replicate in the 2025 Sockeye runs, median and
# maximum over ~1,000 replicates, for higher / lowerExp / lowerOut. Each
# replicate ran as one of 39 single-threaded R workers sharing a 40-CPU node,
# the same load as a full task here (31 workers on 32 CPUs). cclasso is from
# a 2026 rerun (binomial targeting).
#   lasso    median 24 / 22 / 34 s         max 34 / 40 / 51 s
#   cclasso  median 23 / 33 / 31 s         max 26 / 141 / 38 s
#   OAL      median 1.64 / 1.98 / 1.62 h   max 3.89 / 10.52 / 2.61 h
#   GLiDeR   median 4.95 / 9.94 / 2.70 h   max 7.55 / 13.14 / 6.14 h
#   HAL      median 21.2 / 21.6 / 39.5 h   max 36.0 / 31.7 / 52.0 h
# An OAL/GLiDeR/HAL task runs its 31 replicates at once, so its wall time is
# the slowest of the 31; each limit is at least 1.5x the 2025 maximum (HAL
# lowerOut 1.85x). A lasso/cclasso/crude task runs all 1,000 replicates, about
# 1000/31 x the per-replicate time. The lowerExp profiles carry extra margin:
# every tight cell is there, the corrected data have not been timed there at
# full size (test runs suggest lasso and cclasso are 1.6-1.8x slower than in
# 2025, about 35-60 min per task). The limits were set before GLiDeR's bootstrap
# was checkpointed and are kept unchanged.
# A longer limit costs no core-hours (charges follow elapsed time), though the
# job may wait a little longer for backfill. The non-null arm uses the base
# profiles; its cost is like higher.
# Never LOWER a limit after the pilot: it runs 2 workers on a quieter node,
# which makes OAL/GLiDeR about 2x and HAL 1.3-1.75x faster than a full task.
# RAISE it when k = pilot time x F / 2025 median exceeds 1, with F = 2 (OAL,
# GLiDeR), 1.5 (HAL) or 1.2 (lasso, cclasso): set WALLTIME to at least
# 1.5 x k x the 2025 maximum (OAL, GLiDeR, HAL), or at least
# 1.5 x 1.2 x 1000/31 x the pilot time per replicate (lasso, cclasso).
# If a task still hits its limit, resubmit with STAGES="methods collect" once
# its jobs have left squeue: finished replicates are skipped, and the OAL,
# GLiDeR and HAL bootstraps resume from their last checkpoint (every 10 draws;
# the point fit is redone).
# MEM: one R worker peaked at about 0.5 GB during a full-size (n = 4,500) HAL
# fit in local testing, so 31 workers need roughly 16 GB; the requests below
# leave a 3-4x margin. After the pilot, size it as
#   (seff MaxRSS - ~1 GB) / workers-in-pilot x 31 x 1.3 + 2 GB.
PROFILE_crude="2 4G 01:00:00 1000"
PROFILE_lasso="32 48G 02:00:00 1000"
PROFILE_lasso_lowerExp="32 48G 04:00:00 1000"
PROFILE_cclasso="32 48G 02:00:00 1000"
PROFILE_cclasso_lowerExp="32 48G 04:00:00 1000"
PROFILE_oal="32 48G 16:00:00 31"
PROFILE_oal_lowerExp="32 48G 24:00:00 31"
PROFILE_glider="32 48G 24:00:00 31"
PROFILE_glider_lowerExp="32 48G 48:00:00 31"
PROFILE_hal="32 64G 72:00:00 31"
PROFILE_hal_lowerOut="32 64G 96:00:00 31"

# Single-core jobs for the empirical (NHANES) analysis: "MEM WALLTIME".
# 2025 estimator times, one process on an exclusive 40-CPU node: lasso 11 s,
# cclasso 14 s, OAL 2.2 h, GLiDeR 7.4 h, HAL 16.4 h. These 1-CPU jobs can share
# a node with full simulation tasks, which may make them 2-3x slower. GLiDeR's
# 32 h was set before its bootstrap was checkpointed and is kept (a longer limit
# costs nothing); a killed job now resumes from its checkpoint when resubmitted.
EMP_crude="4G 00:20:00"
EMP_lasso="8G 01:00:00"
EMP_cclasso="8G 01:00:00"
EMP_oal="8G 08:00:00"
EMP_glider="8G 32:00:00"
EMP_hal="16G 72:00:00"

profile_of() {   # profile_of <method> [scenario]  -> "CPUS MEM TIME CHUNK"
  local v="PROFILE_$1_${2:-}"
  if [ -n "${2:-}" ] && [ -n "${!v:-}" ]; then echo "${!v}"; return; fi
  v="PROFILE_$1"; echo "${!v:-}"
}
emp_profile_of() {
  local v="EMP_$1"; echo "${!v:-}"
}
