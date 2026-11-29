#!/bin/bash
# The NHANES motivating analysis for ONE method, on ONE core (its runtime is reported).
# Submitted by slurm/submit_empirical.sh (memory, time and mail from slurm/config.sh; never bare).
#   args: <method>
# Exit status: run_empirical.R's; afterwards oalr_after_job (slurm/env.sh) as in job_method.sbatch.
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --account=<allocation>
#SBATCH --cpus-per-task=1
#SBATCH --output=results/logs/slurm/%x_%j.out
#SBATCH --error=results/logs/slurm/%x_%j.err
set -eo pipefail
cd "$SLURM_SUBMIT_DIR"
source slurm/config.sh
source slurm/env.sh
rc=0; Rscript scripts/run_empirical.R "$1" || rc=$?
oalr_after_job "empirical $1"
exit "$rc"
