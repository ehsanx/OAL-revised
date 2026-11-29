#!/bin/bash
# Environment check + end-to-end smoke test, on a compute node, before anything big runs.
# Submitted by slurm/submit_all.sh (resources and mail from slurm/config.sh; never bare).
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --account=<allocation>
#SBATCH --output=results/logs/slurm/%x_%j.out
#SBATCH --error=results/logs/slurm/%x_%j.err
set -eo pipefail
cd "$SLURM_SUBMIT_DIR"
source slurm/config.sh
source slurm/env.sh
Rscript scripts/00_check_env.R
export OALR_SMOKE_DIR="$PWD/results/smoke_test"
Rscript tests/smoke_test.R
