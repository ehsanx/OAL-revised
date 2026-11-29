#!/bin/bash
# Build the DGP, write the replicate datasets, and run the gate. Submitted by
# slurm/submit_all.sh (resources and mail from slurm/config.sh; never bare).
#   args: <comma-separated scenarios>
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --account=<allocation>
#SBATCH --output=results/logs/slurm/%x_%j.out
#SBATCH --error=results/logs/slurm/%x_%j.err
set -eo pipefail
cd "$SLURM_SUBMIT_DIR"
source slurm/config.sh
source slurm/env.sh
Rscript scripts/01_build_dgp.R "$1"
Rscript scripts/02_generate.R "$1"
Rscript scripts/03_check_dgp.R "$1"     # exits non-zero if the gate fails; method jobs then never start
