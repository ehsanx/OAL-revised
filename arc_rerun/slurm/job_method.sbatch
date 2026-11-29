#!/bin/bash
# One array task of one method x scenario. Submitted by slurm/submit_all.sh,
# which sets --cpus-per-task, --mem, --time, --array and the mail options from
# slurm/config.sh: never sbatch this file bare. --account repeats ACCOUNT there.
#   args: <method> <scenario> <replicates-per-task>
# Exit status: run_method.R's. Afterwards slurm/env.sh's oalr_after_job notes in
# results/PACKAGES_CHANGED.txt if the R packages changed while the task ran.
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --account=<allocation>
#SBATCH --output=results/logs/slurm/%x_%A_%a.out
#SBATCH --error=results/logs/slurm/%x_%A_%a.err
set -eo pipefail
cd "$SLURM_SUBMIT_DIR"
source slurm/config.sh
source slurm/env.sh
rc=0; Rscript scripts/run_method.R "$1" "$2" "array:$3" || rc=$?
oalr_after_job "$1 $2"
exit "$rc"
