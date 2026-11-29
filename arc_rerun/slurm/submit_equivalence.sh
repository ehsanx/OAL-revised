#!/bin/bash
# =============================================================================
# submit_equivalence.sh -- queue the equivalence test (README.md, step 3): the
# ported estimators against the original 2025 functions, one single-core job.
#
#   bash slurm/submit_equivalence.sh
#   DRY_RUN=1 bash slurm/submit_equivalence.sh     (print the sbatch command only)
#
# Job oalr_equiv: 1 CPU, 16G, 04:00:00, END,FAIL e-mail. On "EQUIVALENCE TESTS
# PASSED" it writes results/EQUIVALENCE_PASSED (code_md5 of every method and
# setup_md5, the md5 of setup_record.txt); submit_pilot.sh refuses without a
# current one. The job removes any earlier marker when it starts.
# Refuses (exit 1) unless the R packages match setup_record.txt
# (scripts/check_setup.R; DRY_RUN only warns), and exports the record's md5 as
# OALR_SETUP_MD5 (the job refuses to start if the record changed by then; it
# ends with oalr_after_job, slurm/env.sh); refuses (exit 2) while an
# oalr_equiv job is queued or running, or when squeue fails.
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")/.."
source slurm/config.sh
DRY_RUN="${DRY_RUN:-}"
if [ $# -ne 0 ]; then echo "usage: bash slurm/submit_equivalence.sh   (no arguments; n = 1200 as in README step 3)" >&2; exit 1; fi
if [ -n "${OALR_NSIM:-}${OALR_SIZE:-}${OALR_NBOOT:-}${OALR_RESULTS_DIR:-}${OALR_DATA_DIR:-}${OALR_DGP_DIR:-}" ]; then
  echo "Unset the OALR_* smoke-test variables before submitting production jobs." >&2; exit 1
fi
for v in OALR_RETRY_FAILED OALR_COMMON OALR_ALLOW_MISSING OALR_RLIB; do
  if [ -n "${!v:-}" ]; then
    echo "WARNING: $v=${!v} is set in this shell; sbatch passes it into the job (unset it unless intended)." >&2
  fi
done

# Setup gate: R packages as the job will load them (slurm/env.sh, in a subshell)
# must match setup_record.txt, written by setup_login.sh.
setup_rc=0
setup_out=$( { set +u; source slurm/env.sh >/dev/null || true; } 2>&1
             Rscript scripts/check_setup.R --quiet 2>&1 ) || setup_rc=$?
if [ "$setup_rc" -ne 0 ]; then
  unset OALR_SETUP_MD5
  echo "R packages not set up / changed since setup: run  bash setup_login.sh  (scripts/check_setup.R exit $setup_rc;" \
       "it changes an existing record only with --accept-changes; the last line below says what to do)" >&2
  [ -z "$setup_out" ] || printf '%s\n' "$setup_out" | tail -n 30 | sed 's/^/  | /' >&2
  [ "$setup_rc" -ne 127 ] || echo "  (no Rscript: check that 'module load $R_MODULES' works on this node)" >&2
  [ -n "$DRY_RUN" ] || { echo "refused: nothing submitted." >&2; exit 1; }
  echo "WARNING: DRY_RUN: continuing; a real run refuses here." >&2
else
  # the job refuses to start if setup_record.txt changes before it does (slurm/env.sh)
  OALR_SETUP_MD5=$(md5sum < setup_record.txt | cut -c1-32); export OALR_SETUP_MD5
  echo "setup check passed: R packages match setup_record.txt (md5 $OALR_SETUP_MD5)"
fi

if [ -z "$DRY_RUN" ] && command -v squeue >/dev/null 2>&1; then
  live=$(squeue -h -u "${USER:-$(id -un)}" -n oalr_equiv -o %i 2>/dev/null) || {
    echo "refused: squeue failed, so a queued oalr_equiv job cannot be ruled out; try again shortly." >&2; exit 2; }
  if [ -n "$live" ]; then
    echo "refused: an equivalence job is already queued or running: $(echo $live | tr ' ' ',')." >&2
    echo "Wait for it (squeue -u \$USER -n oalr_equiv), or scancel it first to start a new one." >&2; exit 2
  fi
fi
if [ -f results/EQUIVALENCE_PASSED ]; then
  echo "note: results/EQUIVALENCE_PASSED exists ($(sed -n 's/^date=//p' results/EQUIVALENCE_PASSED | head -n 1));" \
       "the new job removes it when it starts and writes it again only if it passes."
fi

mkdir -p results/logs/slurm   # Slurm opens the log files before the job starts
mail=(); if [ -n "$MAIL_USER" ]; then mail=(--mail-user="$MAIL_USER" --mail-type=END,FAIL); fi
args=(--parsable --account="$ACCOUNT" --job-name=oalr_equiv --nodes=1 --ntasks=1
      --cpus-per-task=1 --mem=16G --time=04:00:00 ${mail[@]+"${mail[@]}"}
      --output=results/logs/slurm/%x_%j.out --error=results/logs/slurm/%x_%j.err
      --wrap="cd $PWD && source slurm/config.sh && source slurm/env.sh && { Rscript tests/test_equivalence.R; rc=\$?; oalr_after_job 'equivalence test'; exit \$rc; }")
if [ -n "$DRY_RUN" ]; then
  echo "sbatch ${args[*]}" >&2; jid="DRYRUN$RANDOM"
else
  jid=$(sbatch "${args[@]}") || { echo "ERROR: sbatch failed; nothing was submitted." >&2; exit 1; }
  jid="${jid%%;*}"   # --parsable prints id[;cluster]
fi
echo "equivalence test: job $jid (1 CPU, 16G, 04:00:00)"
echo "when its END e-mail arrives:"
echo "  results/logs/slurm/oalr_equiv_${jid}.out  -> must end \"EQUIVALENCE TESTS PASSED\", with"
echo "      \"glider: Estimate/SE/CI.Lower/CI.Upper identical\""
echo "  bash slurm/status.sh  -> \"equivalence test passed: <date>\" and the same setup record"
echo "then the pilots: bash slurm/submit_pilot.sh lowerOut 1-2   (README.md, step 4)"
