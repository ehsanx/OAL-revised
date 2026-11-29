#!/bin/bash
# Submit the NHANES motivating analysis: one single-core job per method.
#   bash slurm/submit_empirical.sh            (all methods)
#   METHODS="crude lasso" bash slurm/submit_empirical.sh
#   DRY_RUN=1 bash slurm/submit_empirical.sh  (print the sbatch commands only)
# When all have finished (no oalr_emp_* jobs in squeue): Rscript scripts/06_time_records.R
#
# Resubmitting is safe. For each method it first runs
# `Rscript scripts/run_empirical.R <m> --check` and skips the method when a VALID
# result exists (readable, this code's code_md5 and this run_empirical.R's
# driver_md5, full n_boot, not reduced, same seed and HAL/TMLE options); an
# invalid one is moved to results/empirical/archived/ by the job itself, which
# then recomputes. It skips a method whose oalr_emp_<m> job is still queued or
# running (also when squeue fails); FORCE=1 queues behind it instead. Every job
# carries --dependency=singleton, so two jobs of one method never run at once:
# a duplicate waits, then exits 0 at start if the first one finished, or resumes
# its bootstrap checkpoint if it died. To recompute a valid result (e.g. a row
# that failed for an environment reason, once that is fixed), move
# results/empirical/<m>.rds into results/empirical/archived/ and resubmit with
# METHODS=<m>.
# Refuses (exit 1) unless the R packages match setup_record.txt
# (scripts/check_setup.R; run bash setup_login.sh); DRY_RUN=1 only warns. It
# exports the record's md5 as OALR_SETUP_MD5: a job refuses to start if
# setup_record.txt changed by then (slurm/env.sh).
set -euo pipefail
cd "$(dirname "$0")/.."
source slurm/config.sh
DRY_RUN="${DRY_RUN:-}"
FORCE="${FORCE:-}"
if [ -n "${OALR_NSIM:-}${OALR_SIZE:-}${OALR_NBOOT:-}${OALR_RESULTS_DIR:-}${OALR_DATA_DIR:-}${OALR_DGP_DIR:-}" ]; then
  echo "Unset the OALR_* smoke-test variables before submitting production jobs." >&2; exit 1
fi
# Run switches that reach every job: sbatch exports this shell's environment.
for v in OALR_RETRY_FAILED OALR_COMMON OALR_ALLOW_MISSING OALR_RLIB; do
  if [ -n "${!v:-}" ]; then
    echo "WARNING: $v=${!v} is set in this shell; sbatch passes it into every job (unset it unless intended)." >&2
  fi
done
mkdir -p results/logs/slurm
for m in $METHODS; do
  case "$m" in crude|lasso|cclasso|oal|glider|hal) ;; *) echo "unknown method '$m'" >&2; exit 1;; esac
done
if ! command -v Rscript >/dev/null 2>&1; then
  set +u; source slurm/env.sh >/dev/null || true; set -u   # module scripts may not be set -u safe
fi
# Setup gate: R packages as the jobs will load them (slurm/env.sh, in a
# subshell) must match setup_record.txt, written by setup_login.sh.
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
in_queue() {  # any job with this name still pending or running? (fails closed if squeue errors)
  [ -n "$DRY_RUN" ] && return 1
  command -v squeue >/dev/null 2>&1 || return 1   # no Slurm here (local test)
  local out
  out=$(squeue -h -u "${USER:-$(id -un)}" -n "$1" -o %i 2>/dev/null) || {
    echo "squeue failed: treating $1 as queued (FORCE=1 overrides)" >&2; return 0; }
  [ -n "$out" ]
}

# check every method before submitting anything; an exit code counts only
# together with the line --check prints for it (anything else: nothing submitted)
todo=()
for m in $METHODS; do
  rc=0; out=$(Rscript scripts/run_empirical.R "$m" --check 2>&1) || rc=$?
  line=$(printf '%s\n' "$out" | grep "^$m: " | tail -n 1) || true
  line="${line#"$m: "}"
  case "$rc:$line" in
    "0:valid result"*) echo "skip $m: $line"; continue;;
    "3:no result yet"*) ;;
    "4:INVALID result"*) echo "$m: $line -- the job will move it to results/empirical/archived/ and recompute";;
    *) echo "could not check the existing result of $m (exit $rc); nothing submitted:" >&2
       echo "$out" | tail -n 5 >&2
       echo "(load R first: source slurm/config.sh && source slurm/env.sh)" >&2; exit 1;;
  esac
  name="oalr_emp_${m}"
  if in_queue "$name"; then
    if [ -z "$FORCE" ]; then
      echo "skip $m: a job named $name is still queued or running (FORCE=1 queues behind it)"; continue
    fi
    echo "WARNING: FORCE=1: $name is queued or running; the new job waits for it (singleton)" \
         "and rechecks the result at start" >&2
  fi
  todo+=("$m")
done

for m in ${todo[@]+"${todo[@]}"}; do
  read -r mem time <<< "$(emp_profile_of "$m")"
  mail=(); if [ -n "$MAIL_USER" ]; then mail=(--mail-user="$MAIL_USER" --mail-type=END,FAIL); fi
  args=(--parsable --account="$ACCOUNT" --job-name="oalr_emp_${m}" --dependency=singleton ${mail[@]+"${mail[@]}"}
        --mem="$mem" --time="$time" slurm/job_empirical.sbatch "$m")
  if [ -n "$DRY_RUN" ]; then echo "sbatch ${args[*]}" >&2; jid="DRYRUN$RANDOM"; else jid=$(sbatch "${args[@]}"); fi
  echo "empirical $m: job $jid ($mem, $time, 1 CPU)"
done
[ ${#todo[@]} -gt 0 ] || echo "nothing to submit"
