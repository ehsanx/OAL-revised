#!/bin/bash
# =============================================================================
# submit_pilot.sh -- full-size settings, a couple of replicates per method, to
# confirm the cluster environment and measure time and memory BEFORE the full
# run. The pilot's replicate files are kept and the full run skips them, but
# only if the code is not changed in between (a code change makes collect warn
# about mixed versions; then delete results/raw/*/<scenario>/rep_000[12]* first).
#
#   bash slurm/submit_pilot.sh [scenario] [replicates]     (default: lowerOut 1-2)
#
# replicates: 1-2, 5 or a list such as 1,4 (at most 31). Each job is named
# oalr_pilot_<method>_<scenario>, and its id is printed.
# Run two pilots. Both need the data stage to have passed for their scenario.
#   bash slurm/submit_pilot.sh lowerOut 1-2                 HAL (slowest there), memory
#   METHODS="lasso cclasso oal glider" bash slurm/submit_pilot.sh lowerExp 1-2
# The second covers the tightest cells for the other methods, all in lowerExp.
# Afterwards run `seff <jobid>` on each job:
#   memory per worker ~ (MaxRSS - ~1 GB) / workers; set MEM >= 31 x that x 1.3 + 2 GB
#   time: compare each replicate's time with the list below. Never LOWER a
#   WALLTIME; RAISE it by the rule in slurm/config.sh when a pilot is slower.
# Expected time per replicate at 2025 speed (2 workers on a quiet node):
#   lowerOut: lasso/cclasso ~30 s; OAL ~0.8 h; GLiDeR ~1.4 h; HAL ~23-30 h
#   lowerExp: lasso/cclasso ~20-30 s (up to ~50 s with the corrected data);
#             OAL ~1 h (heavy tail: a few replicates 5x longer); GLiDeR ~5 h
# PILOT GATE (manual; nothing enforces it): submit the full run only after BOTH
# pilots pass all four checks (README.md, "The pilot gate"):
#   runtime   every replicate within the expected times above, or WALLTIME raised
#   memory    MEM set from seff MaxRSS by the rule above
#   recovery  every intended pilot cell has done = 2 (33 for lasso lowerExp
#             after the optional probe below), error = 0, warn = 0
#             (bash slurm/status.sh); one
#             interrupted bootstrap resumed (scancel <jobid> of the GLiDeR
#             lowerOut pilot once checkpoints/rep_0001_glider_boot.rds exists,
#             resubmit it, and check that the saved rows carry a non-NA
#             Boot_Resumed_From); an interim collect ends FAILED 1:0 in sacct;
#             the backup and a stage-and-verify restore pass (README)
#   inference Rscript scripts/check_boot_quality.R all lowerOut,lowerExp
#             exits 0: no percentile-bootstrap row below ceiling(0.9 x n_boot),
#             i.e. 180 of 200 successful draws (exit 5 = flagged; 1 = a file
#             could not be read or checked, nothing to check, or bad arguments).
#             It reads only the files that exist, so exit 0 does not show that
#             every pilot finished: the recovery check above shows that.
# To repeat a SAVED pilot replicate, move it aside with slurm/retry_reps.sh
# first, then rerun this script for it (never submit_all.sh before the gate).
# GLiDeR's bootstrap now checkpoints like OAL's and HAL's; the limits are unchanged.
# Refuses a method while its full-run cell (oalr_<method>_<scenario>) or its
# pilot (oalr_pilot_<method>_<scenario>) is queued or running, or when squeue
# fails: both cover the same replicates. Exit 2 if any method was refused.
# Refuses everything (exit 1) unless the R packages match setup_record.txt
# (scripts/check_setup.R; run bash setup_login.sh), and unless the equivalence
# test (README.md, step 3; bash slurm/submit_equivalence.sh) passed on this code
# and these packages: results/EQUIVALENCE_PASSED, written by
# tests/test_equivalence.R, must exist, every code_md5 it records must equal the
# current one, its setup_md5 must equal the md5 of setup_record.txt now, and it
# must record every method piloted here and n >= 1200 (the default of step 3).
# FORCE=1 overrides the equivalence check only (never the setup check), with a
# warning. It exports the record's md5 as OALR_SETUP_MD5 (a pilot refuses to
# start if setup_record.txt changed by then), and each pilot ends with
# oalr_after_job (slurm/env.sh). No dry-run mode: DRY_RUN set is refused.
# Optional before the launch: METHODS=lasso bash slurm/submit_pilot.sh lowerExp 3-33
# runs 31 workers once on Sockeye (32 CPUs, 66G); the pilots above run 2.
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")/.."
source slurm/config.sh
FORCE="${FORCE:-}"
if [ -n "${DRY_RUN:-}" ]; then   # unlike the other submit scripts: it would really submit
  echo "submit_pilot.sh has no dry-run mode (it always submits): unset DRY_RUN -- nothing submitted" >&2; exit 1
fi
if [ -n "${OALR_NSIM:-}${OALR_SIZE:-}${OALR_NBOOT:-}${OALR_RESULTS_DIR:-}${OALR_DATA_DIR:-}${OALR_DGP_DIR:-}" ]; then
  echo "Unset the OALR_* smoke-test variables before submitting production jobs." >&2; exit 1
fi
# Run switches that reach every job: sbatch exports this shell's environment.
for v in OALR_RETRY_FAILED OALR_COMMON OALR_ALLOW_MISSING OALR_RLIB; do
  if [ -n "${!v:-}" ]; then
    echo "WARNING: $v=${!v} is set in this shell; sbatch passes it into every job (unset it unless intended)." >&2
  fi
done
scen="${1:-lowerOut}"
reps="${2:-1-2}"
case "$scen" in higher|lowerExp|lowerOut|nonnull) ;; *) echo "unknown scenario '$scen'" >&2; exit 1;; esac
for m in $METHODS; do
  case "$m" in crude|lasso|cclasso|oal|glider|hal) ;; *) echo "unknown method '$m'" >&2; exit 1;; esac
done
mkdir -p results/logs/slurm
if [ ! -f "data/dgp/GATE_PASSED_${scen}" ]; then
  echo "The data gate has not passed for '${scen}'. Run: STAGES=\"data\" bash slurm/submit_all.sh" >&2; exit 1
fi
[[ "$reps" =~ ^[0-9]{1,6}(-[0-9]{1,6})?(,[0-9]{1,6}(-[0-9]{1,6})?)*$ ]] || {
  echo "replicates must look like 1-2, 5 or 1,4" >&2; exit 1; }
nrep=0
IFS=, read -r -a parts <<< "$reps"
for p in "${parts[@]}"; do
  a=$(( 10#${p%-*} )); b=$(( 10#${p#*-} ))
  if [ "$a" -lt 1 ] || [ "$a" -gt "$b" ]; then echo "bad replicate range '$p'" >&2; exit 1; fi
  nrep=$(( nrep + b - a + 1 ))
done
[ "$nrep" -le 31 ] || { echo "a pilot runs at most 31 replicates (got $nrep)" >&2; exit 1; }

# Setup gate: R packages as the jobs will load them (slurm/env.sh, in a
# subshell) must match setup_record.txt, written by setup_login.sh. FORCE=1
# does not override it.
setup_record="setup_record.txt"
setup_rc=0
setup_out=$( { set +u; source slurm/env.sh >/dev/null || true; } 2>&1
             Rscript scripts/check_setup.R --quiet 2>&1 ) || setup_rc=$?
if [ "$setup_rc" -ne 0 ]; then
  echo "R packages not set up / changed since setup: run  bash setup_login.sh  (scripts/check_setup.R exit $setup_rc;" \
       "it changes an existing record only with --accept-changes; the last line below says what to do)" >&2
  [ -z "$setup_out" ] || printf '%s\n' "$setup_out" | tail -n 30 | sed 's/^/  | /' >&2
  [ "$setup_rc" -ne 127 ] || echo "  (no Rscript: check that 'module load $R_MODULES' works on this node)" >&2
  echo "refused: nothing submitted." >&2; exit 1
fi
# every job refuses to start if setup_record.txt changes before it does (slurm/env.sh)
OALR_SETUP_MD5=$(md5sum < "$setup_record" | cut -c1-32); export OALR_SETUP_MD5
echo "setup check passed: R packages match $setup_record (md5 $OALR_SETUP_MD5)"

# The equivalence test must have passed on this very code and these packages.
# Its marker holds date=, host=, n=, setup_md5= (md5 of setup_record.txt when
# it ran, or "none") and one "method=<m> code_md5=<md5>" line per method; n
# must be at least the default 1200 that README step 3 runs.
eq_file="results/EQUIVALENCE_PASSED"
eq_rerun="rerun the equivalence job: bash slurm/submit_equivalence.sh"
eq_problem=""
eq_m=(); eq_md5=(); eq_n=""; eq_setup=""
if [ ! -f "$eq_file" ]; then
  eq_problem="$eq_file is missing (run the equivalence job, bash slurm/submit_equivalence.sh, until it ends \"EQUIVALENCE TESTS PASSED\")"
else
  while IFS= read -r ln || [ -n "$ln" ]; do
    if [[ "${ln%$'\r'}" =~ ^method=(crude|lasso|cclasso|oal|glider|hal)[[:space:]]+code_md5=([0-9a-f]{32})([[:space:]]|$) ]]; then
      eq_m+=("${BASH_REMATCH[1]}"); eq_md5+=("${BASH_REMATCH[2]}")
    elif [[ "${ln%$'\r'}" =~ ^n=([0-9]{1,9})$ ]]; then
      eq_n=$(( 10#${BASH_REMATCH[1]} ))
    elif [[ "${ln%$'\r'}" =~ ^setup_md5=([0-9a-f]{32}|none)$ ]]; then
      eq_setup="${BASH_REMATCH[1]}"
    fi
  done < "$eq_file"
  if [ ${#eq_m[@]} -eq 0 ]; then
    eq_problem="$eq_file records no code_md5 ($eq_rerun)"
  else
    want=""
    for m in "${eq_m[@]}" $METHODS; do [[ " $want " == *" $m "* ]] || want="$want $m"; done
    if ! command -v Rscript >/dev/null 2>&1; then
      set +u; source slurm/env.sh >/dev/null || true; set -u   # module scripts may not be set -u safe
    fi
    cur=$(Rscript -e 'source("R/setup.R"); for (m in commandArgs(TRUE)) cat("method=", m, " code_md5=", code_md5(CFG, m), "\n", sep = "")' $want 2>/dev/null) || true
    declare -A now=()
    while IFS= read -r ln; do
      if [[ "$ln" =~ ^method=([a-z]+)\ code_md5=([0-9a-f]{32})$ ]]; then now[${BASH_REMATCH[1]}]="${BASH_REMATCH[2]}"; fi
    done <<< "$cur"
    for m in $want; do
      if [ -z "${now[$m]:-}" ]; then
        eq_problem="the current code_md5 of $m could not be computed (load R: source slurm/config.sh && source slurm/env.sh)"; break
      fi
    done
    if [ -z "$eq_problem" ]; then
      stale=""; missing=""
      for i in "${!eq_m[@]}"; do
        [ "${eq_md5[$i]}" = "${now[${eq_m[$i]}]}" ] || [[ " $stale " == *" ${eq_m[$i]} "* ]] || stale="$stale ${eq_m[$i]}"
      done
      for m in $METHODS; do [[ " ${eq_m[*]} " == *" $m "* ]] || missing="$missing $m"; done
      if [ -n "$stale" ]; then
        eq_problem="the code changed after the equivalence test passed (code_md5 differs for:$stale); $eq_rerun"
      elif [ -n "$missing" ]; then
        eq_problem="$eq_file records no code_md5 for:$missing ($eq_rerun)"
      elif [ -z "$eq_n" ] || [ "$eq_n" -lt 1200 ]; then
        eq_problem="$eq_file records n=${eq_n:-?}, below the 1200 of README step 3 ($eq_rerun)"
      fi
    fi
  fi
  # the packages too: the setup record must be the one the test ran under
  if [ -z "$eq_problem" ]; then
    rec_md5=$(md5sum 2>/dev/null < "$setup_record" | cut -c1-32) || rec_md5=""
    if [ -z "$eq_setup" ] || [ "$eq_setup" = none ]; then
      eq_problem="$eq_file records no setup record (setup_md5=${eq_setup:-missing}: the test ran before setup_login.sh wrote $setup_record); $eq_rerun"
    elif [[ ! "$rec_md5" =~ ^[0-9a-f]{32}$ ]]; then
      eq_problem="the md5 of $setup_record could not be computed; $eq_rerun"
    elif [ "$eq_setup" != "$rec_md5" ]; then
      eq_problem="the R packages were set up again after the equivalence test passed ($setup_record md5 $rec_md5, the test ran under $eq_setup); $eq_rerun"
    fi
  fi
fi
if [ -n "$eq_problem" ]; then
  if [ -z "$FORCE" ]; then echo "refused: $eq_problem. FORCE=1 overrides." >&2; exit 1; fi
  echo "WARNING: FORCE=1: submitting although $eq_problem" >&2
else
  eq_when=$(sed -n 's/^date=//p' "$eq_file" | head -n 1) || true
  echo "equivalence test passed on this code and setup record (${eq_when:+$eq_when, }n=$eq_n)"
fi

in_queue() {  # as in submit_all.sh: fails closed if squeue errors
  command -v squeue >/dev/null 2>&1 || return 1   # no Slurm here (local test)
  local out
  out=$(squeue -h -u "${USER:-$(id -un)}" -n "$1" -o %i 2>/dev/null) || {
    echo "squeue failed: treating $1 as queued" >&2; return 0; }
  [ -n "$out" ]
}
refused=""
for m in $METHODS; do
  live=""
  for q in "oalr_${m}_${scen}" "oalr_pilot_${m}_${scen}"; do
    if in_queue "$q"; then live="${live:+$live, }$q"; fi
  done
  if [ -n "$live" ]; then
    echo "skip pilot $m $scen: jobs named $live are queued or running (they cover the same replicates)" >&2
    refused=1; continue
  fi
  read -r cpus mem time chunk <<< "$(profile_of "$m" "$scen")"
  pc=$(( nrep + 1 ))
  pmem="$(( 2 * nrep + 4 ))G"     # ~2 GB per worker + 4 GB headroom; seff shows the truth
  mail=(); if [ -n "$MAIL_USER" ]; then mail=(--mail-user="$MAIL_USER" --mail-type=END,FAIL); fi
  jid=$(sbatch --parsable --account="$ACCOUNT" --job-name="oalr_pilot_${m}_${scen}" ${mail[@]+"${mail[@]}"} \
        --nodes=1 --ntasks=1 --cpus-per-task="$pc" \
        --mem="$pmem" --time="$time" --output="results/logs/slurm/%x_%j.out" --error="results/logs/slurm/%x_%j.err" \
        --wrap="cd $PWD && source slurm/config.sh && source slurm/env.sh && { Rscript scripts/run_method.R $m $scen $reps $nrep; rc=\$?; oalr_after_job 'pilot $m $scen'; exit \$rc; }")
  jid="${jid%%;*}"   # --parsable prints id[;cluster]
  echo "pilot $m ($scen, replicates $reps, $pc CPUs, $pmem): job $jid"
done
if [ -n "$refused" ]; then exit 2; fi
