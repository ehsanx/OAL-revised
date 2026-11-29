#!/bin/bash
# =============================================================================
# retry_reps.sh -- targeted retry of chosen replicates of ONE method x scenario,
# e.g. after a transient (environment) failure, once the environment is fixed.
#
#   bash slurm/retry_reps.sh <method> <scenario> <reps|failed-rows|errors>
#
#   reps         e.g. 3,17,40-45: these replicates, whatever their state (1..n_sim)
#   failed-rows  replicates saved with failed pipeline rows (rep_NNNN.warn.rds)
#   errors       replicates that failed (rep_NNNN.error.rds and no result file)
#   DRY_RUN=1    list what would be moved; move nothing
#
# Moves each selected replicate's rep_NNNN.rds, .warn.rds and .error.rds into
# results/raw/<method>/<scenario>/archived/<time>/ and prints the rerun
# commands: submit_pilot.sh for pilot replicates before the full launch (the
# pilot gate), submit_all.sh after it. Nothing is deleted, and run_method.R,
# 04_collect.R, status.sh and submit_all.sh look only at the cell folder
# itself, never into archived/.
# Bootstrap checkpoints stay, so a replicate that failed mid-bootstrap resumes;
# one that had a result file has no checkpoint left and is recomputed in full.
# Seeds are fixed per replicate, so a retry helps only a failure caused by the
# environment (memory, file system, packages): a deterministic one repeats.
# Refuses while jobs of this cell (oalr_<method>_<scenario>) or its pilot
# (oalr_pilot_<method>_<scenario>) are queued or running, or when squeue fails.
# Exit status: 0 done or nothing to do; 1 usage or move error; 2 refused.
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")/.."
DRY_RUN="${DRY_RUN:-}"
if [ $# -ne 3 ]; then
  echo "usage: bash slurm/retry_reps.sh <method> <scenario> <reps|failed-rows|errors>" >&2; exit 1
fi
m="$1"; s="$2"; sel="$3"
case "$m" in crude|lasso|cclasso|oal|glider|hal) ;; *) echo "unknown method '$m'" >&2; exit 1;; esac
case "$s" in higher|lowerExp|lowerOut|nonnull) ;; *) echo "unknown scenario '$s'" >&2; exit 1;; esac
if [ -n "${OALR_NSIM:-}${OALR_SIZE:-}${OALR_NBOOT:-}${OALR_RESULTS_DIR:-}${OALR_DATA_DIR:-}${OALR_DGP_DIR:-}" ]; then
  echo "Unset the OALR_* smoke-test variables: this script works on the production results/." >&2; exit 1
fi
# Run switches that would reach the rerun jobs: sbatch exports this shell's environment.
for v in OALR_RETRY_FAILED OALR_COMMON OALR_ALLOW_MISSING OALR_RLIB; do
  if [ -n "${!v:-}" ]; then
    echo "WARNING: $v=${!v} is set in this shell; sbatch passes it into every job (unset it unless intended)." >&2
  fi
done
d="results/raw/$m/$s"
[ -d "$d" ] || { echo "no results folder $d" >&2; exit 1; }

in_queue() {  # as in submit_all.sh: fails closed if squeue errors
  command -v squeue >/dev/null 2>&1 || return 1   # no Slurm here (local test)
  local out
  out=$(squeue -h -u "${USER:-$(id -un)}" -n "$1" -o %i 2>/dev/null) || {
    echo "squeue failed: treating $1 as queued" >&2; return 0; }
  [ -n "$out" ]
}
for name in "oalr_${m}_${s}" "oalr_pilot_${m}_${s}"; do
  if in_queue "$name"; then
    echo "refused: jobs named $name are queued or running; files must not move under a live task." >&2
    echo "Wait until squeue -u \$USER -n $name shows none, then rerun this." >&2; exit 2
  fi
done

ids=()
case "$sel" in
  failed-rows)
    for f in "$d"/rep_*.warn.rds; do
      if [[ "${f##*/}" =~ ^rep_([0-9]+)[.]warn[.]rds$ ]]; then ids+=($(( 10#${BASH_REMATCH[1]} ))); fi
    done;;
  errors)
    for f in "$d"/rep_*.error.rds; do
      [[ "${f##*/}" =~ ^rep_([0-9]+)[.]error[.]rds$ ]] || continue
      if [ -e "$d/rep_${BASH_REMATCH[1]}.rds" ]; then   # collect ignores it: the replicate is done
        echo "note: ${f##*/} sits next to a finished result; not selected (name it explicitly to rerun it)"
      else
        ids+=($(( 10#${BASH_REMATCH[1]} )))
      fi
    done;;
  *)
    [[ "$sel" =~ ^[0-9]{1,6}(-[0-9]{1,6})?(,[0-9]{1,6}(-[0-9]{1,6})?)*$ ]] || {
      echo "the selection must be replicate ids like 3,17,40-45, or failed-rows, or errors" >&2; exit 1; }
    # the number of replicates comes from config/config.R, as in submit_all.sh
    if ! command -v Rscript >/dev/null 2>&1; then
      set +u; source slurm/config.sh >/dev/null; source slurm/env.sh >/dev/null || true; set -u
    fi
    NSIM=$(Rscript -e 'source("config/config.R"); cat(oalr_config()$n_sim)' 2>/dev/null) || true
    [[ "${NSIM:-}" =~ ^[0-9]+$ ]] || { echo "could not read n_sim from config/config.R (load R first)" >&2; exit 1; }
    declare -A seen=()
    IFS=, read -r -a parts <<< "$sel"
    for p in "${parts[@]}"; do
      a=$(( 10#${p%-*} )); b=$(( 10#${p#*-} ))
      if [ "$a" -lt 1 ] || [ "$a" -gt "$b" ]; then echo "bad replicate range '$p'" >&2; exit 1; fi
      if [ "$b" -gt "$NSIM" ]; then echo "replicate $b is beyond n_sim = $NSIM: no task runs it" >&2; exit 1; fi
      for (( r = a; r <= b; r++ )); do
        if [ -z "${seen[$r]:-}" ]; then seen[$r]=1; ids+=("$r"); fi
      done
    done;;
esac

files=()
for r in ${ids[@]+"${ids[@]}"}; do
  printf -v tag 'rep_%04d' "$r"
  n0=${#files[@]}
  for f in "$d/$tag.rds" "$d/$tag.warn.rds" "$d/$tag.error.rds"; do
    if [ -e "$f" ]; then files+=("$f"); fi
  done
  if [ "${#files[@]}" -eq "$n0" ]; then echo "note: $tag has no result or error file (a resubmission runs it anyway)"; fi
done
all=$(echo ${ids[@]+"${ids[@]}"} | tr ' ' ',')
list="$all"
[ "${#list}" -le 120 ] || list="${list:0:120}..."
if [ "${#files[@]}" -eq 0 ]; then echo "nothing to move in $d (selection: $sel)"; exit 0; fi
if [ -n "$DRY_RUN" ]; then
  echo "DRY_RUN: would move ${#files[@]} file(s) of ${#ids[@]} replicate(s) ($list) from $d into $d/archived/<time>/:"
  printf '  %s\n' "${files[@]##*/}"
  exit 0
fi

mkdir -p "$d/archived"
ts=$(date +%Y%m%d-%H%M%S); adir="$d/archived/$ts"; k=1
until mkdir "$adir" 2>/dev/null; do   # a fresh folder per retry: nothing is ever overwritten
  k=$(( k + 1 )); adir="$d/archived/${ts}_$k"
  [ "$k" -le 50 ] || { echo "could not create a folder under $d/archived" >&2; exit 1; }
done
for f in "${files[@]}"; do
  mv -n -- "$f" "$adir/" || true
  if [ -e "$f" ] || [ ! -e "$adir/${f##*/}" ]; then
    echo "could not move $f into $adir/ (files moved so far are there; nothing was deleted)" >&2; exit 1
  fi
done
echo "moved ${#files[@]} file(s) of ${#ids[@]} replicate(s) ($list) into $adir/"
echo "to undo, before resubmitting: mv -n $adir/rep_* $d/"
echo "rerun them once squeue shows no oalr_${m}_${s} or oalr_pilot_${m}_${s} jobs (one recovery submission per cell):"
if [ "${#ids[@]}" -le 31 ]; then
  echo "  pilot replicates, before the full launch (the full run must wait for the pilot gate):"
  echo "    METHODS=$m bash slurm/submit_pilot.sh $s $all"
fi
echo "  after the full launch:"
echo "    STAGES=\"methods collect\" METHODS=$m SCENARIOS=$s bash slurm/submit_all.sh"
