#!/bin/bash
# =============================================================================
# submit_all.sh -- submit the re-run as a dependency chain:
#
#   smoke (env check + toy end-to-end run)
#     -> data (build DGP, write the replicates, GATE)
#       -> methods (one job array per method x scenario)
#         -> collect (always runs, even if some tasks failed)
#
# Usage, from the project root on a login node:
#   bash slurm/submit_all.sh                                   # everything (methods need the equivalence marker)
#   STAGES="data methods collect" bash slurm/submit_all.sh     # skip the smoke test
#   STAGES="methods collect" bash slurm/submit_all.sh          # data already gated
#   SCENARIOS="nonnull" STAGES="data methods collect" bash slurm/submit_all.sh
#   METHODS="lasso cclasso" STAGES="methods" bash slurm/submit_all.sh   # no collect: add it on the last call
#   STAGES="collect" bash slurm/submit_all.sh                  # (re)submit the final collect
#   DRY_RUN=1 bash slurm/submit_all.sh                         # print sbatch commands only
#
# Resubmitting: for each method x scenario it submits only the array tasks
# that still have missing replicates, and it refuses a cell whose earlier jobs
# or pilot (oalr_pilot_<method>_<scenario>) are still queued or running, or
# when squeue fails (FORCE=1 overrides, with a warning). Use STAGES="methods
# collect" to resubmit: the default STAGES would rerun the smoke test and the
# data stage (which re-gates the data).
# A task whose missing replicates all failed DETERMINISTICALLY before (each has
# a rep_NNNN.error.rds that R/worker.R's is_known_failure() accepts) is not
# resubmitted: it would skip them and exit 1 at once. OALR_RETRY_FAILED=1, or
# slurm/retry_reps.sh, retries them.
# Recovery submissions must not overlap: one per cell, only after squeue shows
# none of that cell's jobs; never two submit_all.sh at once; FORCE=1 only when
# the queued jobs cannot reach the same replicates. A task skips replicates
# claimed by a live task, but the claim takeover can race, so overlapping tasks
# can compute the same replicate and the later copy overwrites its saved file
# (runtime and resume fields included). To rerun chosen replicates (failed rows,
# recorded errors) after fixing the environment: bash slurm/retry_reps.sh.
#
# Dependencies and e-mail. smoke -> data -> methods use afterok with
# --kill-on-invalid-dep=yes: a failed stage cancels the later ones. The final
# collect (oalr_collect, END,FAIL) sends the one "done" e-mail. It depends with
# afterany, not afterok (deliberate: method tasks exit 1 on any
# failed replicate, so afterok would strand it; its exit code says whether the
# campaign is complete), on every job this call submits and every live job of
# the campaign (oalr_<method>_<scenario>, oalr_pilot_*, oalr_data; any
# scenario), plus singleton. An older PENDING oalr_collect is cancelled first.
# No collect is submitted when squeue fails, or when no method job was submitted
# and none is live (it would run at once; FORCE=1 submits it anyway). Without
# the collect stage, a final smoke or data stage carries the END,FAIL e-mail,
# and a queued oalr_collect (it does not wait for this call's jobs) is named.
# DRY_RUN=1 runs no squeue: it prints the collect a real run would submit.
# Every call first checks that the R packages match setup_record.txt
# (scripts/check_setup.R, as the jobs will load them) and refuses (exit 1)
# otherwise; DRY_RUN=1 and STAGES=collect alone (collect loads none of them)
# only warn. It exports the record's md5 as OALR_SETUP_MD5: a job refuses to
# start if setup_record.txt has changed by then (slurm/env.sh). With the methods
# stage it also refuses (exit 1) unless results/EQUIVALENCE_PASSED records the
# current record's md5 (FORCE=1 or DRY_RUN=1: a warning).
# Exit status: 0 done; 1 bad settings, the setup or equivalence check failed, or an sbatch
# error (what this call had already queued is printed); 2 a cell or the collect
# was refused (live jobs, squeue failure or no data gate), everything else
# submitted.
# =============================================================================
set -euo pipefail
# Note: empty arrays are expanded as ${a[@]+"${a[@]}"} so this also works under
# set -u on bash < 4.4 (e.g. bash 4.2), where "${a[@]}" of an empty array errors.
cd "$(dirname "$0")/.."
source slurm/config.sh
STAGES="${STAGES:-smoke data methods collect}"
DRY_RUN="${DRY_RUN:-}"
FORCE="${FORCE:-}"
mkdir -p results/logs/slurm

if [ -n "${OALR_NSIM:-}${OALR_SIZE:-}${OALR_NBOOT:-}${OALR_RESULTS_DIR:-}${OALR_DATA_DIR:-}${OALR_DGP_DIR:-}" ]; then
  echo "Unset the OALR_* smoke-test variables before submitting production jobs." >&2; exit 1
fi
for s in $SCENARIOS; do
  case "$s" in higher|lowerExp|lowerOut|nonnull) ;; *) echo "unknown scenario '$s'" >&2; exit 1;; esac
done
for m in $METHODS; do
  case "$m" in crude|lasso|cclasso|oal|glider|hal) ;; *) echo "unknown method '$m'" >&2; exit 1;; esac
done
for st in $STAGES; do
  case "$st" in smoke|data|methods|collect) ;; *) echo "unknown stage '$st'" >&2; exit 1;; esac
done
has() { [[ " $STAGES " == *" $1 "* ]]; }
# Run switches that reach every job: sbatch exports this shell's environment.
for v in OALR_RETRY_FAILED OALR_COMMON OALR_ALLOW_MISSING OALR_RLIB; do
  if [ -n "${!v:-}" ]; then
    echo "WARNING: $v=${!v} is set in this shell; sbatch passes it into every job (unset it unless intended)." >&2
  fi
done
if [ -n "${OALR_RETRY_FAILED:-}" ] && has smoke; then
  echo "WARNING: the smoke test fails with OALR_RETRY_FAILED set (it checks that known failures are skipped)." >&2
fi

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
  if [ "$(echo $STAGES)" = collect ]; then   # collect loads none of the recorded packages
    echo "WARNING: STAGES=collect: submitting it anyway (collect loads none of the recorded packages; its job warns too)." >&2
  else
    [ -n "$DRY_RUN" ] || { echo "refused: nothing submitted." >&2; exit 1; }
    echo "WARNING: DRY_RUN: continuing; a real run refuses here." >&2
  fi
else
  # every job refuses to start if setup_record.txt changes before it does (slurm/env.sh)
  OALR_SETUP_MD5=$(md5sum < setup_record.txt | cut -c1-32); export OALR_SETUP_MD5
  echo "setup check passed: R packages match setup_record.txt (md5 $OALR_SETUP_MD5)"
fi
# The method stage needs the equivalence test passed under this setup record, as
# the pilots do (submit_pilot.sh also checks its code_md5s): else the full run
# could add replicates from another package set to the piloted cells.
if has methods; then
  eq_setup=$(sed -n 's/^setup_md5=//p' results/EQUIVALENCE_PASSED 2>/dev/null | head -n 1 | tr -d '\r') || eq_setup=""
  eq_problem=""
  if [ ! -f results/EQUIVALENCE_PASSED ]; then
    eq_problem="results/EQUIVALENCE_PASSED is missing (the equivalence job, README.md step 3, has not passed)"
  elif [ -z "${OALR_SETUP_MD5:-}" ] || [ "$eq_setup" != "$OALR_SETUP_MD5" ]; then
    eq_problem="the equivalence test passed under setup record ${eq_setup:-?}, not the current ${OALR_SETUP_MD5:-?} (setup was run again after it)"
  fi
  if [ -n "$eq_problem" ]; then
    if [ -z "$FORCE" ] && [ -z "$DRY_RUN" ]; then
      echo "refused: $eq_problem; rerun it (bash slurm/submit_equivalence.sh) before any method job. FORCE=1 overrides." >&2
      exit 1
    fi
    echo "WARNING: ${FORCE:+FORCE=1 }${DRY_RUN:+DRY_RUN }continuing although $eq_problem" >&2
  fi
fi

# The number of replicates comes from config/config.R (one source of truth).
NSIM=$(Rscript -e 'source("config/config.R"); cat(oalr_config()$n_sim)' 2>/dev/null) || true
[[ "${NSIM:-}" =~ ^[0-9]+$ ]] || { echo "could not read n_sim from config/config.R (load R: source slurm/config.sh && source slurm/env.sh)" >&2; exit 1; }

# memory as MB (accepts 64G, 64000M or a bare number of MB)
mem_mb() {
  case "$1" in
    *[Gg]) echo $(( ${1%[Gg]} * 1024 ));;
    *[Mm]) echo "${1%[Mm]}";;
    *[!0-9]*|"") echo "bad";;
    *) echo "$1";;
  esac
}
# validate every profile before submitting anything
for s in $SCENARIOS; do for m in $METHODS; do
  read -r cpus mem time chunk <<< "$(profile_of "$m" "$s")"
  [[ "${cpus:-}" =~ ^[0-9]+$ && "${chunk:-}" =~ ^[1-9][0-9]*$ && -n "${time:-}" && "$(mem_mb "${mem:-}")" != "bad" ]] \
    || { echo "bad resource profile for $m/$s: '${cpus:-} ${mem:-} ${time:-} ${chunk:-}'" >&2; exit 1; }
done; done

common=(--account="$ACCOUNT")
if [ -n "$MAIL_USER" ]; then common+=(--mail-user="$MAIL_USER" --mail-type="$MAIL_TYPE"); fi
# Without the collect stage, the last single-job stage sends the "done" e-mail
# (arrays mail on FAIL only).
smoke_mail=(); data_mail=()
if [ -n "$MAIL_USER" ] && ! has collect && ! has methods; then
  if has data; then data_mail=(--mail-type="$MAIL_TYPE_FINAL"); else smoke_mail=(--mail-type="$MAIL_TYPE_FINAL"); fi
fi
submit() {   # prints the job id
  if [ -n "$DRY_RUN" ]; then echo "sbatch --parsable $*" >&2; echo "DRYRUN$RANDOM"; return 0; fi
  local out
  out=$(sbatch --parsable "$@") || return 1
  echo "${out%%;*}"   # --parsable prints id[;cluster]
}
queued=()   # every job id this call submitted
stop_on_sbatch_error() {   # stop_on_sbatch_error <what> <stage>: an sbatch failed part-way
  echo "ERROR: sbatch failed for $1; nothing after it was submitted." >&2
  if [ ${#queued[@]} -gt 0 ]; then echo "Already queued by this call: ${queued[*]}" >&2; fi
  case "$2" in
    methods) echo "Once the cause is fixed, rerun with STAGES=\"methods collect\" and the same METHODS and SCENARIOS:" \
                  "it skips the cells already queued (resubmit a cell queued only in part once its jobs have" \
                  "left squeue) and its collect waits for every live job of the campaign." >&2;;
    collect) echo "Once the cause is fixed: STAGES=collect bash slurm/submit_all.sh" >&2;;
    *) echo "Once the cause is fixed, scancel the jobs above (if any) and rerun this command." >&2;;
  esac
  exit 1
}
in_queue() {  # any job with this name still pending or running? (fails closed if squeue errors)
  [ -n "$DRY_RUN" ] && return 1
  command -v squeue >/dev/null 2>&1 || return 1   # no Slurm here (local test)
  local out
  out=$(squeue -h -u "${USER:-$(id -un)}" -n "$1" -o %i 2>/dev/null) || {
    echo "squeue failed: treating $1 as queued (FORCE=1 overrides)" >&2; return 0; }
  [ -n "$out" ]
}
# known_failures <method> <scenario> <rep>...: prints those of the reps that
# run_method.R would skip as known deterministic failures (R/worker.R's
# is_known_failure, called as run_method.R calls it); fails if R did not finish.
known_failures() {
  local out
  out=$(Rscript -e 'source("R/setup.R"); a <- commandArgs(TRUE); m <- a[1]; s <- a[2]; cmd5 <- code_md5(CFG, m); for (r in as.integer(a[-(1:2)])) if (is_known_failure(file.path(raw_dir(CFG, m, s), paste0(rep_tag(r), ".error.rds")), cmd5, file_md5(data_file(CFG, s, r)), file_md5(truth_file(CFG, s, r)))) cat("known ", r, "\n", sep = ""); cat("checked\n")' "$@" 2>/dev/null) || return 1
  [[ "$out" == *checked* ]] || return 1
  printf '%s\n' "$out" | sed -n 's/^known \([0-9][0-9]*\)$/\1/p' | tr '\n' ' '
}
scen_csv=$(echo $SCENARIOS | tr ' ' ',')
dep=()
refused=""

if has smoke; then
  jid=$(submit "${common[@]}" ${smoke_mail[@]+"${smoke_mail[@]}"} --job-name=oalr_smoke --cpus-per-task=4 --mem=16G \
        --time=03:00:00 slurm/job_smoke.sbatch) || stop_on_sbatch_error "the smoke test" smoke
  queued+=("$jid")
  echo "smoke test        job $jid"
  dep=(--dependency=afterok:$jid --kill-on-invalid-dep=yes)
fi

if has data; then
  jid=$(submit "${common[@]}" ${data_mail[@]+"${data_mail[@]}"} ${dep[@]+"${dep[@]}"} --job-name=oalr_data \
        --cpus-per-task=2 --mem=16G --time=03:00:00 slurm/job_dgp.sbatch "$scen_csv") || stop_on_sbatch_error "the data stage" data
  queued+=("$jid")
  echo "data + gate       job $jid   (scenarios: $SCENARIOS)"
  dep=(--dependency=afterok:$jid --kill-on-invalid-dep=yes)
fi

method_jobs=()
if has methods; then
  for s in $SCENARIOS; do
    if ! has data && [ ! -f "data/dgp/GATE_PASSED_${s}" ]; then
      echo "skip $s: the data gate has not passed (run the data stage first)" >&2; refused=1; continue
    fi
    for m in $METHODS; do
      name="oalr_${m}_${s}"
      live=""   # the cell's own jobs, or its pilot (both cover replicates 1-2)
      for q in "$name" "oalr_pilot_${m}_${s}"; do
        if in_queue "$q"; then live="${live:+$live, }$q"; fi
      done
      if [ -n "$live" ]; then
        if [ -z "$FORCE" ]; then
          echo "skip $m $s: jobs named $live are still queued or running (FORCE=1 to override)"; refused=1; continue
        fi
        echo "WARNING: FORCE=1: jobs named $live are queued or running; submitting $m $s anyway" \
             "(overlapping tasks can duplicate work and overwrite saved replicates)" >&2
      fi
      read -r cpus mem time chunk <<< "$(profile_of "$m" "$s")"
      memfull=$(mem_mb "$mem")
      ntask=$(( (NSIM + chunk - 1) / chunk ))
      # For each task, count the replicates still missing; a task is sized to
      # what it has left to run (fewer CPUs and memory when only a few remain).
      # Note the tasks whose missing replicates all have an .error.rds.
      tmiss=(); terr=(); errs=""
      for (( t = 1; t <= ntask; t++ )); do
        a=$(( (t - 1) * chunk + 1 )); b=$(( t * chunk < NSIM ? t * chunk : NSIM ))
        miss=0; e=""; all_err=1
        for (( r = a; r <= b; r++ )); do
          printf -v f 'results/raw/%s/%s/rep_%04d' "$m" "$s" "$r"   # no subshell: fast
          [ -f "$f.rds" ] && continue
          miss=$(( miss + 1 ))
          if [ -f "$f.error.rds" ]; then e="$e $r"; else all_err=0; fi
        done
        [ "$miss" -eq 0 ] && continue
        tmiss[$t]=$miss
        if [ "$all_err" = 1 ]; then terr[$t]="$e"; errs="$errs$e"; fi
      done
      known=" "
      if [ -n "$errs" ] && [ -z "${OALR_RETRY_FAILED:-}" ]; then
        if k=$(known_failures "$m" "$s" $errs); then known=" $k "; else
          echo "note: could not check the recorded failures of $m $s in R; submitting their tasks anyway" >&2
        fi
      fi
      declare -A by_cpus=()
      n_need=0; t_known=""
      for (( t = 1; t <= ntask; t++ )); do
        [ -n "${tmiss[$t]:-}" ] || continue
        if [ -n "${terr[$t]:-}" ]; then   # skip the task if every missing replicate is a known failure
          all_known=1
          for r in ${terr[$t]}; do [[ "$known" == *" $r "* ]] || { all_known=0; break; }; done
          if [ "$all_known" = 1 ]; then t_known="${t_known:+$t_known,}$t"; continue; fi
        fi
        n_need=$(( n_need + 1 ))
        miss=${tmiss[$t]}
        tc=$(( miss + 1 < cpus ? miss + 1 : cpus ))
        by_cpus[$tc]="${by_cpus[$tc]:-}${by_cpus[$tc]:+,}$t"
      done
      if [ -n "$t_known" ]; then
        echo "$m $s: not resubmitting task(s) $t_known: their missing replicates failed before with this code" \
             "and data (deterministic; OALR_RETRY_FAILED=1 or slurm/retry_reps.sh retries them)"
      fi
      if [ "$n_need" -eq 0 ]; then
        [ -n "$t_known" ] || echo "$m $s: complete, nothing to submit"
        unset by_cpus; continue
      fi
      part=""
      for tc in "${!by_cpus[@]}"; do
        arr="${by_cpus[$tc]}"
        tmem=$(( (memfull * tc + cpus - 1) / cpus + (tc < cpus ? 2048 : 0) ))
        jid=$(submit "${common[@]}" ${dep[@]+"${dep[@]}"} --job-name="$name" --array="$arr" \
              --cpus-per-task="$tc" --mem="${tmem}M" --time="$time" \
              slurm/job_method.sbatch "$m" "$s" "$chunk") \
          || stop_on_sbatch_error "$m $s (tasks $arr)${part:+; tasks $part of that cell are queued}" methods
        printf "%-8s %-9s job %s  (tasks %s: %s CPUs, %sM, %s)\n" "$m" "$s" "$jid" "$arr" "$tc" "$tmem" "$time"
        part="${part:+$part,}$arr"
        queued+=("$jid"); method_jobs+=("$jid")
      done
      unset by_cpus
    done
  done
fi

if has collect; then
  # Wait for every live job of the campaign, not only this call's: any
  # oalr_<method>_<scenario>, oalr_pilot_* or oalr_data job (fails closed).
  live_ids=""; live_work=""; live_ok=1
  if [ -z "$DRY_RUN" ] && command -v squeue >/dev/null 2>&1; then
    names="oalr_data"
    for s in higher lowerExp lowerOut nonnull; do for m in crude lasso cclasso oal glider hal; do
      names="$names,oalr_${m}_${s},oalr_pilot_${m}_${s}"
    done; done
    if out=$(squeue -h -u "${USER:-$(id -un)}" -n "$names" -o "%F %j" 2>/dev/null); then
      while read -r id jn; do
        [ -n "${id:-}" ] || continue
        [[ "$id" =~ ^[0-9]+$ ]] || { live_ok=""; break; }   # %F: an array's base id waits for all its tasks
        [[ " $live_ids " == *" $id "* ]] || live_ids="$live_ids $id"
        [ "${jn:-}" = oalr_data ] || live_work=1
      done <<< "$out"
    else
      live_ok=""
    fi
  fi
  cids=""
  for id in ${queued[@]+"${queued[@]}"} $live_ids; do
    [[ " $cids " == *" $id "* ]] || cids="$cids $id"
  done
  if [ -z "$live_ok" ]; then
    echo "squeue failed: no collect submitted (it must wait for every live job of the campaign)." \
         "Once squeue works: STAGES=collect bash slurm/submit_all.sh" >&2
    refused=1
  elif [ ${#method_jobs[@]} -eq 0 ] && [ -z "$live_work" ] && [ -z "$FORCE" ] && [ -z "$DRY_RUN" ]; then
    echo "no collect submitted: no method job was submitted and none is queued or running, so it would run at" \
         "once and its e-mail would not mean \"done\". FORCE=1 STAGES=collect bash slurm/submit_all.sh submits it."
  else
    if [ -n "$DRY_RUN" ]; then
      echo "DRY_RUN: squeue not checked. A real run adds every live oalr_data, oalr_<method>_<scenario> and" \
           "oalr_pilot_* job to the collect's afterany list, and submits no collect when no method job is" \
           "submitted or live (FORCE=1 overrides)." >&2
    elif [ ${#method_jobs[@]} -eq 0 ] && [ -z "$live_work" ]; then
      echo "WARNING: FORCE=1: submitting the final collect with nothing to wait for; it runs at once." >&2
    fi
    # Only one final collect: cancel an older pending one (without its CANCELLED e-mail).
    if [ -n "$DRY_RUN" ]; then
      echo "scancel -u ${USER:-$(id -un)} -n oalr_collect -t PENDING   (any older pending collect)" >&2
    elif command -v squeue >/dev/null 2>&1; then
      old=$(squeue -h -u "${USER:-$(id -un)}" -n oalr_collect -t PENDING -o %A 2>/dev/null | tr '\n' ' ') || {
        old=""; refused=1
        echo "WARNING: squeue failed listing pending oalr_collect jobs: an older pending collect, if any, was not" \
             "cancelled and may run (and e-mail) before the campaign ends. Once squeue works:" \
             "STAGES=collect bash slurm/submit_all.sh" >&2; }
      if [ -n "${old// /}" ]; then
        for id in $old; do scontrol update JobId="$id" MailType=NONE >/dev/null 2>&1 || true; done
        if scancel -u "${USER:-$(id -un)}" -n oalr_collect -t PENDING; then
          echo "cancelled the older pending collect job(s): $old(replaced by the one below)"
        else
          echo "WARNING: could not cancel the older pending collect job(s): $old(the new one waits for them)" >&2
        fi
      fi
    fi
    final_mail=()
    if [ -n "$MAIL_USER" ]; then final_mail=(--mail-type="$MAIL_TYPE_FINAL"); fi   # overrides FAIL: one "done" e-mail
    cdep="singleton"
    if [ -n "$cids" ]; then cdep="afterany:$(echo $cids | tr ' ' ':'),singleton"; fi
    jid=$(submit "${common[@]}" --dependency="$cdep" ${final_mail[@]+"${final_mail[@]}"} \
          --job-name=oalr_collect --cpus-per-task=2 --mem=32G --time=06:00:00 slurm/job_collect.sbatch) \
      || stop_on_sbatch_error "the collect" collect
    queued+=("$jid")
    echo "collect           job $jid   (waits for $(echo $cids | wc -w | tr -d ' ') job(s) of the campaign; singleton)"
  fi
elif has methods && [ ${#method_jobs[@]} -gt 0 ]; then
  pend=""
  if [ -z "$DRY_RUN" ] && command -v squeue >/dev/null 2>&1; then
    pend=$(squeue -h -u "${USER:-$(id -un)}" -n oalr_collect -o %A 2>/dev/null | tr '\n' ' ') || pend=""
  fi
  if [ -n "${pend// /}" ]; then
    echo "WARNING: oalr_collect job(s) ${pend}do not wait for the jobs just submitted, so a pending one can send" \
         "its \"done\" e-mail early. STAGES=collect bash slurm/submit_all.sh replaces a pending one." >&2
  else
    echo "note: no collect stage, so no \"done\" e-mail (arrays mail on FAIL only); STAGES=collect bash slurm/submit_all.sh adds it"
  fi
fi
echo "Monitor with: bash slurm/status.sh    (and squeue -u \$USER)"
if [ -n "$refused" ]; then exit 2; fi
