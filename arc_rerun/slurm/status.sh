#!/bin/bash
# Progress of the re-run: finished / failed replicates per method x scenario,
# the setup record and whether the R packages still match it, recent errors
# (including failed checkpoint writes), and your queue.
#   bash slurm/status.sh
# Bootstrap quality (successful draws per replicate): Rscript scripts/check_boot_quality.R
cd "$(dirname "$0")/.."
source slurm/config.sh
if ! command -v Rscript >/dev/null 2>&1 && command -v module >/dev/null 2>&1; then
  # shellcheck disable=SC2086
  module load $R_MODULES >/dev/null 2>&1
fi
NSIM=$(Rscript -e 'source("config/config.R"); cat(oalr_config()$n_sim)' 2>/dev/null)
[[ "$NSIM" =~ ^[0-9]+$ ]] || NSIM=1000
printf "%-8s %-9s %6s %6s %6s %6s %7s\n" method scenario done error warn left locked
for s in higher lowerExp lowerOut nonnull; do
  gated=0; [ -f "data/dgp/GATE_PASSED_$s" ] && gated=1
  for m in crude lasso cclasso oal glider hal; do
    d="results/raw/$m/$s"
    if [ ! -d "$d" ]; then
      [ "$gated" = 1 ] && printf "%-8s %-9s %6d %6d %6d %6d %7s\n" "$m" "$s" 0 0 0 "$NSIM" "-"
      continue
    fi
    done_n=$(find "$d" -maxdepth 1 -name 'rep_*.rds' ! -name '*.error.rds' ! -name '*.warn.rds' | wc -l)
    err_n=$(find "$d" -maxdepth 1 -name 'rep_*.error.rds' | wc -l)
    warn_n=$(find "$d" -maxdepth 1 -name 'rep_*.warn.rds' | wc -l)
    lock_n=$(find "$d" -maxdepth 1 -type d -name 'rep_*.lock' | wc -l)
    printf "%-8s %-9s %6d %6d %6d %6d %7d\n" "$m" "$s" "$done_n" "$err_n" "$warn_n" $(( NSIM - done_n )) "$lock_n"
  done
done
echo
# R packages: setup_record.txt (setup_login.sh) and whether they still match it,
# checked as the jobs load them (slurm/env.sh, in a subshell)
if [ -f setup_record.txt ]; then
  echo "setup record: $(grep -m 1 '^#' setup_record.txt || head -n 1 setup_record.txt)"
else
  echo "setup record: none (no setup_record.txt; run bash setup_login.sh)"
fi
sc_rc=0
sc_out=$( { set +u; source slurm/env.sh >/dev/null || true; } 2>&1
          Rscript scripts/check_setup.R --quiet 2>&1 ) || sc_rc=$?
if [ "$sc_rc" -eq 0 ]; then
  echo "setup check: passed (R packages match setup_record.txt)"
else
  echo "setup check: FAILED (scripts/check_setup.R exit $sc_rc): submit scripts refuse and jobs refuse to start; the last line below says what to do"
  [ -z "$sc_out" ] || printf '%s\n' "$sc_out" | tail -n 30 | sed 's/^/  | /'
fi
if [ -f results/PACKAGES_CHANGED.txt ]; then   # written by jobs (slurm/env.sh, oalr_after_job)
  echo "R packages changed WHILE these jobs ran (their results may mix package versions; README.md, \"R packages\"):"
  tail -n 10 results/PACKAGES_CHANGED.txt | sed 's/^/  | /'
fi
echo "gate passed: $(ls data/dgp/GATE_PASSED_* 2>/dev/null | xargs -n1 basename 2>/dev/null | sed 's/GATE_PASSED_//' | tr '\n' ' ')"
if [ -f results/EQUIVALENCE_PASSED ]; then   # submit_pilot.sh also checks its code_md5s against the current code
  eq_setup=$(sed -n 's/^setup_md5=//p' results/EQUIVALENCE_PASSED | head -n 1 | tr -d '\r')
  rec_md5=$(md5sum 2>/dev/null < setup_record.txt | cut -c1-32)
  if [[ "$eq_setup" =~ ^[0-9a-f]{32}$ ]] && [ "$eq_setup" = "$rec_md5" ]; then
    eq_note="under the current setup record"
  else
    eq_note="NOT under the current setup record (setup_md5=${eq_setup:-missing}): pilots refuse until bash slurm/submit_equivalence.sh passes again"
  fi
  echo "equivalence test passed: $(sed -n 's/^date=//p' results/EQUIVALENCE_PASSED | head -n 1), $eq_note"
else
  echo "equivalence test: not passed yet (no results/EQUIVALENCE_PASSED; bash slurm/submit_equivalence.sh, README.md step 3)"
fi
echo
echo "problem counts per cell (progress logs):"
for f in results/logs/progress_*.log; do
  [ -f "$f" ] || continue
  n_err=$(grep -c -E " ERROR | WORKER-FAILURE " "$f" 2>/dev/null || true)
  n_row=$(grep -c -E "ROW-ERROR|HAL-TMLE ERROR|bootstrap fits failed" "$f" 2>/dev/null || true)
  n_ck=$(grep -c "checkpoint write failed at draw" "$f" 2>/dev/null || true)   # file-system trouble (each failed write)
  if [ "${n_err:-0}" != "0" ] || [ "${n_row:-0}" != "0" ] || [ "${n_ck:-0}" != "0" ]; then
    printf "  %-34s replicate errors %s, row-level problems %s, failed checkpoint writes %s\n" \
      "$(basename "$f" .log)" "${n_err:-0}" "${n_row:-0}" "${n_ck:-0}"
  fi
done
echo "latest problems, newest last (every line starts with its time and method/scenario):"
grep -h -E "ERROR|WORKER-FAILURE|bootstrap fits failed|checkpoint write failed|WARNING result saved|FILE-SYSTEM-STOP" \
  results/logs/progress_*.log 2>/dev/null |
  sort | tail -8 || true
if command -v squeue >/dev/null 2>&1; then
  echo; squeue -u "${USER:-$(id -un)}" -o "%.22i %.28j %.8T %.10M %.10l %.5C %R" 2>/dev/null | head -40
fi
