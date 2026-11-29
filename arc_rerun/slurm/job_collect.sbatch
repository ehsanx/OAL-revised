#!/bin/bash
# Gather per-replicate files and compute performance. Safe to run any time.
# Submitted by slurm/submit_all.sh (the final collect) or by the README's weekly
# collect command; never bare (resources come from the sbatch command line).
# Summarize always runs: it writes results/summary/performance.csv only when
# collect reached a final state (0, 4 or 5), otherwise performance_INTERIM.csv
# (scripts/05_summarize.R). The job's exit status:
#   collect's, when it is not final (1 = something left to run, warnings or a
#     collect error; see the header of scripts/04_collect.R);
#   6 when collect is final but this job did not write a final summary
#     (summarize failed or exited 3, or another collect ran at the same time;
#     performance.csv not refreshed by this job; .err says which);
#   otherwise collect's: 0 complete, 4 all replicates present but some rows
#     failed, 5 nothing left to run but some replicates failed deterministically.
# When R cannot be loaded, slurm/env.sh ends the job with exit 1 and a
# 'slurm/env.sh:' line in .err; the 127 below is reached only outside Slurm.
# R packages that differ from setup_record.txt only give a WARNING in .err
# (oalr_setup_warn): collect and summarize load none of them, and collect's
# mixed-version report is what shows such a change in the results.
# So the final e-mail reads COMPLETED only when the campaign is; interim
# collects normally end FAILED 1.
#SBATCH --job-name=oalr_collect
#SBATCH --account=<allocation>
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --output=results/logs/slurm/%x_%j.out
#SBATCH --error=results/logs/slurm/%x_%j.err
set -eo pipefail
cd "$SLURM_SUBMIT_DIR"
source slurm/config.sh
oalr_setup_warn=1
source slurm/env.sh
if ! command -v Rscript >/dev/null 2>&1; then
  echo "collect: no Rscript on PATH after slurm/env.sh (module load $R_MODULES failed?); nothing ran" >&2
  exit 127
fi
t0=$(date +%s)
rc_c=0; Rscript scripts/04_collect.R || rc_c=$?
rc_s=0; Rscript scripts/05_summarize.R || rc_s=$?
case "$rc_c" in
  0) ;;
  1) echo "collect: exit 1 -- something left to run, warnings or a collect error; see results/combined/collect_status.csv" >&2 ;;
  4) echo "collect: exit 4 -- all replicates present, but some rows failed; see done_row_errors in collect_status.csv" >&2 ;;
  5) echo "collect: exit 5 -- nothing left to run, but some replicates failed deterministically; see error_known in collect_status.csv" >&2 ;;
  *) echo "collect: exit $rc_c -- collect crashed or was killed; results/combined may be partly stale" >&2 ;;
esac
if [ "$rc_s" -ne 0 ]; then
  echo "summarize: exit $rc_s -- performance.csv not refreshed (3: written as performance_INTERIM.csv although collect is final; 1: an error, e.g. a pipeline with no usable rows, which OALR_ALLOW_MISSING=1 leaves out; see the .out log)" >&2
fi
case "$rc_c" in
  0|4|5)
    if [ "$rc_s" -ne 0 ]; then
      echo "job: exit 6 -- collect is final (exit $rc_c), but performance.csv was not refreshed" >&2
      exit 6
    fi
    # a final summary must have been written during this job: another collect
    # running at the same time can remove or replace the verdict between collect
    # and summarize (60 s allows for clock skew between node and file system)
    info="${OALR_RESULTS_DIR:-results}/summary/performance_info.txt"
    if ! { [ -f "$info" ] && [ "$(head -n 1 "$info")" = summary=FINAL ] && [ "$(stat -c %Y "$info")" -ge $(( t0 - 60 )) ]; }; then
      echo "job: exit 6 -- collect is final (exit $rc_c), but this job's summary is INTERIM (did another oalr_collect run at the same time?); performance.csv not refreshed: once squeue lists no oalr_collect, FORCE=1 STAGES=collect bash slurm/submit_all.sh" >&2
      exit 6
    fi ;;
esac
exit "$rc_c"
