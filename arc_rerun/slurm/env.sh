# Sourced by every job script after config.sh, and on a login node by
# setup_login.sh and the submit scripts. Run from the package root. Loads R and
# selects the package library:
#  - OALR_RLIB: R's DEFAULT user library, ~/R/<platform>-library/<x.y> (on
#    Sockeye ~/R/x86_64-pc-linux-gnu-library/4.4), derived from the loaded R
#    (scripts/check_setup.R --default-lib) unless OALR_RLIB is already set.
#    setup_login.sh installs into it; R/setup.R puts it first.
#  - hermetic: R_LIBS and R_LIBS_USER name only that library, so .libPaths() is
#    it plus R's own site and base libraries, whatever R_LIBS was inherited.
#    OALR_ENV_SH=1 tells scripts/check_setup.R these are set.
#  - inside a Slurm job (SLURM_JOB_ID set) it ends the job with exit 1 and a
#    'slurm/env.sh:' line in .err when 'module' is missing, the module load
#    fails, no Rscript follows it, the library cannot be derived or does not
#    exist, scripts/check_setup.R finds that the R packages no longer match
#    setup_record.txt (another project changed one, or R's startup files add a
#    library), or the job was queued under another setup record (OALR_SETUP_MD5,
#    exported by the submit scripts, differs from the md5 of setup_record.txt:
#    setup was run again): no job starts with package versions other than those
#    recorded when it was submitted. The check's line goes into the job log.
#    The collect job sets oalr_setup_warn=1 first: it loads none of the
#    recorded packages, so for it (job name oalr_collect) these two checks
#    only warn.
#  - oalr_after_job <label>, called by the method, pilot, equivalence and
#    empirical jobs after their payload, checks again and, when the packages
#    changed while the job ran, warns in .err and appends a line to
#    results/PACKAGES_CHANGED.txt (bash slurm/status.sh shows it).
#  - elsewhere it never exits the shell: it warns, and returns 1 when the
#    library cannot be derived (no Rscript).
oalr_env_fail() { echo "slurm/env.sh: $*" >&2; exit 1; }
if [ -n "${SLURM_JOB_ID:-}" ]; then
  # a --wrap job runs under /bin/sh and may lack the module function
  if ! command -v module >/dev/null 2>&1 && [ -n "${MODULESHOME:-}" ] && [ -f "$MODULESHOME/init/bash" ]; then
    . "$MODULESHOME/init/bash"
  fi
  command -v module >/dev/null 2>&1 || oalr_env_fail "no 'module' command in this job; cannot load $R_MODULES"
  # shellcheck disable=SC2086
  module load $R_MODULES || oalr_env_fail "'module load $R_MODULES' failed"
  command -v Rscript >/dev/null 2>&1 || oalr_env_fail "no Rscript on PATH after 'module load $R_MODULES'"
elif command -v module >/dev/null 2>&1; then
  # shellcheck disable=SC2086
  module load $R_MODULES || echo "slurm/env.sh: WARNING: 'module load $R_MODULES' failed; Rscript on PATH: $(command -v Rscript || echo none)" >&2
fi
if [ -z "${OALR_RLIB:-}" ]; then
  oalr_dl=""
  if command -v Rscript >/dev/null 2>&1; then
    oalr_dl=$(Rscript --vanilla scripts/check_setup.R --default-lib 2>/dev/null | sed -n 's/^OALR_DEFAULT_LIB=//p' | head -n 1) || oalr_dl=""
  fi
  if [ -n "$oalr_dl" ]; then
    export OALR_RLIB="$oalr_dl"
  elif [ -n "${SLURM_JOB_ID:-}" ]; then
    oalr_env_fail "cannot derive R's default user library (Rscript --vanilla scripts/check_setup.R --default-lib in $PWD)"
  else
    echo "slurm/env.sh: WARNING: cannot derive R's default user library (no Rscript on PATH?); OALR_RLIB, R_LIBS and R_LIBS_USER left unset" >&2
  fi
fi
if [ -n "${OALR_RLIB:-}" ]; then
  export R_LIBS="$OALR_RLIB" R_LIBS_USER="$OALR_RLIB" OALR_ENV_SH=1
fi
# sets oalr_why: "" when the R packages are those of the setup record this job
# was submitted under (versions, builds, libraries; OALR_SETUP_MD5), else why not
oalr_setup_check() {
  oalr_why=""
  oalr_cs=$(Rscript scripts/check_setup.R 2>&1) && oalr_rc=0 || oalr_rc=$?
  if [ "$oalr_rc" != 0 ]; then
    printf '%s\n' "$oalr_cs" >&2
    oalr_why="R packages do not match setup_record.txt (scripts/check_setup.R exit $oalr_rc)"
  elif [ -n "${OALR_SETUP_MD5:-}" ]; then
    oalr_md5=$(md5sum 2>/dev/null < setup_record.txt | cut -c1-32) || oalr_md5=""
    if [ "$oalr_md5" != "$OALR_SETUP_MD5" ]; then
      oalr_why="this job was queued under setup record $OALR_SETUP_MD5, but setup_record.txt is now ${oalr_md5:-unreadable} (setup was run again): decide per README.md, 'When another project changes a package', then resubmit"
    fi
  fi
}
# after a job's payload: did the packages change while it ran? (never fails the job)
oalr_after_job() {
  [ -n "${SLURM_JOB_ID:-}" ] || return 0
  oalr_setup_check
  [ -n "$oalr_why" ] || return 0
  echo "WARNING: R packages changed while this job ran ($1): $oalr_why; results saved after the change may mix package versions" >&2
  mkdir -p results 2>/dev/null || true
  echo "$(date '+%Y-%m-%d %H:%M:%S') job ${SLURM_JOB_ID}${SLURM_ARRAY_TASK_ID:+_$SLURM_ARRAY_TASK_ID} ($1): $oalr_why" \
    2>/dev/null >> results/PACKAGES_CHANGED.txt || true
  return 0
}
oalr_cs=""
if [ -n "${SLURM_JOB_ID:-}" ]; then
  [ -d "$OALR_RLIB" ] || oalr_env_fail "no package library $OALR_RLIB (run bash setup_login.sh on a login node)"
  oalr_setup_check
  if [ -n "$oalr_why" ]; then
    if [ -n "${oalr_setup_warn:-}" ] && [ "${SLURM_JOB_NAME:-}" = oalr_collect ]; then   # job_collect.sbatch only
      echo "slurm/env.sh: WARNING: $oalr_why; collect loads none of the recorded packages and continues" >&2
      oalr_cs="FAILED, a warning only for collect (see .err)"
    else
      oalr_env_fail "$oalr_why; nothing ran"
    fi
  fi
fi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  array ${SLURM_ARRAY_TASK_ID:-none}  cpus ${SLURM_CPUS_PER_TASK:-?}  $(date)"
echo "R: $(command -v Rscript || echo none)"
echo "R_LIBS=${R_LIBS:-}  R_LIBS_USER=${R_LIBS_USER:-}  R_LIBS_SITE=${R_LIBS_SITE:-}"
[ -z "$oalr_cs" ] || echo "setup check: $oalr_cs"
env | grep -E '^OALR_[A-Za-z0-9_]*=.' | sort || true   # OALR_RLIB and any override passed into the job
if [ -z "${OALR_RLIB:-}" ]; then return 1 2>/dev/null || exit 1; fi
