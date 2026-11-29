#!/bin/bash
# =============================================================================
# setup_login.sh -- ONE-TIME setup on a Sockeye LOGIN node (login nodes have
# internet; compute nodes do not). From the unpacked folder:
#   bash setup_login.sh --dry-run          check the files; list what is kept and
#                                          what would be installed; install nothing
#   bash setup_login.sh                    install; ends with "setup done"
#   bash setup_login.sh --accept-changes   the same, allowed to change an existing
#                                          setup_record.txt (decide first: README.md,
#                                          "When another project changes a package")
#  0. checks every shipped file against MD5SUMS.txt (skipped, with a note, in a
#     git checkout, which has none). slurm/config.sh is meant to be edited: a
#     change there is reported as "edited"; any other difference stops setup.
#     Prints the build (BUILD-INFO.txt: commit and time).
#  1. loads R (slurm/config.sh, slurm/env.sh) and uses R's DEFAULT user library,
#     ~/R/x86_64-pc-linux-gnu-library/4.4, shared with other projects. An
#     OALR_RLIB set in this shell overrides it (and then reaches every job), but
#     the real run refuses it unless OALR_RLIB_OK=1 confirms it.
#  2. scripts/00_install_deps.R installs into it only what is missing or too old,
#     from the 2025-11-20 snapshot (lqa from pkg/, md5-checked), at low priority
#     with OALR_NCPUS (default 2) compiles at once. Anything recent enough is
#     kept; nothing is downgraded or replaced (an exact package at any other
#     version stops it); upgrades are listed apart. Minutes if the packages are
#     there; roughly 15-40 min if many must be compiled.
#  3. scripts/00_check_env.R --record loads every package in a fresh R the way
#     the jobs will and writes setup_record.txt: the version, R build and
#     library of each package the run uses and of their dependencies. Submit
#     scripts and jobs refuse when the packages differ from it
#     (scripts/check_setup.R), and a job queued under another record refuses to
#     start, so another project's upgrade can never mix versions within the run.
# An existing record is kept when the packages still match it. Changing it (an
# install that changes a recorded package, or packages that differ from it)
# needs --accept-changes: without it setup lists the differences and stops
# before installing or writing anything; with it, setup first refuses while
# squeue lists any oalr_* job (or squeue fails), then moves the old record to
# setup_records/. After a change: the equivalence job again (README.md, step 3).
# Rscript runs here only for the installs and these checks; the rest runs in jobs.
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")"
DRY=""; ACCEPT=""
case "$#:${1:-}" in
  0:) ;;
  1:--dry-run) DRY=1 ;;
  1:--accept-changes) ACCEPT=1 ;;
  *) echo "usage: bash setup_login.sh [--dry-run | --accept-changes]" >&2; exit 2 ;;
esac
if [ -n "${SLURM_JOB_ID:-}" ]; then
  echo "run setup_login.sh on a login node, not inside a Slurm job (SLURM_JOB_ID=$SLURM_JOB_ID): compute nodes have no internet" >&2
  exit 1
fi

# ---- 0. the files ----------------------------------------------------------------------
EDITABLE="slurm/config.sh"          # may be edited after unpacking (README.md, step 2)
if [ -f MD5SUMS.txt ]; then
  n_all=$(grep -c . MD5SUMS.txt || true)
  res=$(LC_ALL=C md5sum -c MD5SUMS.txt 2>/dev/null) || true   # untranslated OK/FAILED
  n_ok=0; edited=""; bad=""
  while IFS= read -r ln; do
    case "$ln" in
      "") ;;
      *": OK") n_ok=$(( n_ok + 1 )) ;;
      *": FAILED")
        f="${ln%: FAILED}"
        case " $EDITABLE " in *" $f "*) edited="$edited $f" ;; *) bad="$bad $f" ;; esac ;;
      *) bad="$bad ${ln%%: *}" ;;     # e.g. "FAILED open or read": missing
    esac
  done <<< "$res"
  n_ed=$(echo $edited | wc -w)
  if [ -n "$bad" ] || [ $(( n_ok + n_ed )) -ne "$n_all" ]; then
    echo "package files differ from MD5SUMS.txt (damaged or partial upload?):${bad:- some lines of MD5SUMS.txt could not be checked}" >&2
    echo "upload the zip again and unzip it -- stop" >&2
    exit 1
  fi
  echo "package verified: $n_ok files match MD5SUMS.txt${edited:+; edited (allowed):$edited}"
  [ ! -f BUILD-INFO.txt ] || echo "build: $(tr '\n' ' ' < BUILD-INFO.txt)"
else
  echo "MD5SUMS.txt not found (a git checkout?): file check skipped"
fi

# ---- 1. R and the library ----------------------------------------------------------------
[ -z "${OALR_RLIB:-}" ] || echo "note: OALR_RLIB=$OALR_RLIB is set in this shell: packages go there, not into R's default user library (a real run refuses it unless OALR_RLIB_OK=1)"
# shellcheck source=slurm/config.sh
source slurm/config.sh
set +u                                   # module scripts may not be set -u safe
env_rc=0; source slurm/env.sh >/dev/null || env_rc=$?
set -u
if [ "$env_rc" -ne 0 ] || [ -z "${OALR_RLIB:-}" ] || ! command -v Rscript >/dev/null 2>&1; then
  echo "cannot load R ('module load $R_MODULES' and slurm/env.sh; see the warning above) -- stop" >&2
  exit 1
fi
echo "R: $(command -v Rscript) ($R_MODULES)"

# ---- 2. packages; 3. the setup record ----------------------------------------------------
if [ -n "$DRY" ]; then
  unset OALR_ACCEPT_CHANGES
  Rscript scripts/00_install_deps.R --dry-run
  if [ -f setup_record.txt ]; then
    echo "existing setup record: $(head -n 1 setup_record.txt)"
    Rscript scripts/check_setup.R || echo "(the line above says what to do; a real run changes setup_record.txt only with --accept-changes)"
  fi
  echo "dry run: nothing installed, setup_record.txt not written. To install:  bash setup_login.sh"
  exit 0
fi
if [ -n "$ACCEPT" ]; then
  # a new record must not reach jobs queued under the old one: none may be queued or running
  if command -v squeue >/dev/null 2>&1; then
    q=$(squeue -h -u "${USER:-$(id -un)}" -o %j 2>/dev/null) || {
      echo "squeue failed, so queued oalr_* jobs cannot be ruled out; setup_record.txt not changed -- try again shortly" >&2; exit 1; }
    live=$(printf '%s\n' "$q" | grep '^oalr_' | sort | uniq -c | awk '{printf " %s (%s)", $2, $1}') || true
    if [ -n "$live" ]; then
      echo "oalr_* jobs are queued or running:$live" >&2
      echo "--accept-changes would change the packages under them -- stop. Wait until squeue lists none (or scancel them)," >&2
      echo "following README.md, \"When another project changes a package\"; nothing was installed or written." >&2
      exit 1
    fi
    echo "queue: no oalr_* job queued or running"
  else
    echo "note: no squeue on this node, so the queue was not checked (no oalr_* job may be queued or running)"
  fi
  export OALR_ACCEPT_CHANGES=1
else
  unset OALR_ACCEPT_CHANGES
fi
nice -n 19 Rscript scripts/00_install_deps.R || { echo "package installation stopped (see above) -- stop" >&2; exit 1; }
rec_rc=0; Rscript scripts/00_check_env.R --record || rec_rc=$?
case "$rec_rc" in
  0) ;;
  3) echo "setup_record.txt kept as it was: the packages differ from it (above) -- stop. Decide first (README.md," \
          "\"When another project changes a package\"), then: bash setup_login.sh --accept-changes" >&2; exit 1 ;;
  *) echo "the environment check failed (see above); setup_record.txt not written -- stop" >&2; exit 1 ;;
esac
echo "setup done. Next:  STAGES=\"smoke data\" bash slurm/submit_all.sh    (README.md, steps 2 and 3)"
