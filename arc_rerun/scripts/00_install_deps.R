# =============================================================================
# 00_install_deps.R -- R packages for the re-run (login node: compute nodes have
# no internet). setup_login.sh runs it from the package root after slurm/config.sh
# and slurm/env.sh, then scripts/00_check_env.R --record writes setup_record.txt.
#   Rscript scripts/00_install_deps.R             install what is needed
#   Rscript scripts/00_install_deps.R --dry-run   print the plan; install nothing
# It uses R's DEFAULT user library (OALR_RLIB from slurm/env.sh: on Sockeye
# ~/R/x86_64-pc-linux-gnu-library/4.4; created if missing), the library other
# projects use too, and installs only what is missing or too old there:
#   - a package the run uses (CS_POLICY in scripts/check_setup.R) that is missing,
#     or older than its minimum; tmle, ctmle, hal9001, WeightIt and lqa must be
#     exactly the tested version
#   - a dependency that is missing, or older than a package using it requires
# Everything installed comes from the dated snapshot (2025-11-20;
# OALR_CRAN_SNAPSHOT overrides), never from current CRAN. Anything installed and
# recent enough is kept, and nothing is ever downgraded or replaced under another
# project: an exact package installed at any other version (lqa: a newer one),
# or a requirement only a downgrade could meet, stops setup before anything is
# installed. boot and Matrix are R's own and never installed. A minimum-version
# package kept at a version other than the tested one gets a NOTE (glmnet: see
# README.md). lqa 1.0-3 (archived on CRAN) comes from
# pkg/lqa_1.0-3.tar.gz after an md5 check, only when lqa is missing or older.
# Upgrades of packages already installed are listed apart from new installs:
# other projects that use the library load the new versions too. Installs go
# into that library only, with OALR_NCPUS compiles at once (default 2;
# setup_login.sh runs this under nice). It stops before installing when
#   - OALR_RLIB names another library than R's default user library, unless
#     OALR_RLIB_OK=1 confirms it (a leftover export must not redirect installs);
#   - setup_record.txt exists and an install would change it (anything but
#     reinstalling a recorded version into the recorded library), unless
#     OALR_ACCEPT_CHANGES=1 (bash setup_login.sh --accept-changes).
# A dry run prints the same as NOTE lines instead of stopping.
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(setdiff(args, "--dry-run"))) stop("usage: Rscript scripts/00_install_deps.R [--dry-run]", call. = FALSE)
dry <- "--dry-run" %in% args
if (!file.exists(file.path("scripts", "check_setup.R"))) stop("run from the package root", call. = FALSE)
source(file.path("scripts", "check_setup.R"))
if (getRversion() < "4.1.0") stop("R >= 4.1 is required (WeightIt 1.5.1)", call. = FALSE)
SNAP  <- Sys.getenv("OALR_CRAN_SNAPSHOT", CS_SNAPSHOT)
NCPUS <- suppressWarnings(as.integer(Sys.getenv("OALR_NCPUS", "2")))
if (is.na(NCPUS) || NCPUS < 1L) stop("OALR_NCPUS must be a positive integer", call. = FALSE)

LIB <- cs_lib()
lib_default <- cs_key(LIB) == cs_key(cs_default_lib())
if (!lib_default && !dry && !identical(Sys.getenv("OALR_RLIB_OK"), "1"))
  stop(sprintf(paste0("OALR_RLIB=%s is set in this shell, so the packages would go there, not into R's default ",
                      "user library %s. If you chose that library (README.md, \"R packages\"): OALR_RLIB_OK=1 bash ",
                      "setup_login.sh. Otherwise: unset OALR_RLIB, then bash setup_login.sh. Nothing was installed."),
               LIB, cs_default_lib()), call. = FALSE)
if (!dry) {
  dir.create(LIB, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(LIB) || file.access(LIB, 2) != 0) stop("cannot create or write to ", LIB, call. = FALSE)
}
.libPaths(LIB)              # LIB (once it exists), then R's own site and base libraries: the jobs' view
VIEW <- cs_job_libs()

# --- what is installed (first copy along VIEW) and what the snapshot has -------------------
cache <- new.env()
inst <- function(p) { if (is.null(cache[[p]])) cache[[p]] <- cs_state(p, VIEW); cache[[p]] }
inst_ver <- function(p) inst(p)$version
inst_lib <- function(p) inst(p)$lib
av <- NULL
snap_ver <- function(p) {
  if (is.null(av)) {
    av <<- tryCatch(suppressWarnings(utils::available.packages(repos = SNAP, type = "source")),
                    error = function(e) matrix(character(0), 0, 1))
    if (!nrow(av)) stop("cannot read the package index of ", SNAP, " (no internet? run this on a login node)", call. = FALSE)
  }
  if (!p %in% rownames(av)) stop(p, ": not in the ", SNAP, " snapshot for R ", getRversion(), call. = FALSE)
  unname(av[p, "Version"])
}
newer <- function(a, b) package_version(a) > package_version(b)
stop_downgrade <- function(p, cur, want, what = "downgrades a package")
  stop(sprintf(paste0("%s %s is installed in %s, but the re-run needs %s. Setup never %s ",
                      "in the shared library (another project may use %s), so it stops here; ",
                      "nothing was installed. Decide first (README.md, \"R packages\": for example a private ",
                      "library through OALR_RLIB)."),
               p, cur, inst_lib(p), want, what, cur), call. = FALSE)

# --- plan: walk the requirements of CS_POLICY down through their dependencies -------------
base_pkgs <- cs_base_pkgs()
pol <- CS_POLICY[CS_POLICY$source != "bundled", ]
queue <- data.frame(pkg = pol$package, op = pol$need, ver = pol$version, by = "the run", stringsAsFactors = FALSE)
todo <- character(0); reason <- character(0); expanded <- character(0); seen <- character(0)
deps_of <- function(p) {
  f <- if (p %in% todo) av[p, c("Depends", "Imports", "LinkingTo")]   # to be built: LinkingTo too
       else cs_desc(p, VIEW, c("Depends", "Imports"))[c("Depends", "Imports")]
  d <- cs_parse_reqs(f)
  if (nrow(d)) d$by <- p else d$by <- character(0)
  d
}
while (nrow(queue)) {
  r <- queue[1, ]; queue <- queue[-1, , drop = FALSE]
  key <- paste(r$pkg, r$op, r$ver)
  if (key %in% seen || r$pkg %in% c("R", base_pkgs)) next
  seen <- c(seen, key)
  cur <- if (r$pkg %in% todo) snap_ver(r$pkg) else inst_ver(r$pkg)
  if (is.na(cur) || !cs_meets(cur, r$op, r$ver)) {             # missing or not allowed
    want <- paste(r$op, r$ver)
    if (r$pkg %in% CS_POLICY$package[CS_POLICY$source == "R"])
      stop(sprintf("%s %s (from %s) does not meet %s, needed by %s. Setup never installs %s: it is R's own.",
                   r$pkg, cur, inst_lib(r$pkg), want, r$by, r$pkg), call. = FALSE)
    if (!is.na(cur) && !(r$pkg %in% todo) && r$op %in% c("==", "<", "<=") && newer(cur, r$ver))
      stop_downgrade(r$pkg, cur, want)
    if (!is.na(cur) && !(r$pkg %in% todo) && r$op == "==")       # an older copy of an exact package
      stop_downgrade(r$pkg, cur, want, "replaces an exact-version package")
    sv <- snap_ver(r$pkg)
    if (!cs_meets(sv, r$op, r$ver))
      stop(sprintf("%s %s is needed by %s, but the %s snapshot has %s.",
                   r$pkg, want, r$by, basename(SNAP), sv), call. = FALSE)
    if (!is.na(cur) && newer(cur, sv)) stop_downgrade(r$pkg, cur, paste("the snapshot's", sv))
    if (!r$pkg %in% todo) {
      todo <- c(todo, r$pkg)
      reason[r$pkg] <- if (is.na(cur)) "missing"
        else sprintf("upgrade of %s in %s (%s needs %s)%s", cur, inst_lib(r$pkg), r$by, want,
                     if (cs_key(inst_lib(r$pkg)) != cs_key(LIB)) "; the new copy shadows it" else "")
    }
    expanded <- setdiff(expanded, r$pkg)                       # re-walk with the snapshot's requirements
  }
  if (!r$pkg %in% expanded) { expanded <- c(expanded, r$pkg); queue <- rbind(queue, deps_of(r$pkg)) }
}

# lqa: the bundled CRAN archive file, md5-checked even in a dry run
if (!file.exists(CS_LQA_TARBALL)) stop(CS_LQA_TARBALL, " is missing (the zip ships it)", call. = FALSE)
if (unname(tools::md5sum(CS_LQA_TARBALL)) != CS_LQA_MD5)
  stop(CS_LQA_TARBALL, ": md5 ", unname(tools::md5sum(CS_LQA_TARBALL)), ", expected ", CS_LQA_MD5, call. = FALSE)
lqa_v <- CS_POLICY$version[CS_POLICY$package == "lqa"]
lqa_cur <- inst_ver("lqa")
lqa_ok <- !is.na(lqa_cur) && cs_meets(lqa_cur, "==", lqa_v)
if (!is.na(lqa_cur) && newer(lqa_cur, lqa_v)) stop_downgrade("lqa", lqa_cur, paste("==", lqa_v))

# --- report ----------------------------------------------------------------------------------
new_dir <- if (!dir.exists(LIB)) "(does not exist yet: the install creates it)"
if (lib_default) cat("default R library (installs go here):", LIB, new_dir, "\n") else
  cat("package library (installs go here):", LIB, new_dir, "-- from OALR_RLIB, NOT R's default user library",
      cs_default_lib(), if (dry) "(a real run needs OALR_RLIB_OK=1)", "\n")
cat("library order the jobs use:", paste(unique(c(LIB, VIEW)), collapse = " : "), "\n")
kept <- pol$package[!pol$package %in% todo]
cat(sprintf("already installed and recent enough (%d of the %d the run uses; lqa below):\n", length(kept), nrow(pol)))
for (p in kept) cat(sprintf("  %-13s %-10s needs %-12s %s\n", p, inst_ver(p), cs_need(p), inst_lib(p)))
i_off <- match(kept, CS_POLICY$package)        # minimum-version packages kept at an untested version
off <- kept[CS_POLICY$source[i_off] == "snapshot" & CS_POLICY$need[i_off] == ">=" &
            vapply(kept, inst_ver, "") != CS_POLICY$version[i_off]]
if (length(off)) {
  cat(sprintf("NOTE: kept at a version other than the one tested: %s (README.md, \"R packages\")\n",
              paste(sprintf("%s %s (tested %s)", off, vapply(off, inst_ver, ""),
                            CS_POLICY$version[match(off, CS_POLICY$package)]), collapse = "; ")))
  if ("glmnet" %in% off)
    cat("NOTE: glmnet ", inst_ver("glmnet"), " is not the tested 4.1-10: read README.md, \"R packages\", ",
        "BEFORE the real run. A private library must be chosen now, before setup (export OALR_RLIB=... and ",
        "OALR_RLIB_OK=1), not after.\n", sep = "")
}
fresh <- todo[reason[todo] == "missing"]; upg <- setdiff(todo, fresh)
cat(sprintf("to install from the %s snapshot (%d):\n", basename(SNAP), length(todo)))
for (p in fresh) cat(sprintf("  %-13s %-10s missing\n", p, snap_ver(p)))
if (length(upg)) {
  cat(sprintf("  of these, UPGRADES of a copy already installed (%d); other projects using that library load the new version too:\n", length(upg)))
  for (p in upg) cat(sprintf("  %-13s %-10s %s\n", p, snap_ver(p), reason[[p]]))
}
cat(sprintf("lqa %s, pinned local tarball %s (md5 ok): %s\n", lqa_v, CS_LQA_TARBALL,
            if (lqa_ok) paste("already present in", inst_lib("lqa"))
            else paste0("will be installed into ", LIB, if (!is.na(lqa_cur)) paste0(" (replaces ", lqa_cur, " in ", inst_lib("lqa"), ")"))))

# an existing setup record: an install that changes it needs --accept-changes
# (reinstalling a recorded version into the recorded library does not change it)
rec <- tryCatch(cs_read_record(), error = function(e) e)
plan <- stats::setNames(c(vapply(todo, snap_ver, "", USE.NAMES = FALSE), if (!lqa_ok) lqa_v), c(todo, if (!lqa_ok) "lqa"))
if (!is.null(rec) && length(plan)) {
  as_recorded <- function(p) {
    if (inherits(rec, "error")) return(FALSE)
    i <- match(p, rec$table$package)
    !is.na(i) && identical(rec$table$version[i], plan[[p]]) && cs_key(rec$table$lib[i]) == cs_key(LIB)
  }
  chg <- names(plan)[!vapply(names(plan), as_recorded, logical(1))]
  if (length(chg)) {
    hint <- cs_lib_hint(rec, LIB)
    msg <- sprintf("%s exists%s, and installing %s would change it; %s", CS_RECORD,
                   if (inherits(rec, "error")) " (unreadable)" else paste0(" (written ", rec$time, ")"),
                   paste(chg, collapse = ", "), if (!is.null(hint)) hint else CS_ADVICE)
    if (dry) cat("NOTE: ", msg, "\n", sep = "")
    else if (!identical(Sys.getenv("OALR_ACCEPT_CHANGES"), "1")) stop(msg, ". Nothing was installed.", call. = FALSE)
    else cat("OALR_ACCEPT_CHANGES=1 (bash setup_login.sh --accept-changes): installing although it changes ", CS_RECORD, "\n", sep = "")
  }
}
if (dry) { cat("dry run: nothing installed\n"); quit(save = "no") }

# --- install -----------------------------------------------------------------------------------
if (length(todo)) {
  cat(sprintf("\ninstalling %d package(s) into %s (Ncpus = %d) ...\n", length(todo), LIB, NCPUS))
  utils::install.packages(todo, lib = LIB, repos = SNAP, type = "source", Ncpus = NCPUS)
}
if (!lqa_ok) utils::install.packages(CS_LQA_TARBALL, lib = LIB, repos = NULL, type = "source")
cache <- new.env()                                  # look again
bad <- todo[vapply(todo, function(p) !identical(inst_ver(p), snap_ver(p)) || cs_key(inst_lib(p)) != cs_key(LIB), logical(1))]
if (!lqa_ok && !(identical(inst_ver("lqa"), lqa_v) && cs_key(inst_lib("lqa")) == cs_key(LIB))) bad <- c(bad, "lqa")
if (length(bad))
  stop("not installed as planned (see the messages above): ", paste(bad, collapse = ", "),
       ".", call. = FALSE)

# every package the run uses: allowed version, and its namespace loads
cat("\n")
fail <- character(0)
for (i in seq_len(nrow(CS_POLICY))) {
  p <- CS_POLICY$package[i]; v <- inst_ver(p)
  ok <- !is.na(v) && cs_meets(v, CS_POLICY$need[i], CS_POLICY$version[i])
  loads <- ok && isTRUE(tryCatch({ loadNamespace(p); TRUE }, error = function(e) {
    cat("    load error for ", p, ": ", conditionMessage(e), "\n", sep = ""); FALSE }))
  cat(sprintf("  %-13s %-10s needs %-12s %s\n", p, if (is.na(v)) "MISSING" else v, cs_need(p),
              if (!ok) "NOT ALLOWED" else if (!loads) "DOES NOT LOAD" else "ok"))
  if (!ok || !loads) fail <- c(fail, p)
}
if (length(fail)) stop("problem with: ", paste(fail, collapse = ", "), ".", call. = FALSE)
cat("installs done\n")
