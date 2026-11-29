# =============================================================================
# 00_check_env.R -- confirm the environment the jobs will see.
#   Rscript scripts/00_check_env.R            check (the smoke job runs this)
#   Rscript scripts/00_check_env.R --record   check, then write setup_record.txt
#                                             (setup_login.sh runs this)
# Run after slurm/config.sh and slurm/env.sh, so the library is R's default user
# library (OALR_RLIB) and nothing else. Checks: R version (4.4.x, the module's,
# on Sockeye); the library exists and .libPaths() is it plus R's own site and
# base libraries; every package the run uses (CS_POLICY in scripts/check_setup.R)
# has an allowed version, loads, and loads from where the jobs will find it;
# their dependencies are installed; anchor and GLiDeR checksums; the code
# sources cleanly; no smoke-test overrides; core count.
# Without --record it also compares the packages with setup_record.txt and fails
# when there is none or they differ. With --record, once every check passes, it
# writes setup_record.txt: R's version, the library order, and the version, R
# build and library of every package the run uses, of their dependencies
# (Depends, Imports, LinkingTo of the installed copies) and of CS_RECORD_ALSO.
# A record the packages still match is kept as it is (the equivalence marker
# stores its md5). Otherwise it prints what would change (packages that can
# change an estimate marked) and, only with OALR_ACCEPT_CHANGES=1 (setup_login.sh
# --accept-changes), moves the old record to setup_records/ and writes a new
# one; without it the record is kept and the exit status is 3. A failed check
# writes nothing. Exit status 1 on any other problem.
# OALR_ALLOW_SYSTEM_LIB=1 (local use only; ignored inside a Slurm job and with
# --record) turns the library checks into info lines.
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(setdiff(args, "--record"))) stop("usage: Rscript scripts/00_check_env.R [--record]", call. = FALSE)
record <- "--record" %in% args
source("R/setup.R")
source(file.path("scripts", "check_setup.R"))
cfg <- CFG
ok <- TRUE
say <- function(pass, ...) { cat(if (pass) "  ok    " else "  FAIL  ", ..., "\n", sep = ""); if (!pass) ok <<- FALSE }
in_job <- nzchar(Sys.getenv("SLURM_JOB_ID"))
allow_sys <- nzchar(Sys.getenv("OALR_ALLOW_SYSTEM_LIB")) && !in_job && !record
if ((in_job || record) && nzchar(Sys.getenv("OALR_ALLOW_SYSTEM_LIB")))
  cat("  info  OALR_ALLOW_SYSTEM_LIB is ignored inside a Slurm job and with --record\n")
say_lib <- function(pass, ...) {
  if (pass || !allow_sys) say(pass, ...) else cat("  info  ", ..., " (OALR_ALLOW_SYSTEM_LIB is set)\n", sep = "")
}

cat("R:", R.version.string, "on", R.version$platform, "\n")
say(getRversion() >= "4.1.0", "R >= 4.1 (tested on 4.5.1; the cluster module is 4.4.0)")
# On Sockeye the jobs run the module's R (R_MODULES in slurm/config.sh).
host <- c(Sys.info()[["nodename"]], Sys.getenv("SLURM_CLUSTER_NAME"),
          if (.Platform$OS.type == "unix") suppressWarnings(tryCatch(
            system("hostname -f", intern = TRUE, ignore.stderr = TRUE), error = function(e) "")))
if (any(grepl("sockeye", host, ignore.case = TRUE)) ||
    (in_job && grepl("^se[0-9]+([.]|$)", host[1]))) {
  say(getRversion() >= "4.4.0" && getRversion() < "4.5.0", "R 4.4.x on Sockeye (module r/4.4.0, slurm/config.sh)")
} else {
  cat("  info  not on Sockeye (host ", host[1], "), so the R 4.4.x check is skipped\n", sep = "")
}

# ---- the library: R's default user library (OALR_RLIB), then R's own ------------------
lib <- cs_lib(); libs <- cs_job_libs()
cat("package library: ", lib, if (cs_key(lib) == cs_key(cs_default_lib())) " (R's default user library)"
    else paste0(" (from OALR_RLIB; R's default user library is ", cs_default_lib(), ")"), "\n", sep = "")
old_private <- cs_norm(file.path("~", "R", "oal_rerun_lib_4.4"))   # the earlier design's library
if (dir.exists(old_private) && cs_key(old_private) != cs_key(lib))
  cat("  info  ", old_private, " (the earlier private library) exists but is not used; R/setup.R would put it ",
      "first only if OALR_RLIB were unset, which slurm/env.sh never leaves it\n", sep = "")
cat(".libPaths():\n", paste0("    ", .libPaths(), "\n"), sep = "")
say_lib(dir.exists(lib), "package library exists", if (!dir.exists(lib)) ": run bash setup_login.sh")
extra <- .libPaths()[!cs_key(.libPaths()) %in% cs_key(libs)]
say_lib(!length(extra), "no library on .libPaths() besides it and R's own",
        if (length(extra)) paste0(": also ", paste(extra, collapse = ", "), " (source slurm/env.sh first; if you did,",
                                  " a ~/.Renviron, ~/.Rprofile or R's Renviron.site adds it)"))
site_out <- .Library.site[!startsWith(cs_key(.Library.site), paste0(cs_key(R.home()), "/"))]
if (length(site_out)) {   # e.g. from R_LIBS_SITE; R's own default lies under R.home()
  cat("  info  site library outside R.home(): ", paste(site_out, collapse = ", "), "; R_LIBS_SITE=",
      Sys.getenv("R_LIBS_SITE"), " (counted as R's own: must be the R module's, not an inherited one)\n", sep = "")
}

# ---- the packages the run uses: allowed version, loads, from where the jobs find it -----
st <- cs_state(CS_POLICY$package, libs)
for (i in seq_len(nrow(CS_POLICY))) {
  p <- CS_POLICY$package[i]; v <- st$version[i]
  allowed <- !is.na(v) && cs_meets(v, CS_POLICY$need[i], CS_POLICY$version[i])
  loads <- allowed && isTRUE(tryCatch({ suppressPackageStartupMessages(loadNamespace(p)); TRUE },
                                      error = function(e) { cat("        ", conditionMessage(e), "\n"); FALSE }))
  say(allowed && loads, sprintf("%-13s %-10s needs %-12s %s%s", p, if (is.na(v)) "MISSING" else v, cs_need(p),
                                if (is.na(st$lib[i])) "" else st$lib[i], if (allowed && !loads) "  -- does not load" else ""))
}
for (i in which(CS_POLICY$source == "R")) {   # R's own copies unless another project installed one
  if (!is.na(st$lib[i]) && !cs_key(st$lib[i]) %in% cs_key(c(.Library, .Library.site)))
    cat("  info  ", st$package[i], " ", st$version[i], " loads from ", st$lib[i],
        ", not R's own library (installed there by another project?); the record freezes it there\n", sep = "")
}
opt <- cs_state(CS_OPTIONAL, libs)
cat("  info  optional, not required: ", paste(ifelse(is.na(opt$version), paste(opt$package, "absent"),
                                                      paste(opt$package, opt$version)), collapse = "; "), "\n", sep = "")

cl <- cs_closure(CS_POLICY$package, libs)
say(!length(cl$missing), length(cl$found), " packages (those the run uses and their dependencies) installed",
    if (length(cl$missing)) paste0("; missing: ", paste(cl$missing, collapse = ", "), " (run bash setup_login.sh)"))
rec_pkgs <- cs_record_set(cl$found, libs)
now <- cs_state(rec_pkgs, libs)
# where this session actually finds them (loaded namespaces first): the jobs' libraries only
act <- vapply(rec_pkgs, function(p) { x <- find.package(p, quiet = TRUE); if (length(x)) cs_norm(dirname(x[1])) else NA_character_ }, "")
moved <- rec_pkgs[!is.na(act) & !is.na(now$lib) & cs_key(act) != cs_key(now$lib)]
say_lib(!length(moved), length(rec_pkgs), " packages load from the package library or R's own",
        if (length(moved)) paste0("; elsewhere: ", paste(sprintf("%s (%s)", moved, act[moved]), collapse = ", ")))

# ---- inputs and code --------------------------------------------------------------------
say(identical(unname(tools::md5sum(cfg$anchor_file)), cfg$anchor_md5), "anchor checksum ", cfg$anchor_md5)
say(identical(md5_text(cfg$glider_source), cfg$glider_md5), "GLiDeR source checksum (line endings ignored) ", cfg$glider_md5)
say(all(sprintf("method_%s", cfg$methods) %in% ls(globalenv())), "all method functions defined")
say(!oalr_is_reduced(), "no smoke-test overrides (OALR_SIZE/NSIM/NBOOT) set in this shell")
cat("  info  cores visible: ", parallel::detectCores(), "; SLURM_CPUS_PER_TASK=",
    Sys.getenv("SLURM_CPUS_PER_TASK", "(not in a job)"), "\n", sep = "")
cat("  info  settings: n =", cfg$replicate_size, "; replicates =", cfg$n_sim, "; bootstrap =", cfg$n_boot,
    "; HAL treatment unpenalized =", cfg$hal_unpenalize_A, "\n")

# ---- the setup record ---------------------------------------------------------------------
old <- tryCatch(cs_read_record(CS_RECORD), error = function(e) e)
if (!record) {
  if (is.null(old) || inherits(old, "error")) {
    say(FALSE, "setup record: ", if (is.null(old)) "none" else conditionMessage(old),
        " (R packages not set up: run bash setup_login.sh first)")
  } else {
    cmp <- cs_compare(old, libs)
    hint <- cs_lib_hint(old)
    say(!length(cmp$diffs), "R packages match ", CS_RECORD, " (", nrow(old$table), " packages, written ", old$time, ")",
        if (length(cmp$diffs)) paste0(": they changed since setup (", paste(cmp$who, collapse = ", "), "); ",
                                      if (is.null(hint)) CS_ADVICE else hint))
    if (length(cmp$diffs)) cat(paste0("        ", cs_mark(cmp$diffs, cmp$who), "\n"), sep = "")
  }
  if (!ok) { cat("\nENVIRONMENT CHECK FAILED\n"); quit(status = 1) }
  cat("\nEnvironment OK.\n")
  quit(status = 0)
}
if (!ok) { cat("\nENVIRONMENT CHECK FAILED: no setup record written\n"); quit(status = 1) }
same <- is.list(old) && !inherits(old, "error") && setequal(old$table$package, rec_pkgs) &&
  !length(cs_compare(old, libs)$diffs)
if (same) {
  cat("\nsetup record unchanged: the packages still match ", CS_RECORD, " (written ", old$time, ")\n", sep = "")
} else {
  if (file.exists(CS_RECORD)) {   # what would change; then keep the earlier record, named by when it was written
    if (is.list(old) && !inherits(old, "error")) {
      cmp <- cs_compare(old, libs)
      add <- setdiff(rec_pkgs, old$table$package); drop <- setdiff(old$table$package, c(rec_pkgs, cmp$who))
      ch <- c(cs_mark(cmp$diffs, cmp$who),
              cs_mark(sprintf("%s %s: newly recorded (now a dependency; in %s)", add, now$version[match(add, now$package)],
                              now$lib[match(add, now$package)]), add),
              cs_mark(sprintf("%s: no longer recorded (no longer a dependency)", drop), drop))
    } else ch <- paste("it cannot be read:", conditionMessage(old))
    cat("\n", CS_RECORD, if (is.list(old) && !inherits(old, "error")) paste0(" (written ", old$time, ")"),
        " would change:\n", paste0("  ", ch, "\n"), sep = "")
    if (!identical(Sys.getenv("OALR_ACCEPT_CHANGES"), "1")) {
      hint <- cs_lib_hint(old)
      cat("\nSETUP RECORD KEPT as it was: the packages differ from it (above), and replacing it needs a decision.\n",
          if (!is.null(hint)) paste0(hint, ".\n") else paste0(CS_ADVICE, ".\n"),
          "Until then submit scripts refuse and jobs refuse to start.\n", sep = "")
      quit(status = 3)
    }
    cat("OALR_ACCEPT_CHANGES=1 (bash setup_login.sh --accept-changes): replacing it\n")
    stamp <- if (is.list(old) && !inherits(old, "error")) gsub("[-:]", "", old$time)
             else format(file.mtime(CS_RECORD), "%Y%m%dT%H%M%SZ", tz = "UTC")
    dir.create(CS_HISTORY, showWarnings = FALSE)
    to <- file.path(CS_HISTORY, sprintf("setup_record_%s.txt", stamp))
    k <- 1L
    while (file.exists(to)) { k <- k + 1L; to <- file.path(CS_HISTORY, sprintf("setup_record_%s_%d.txt", stamp, k)) }
    if (!file.rename(CS_RECORD, to)) stop("cannot move ", CS_RECORD, " to ", to, call. = FALSE)
    cat("\nearlier setup record moved to ", to, "\n", sep = "")
  }
  lines <- cs_record_lines(now, libs, format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"), cl$found)
  tmp <- paste0(CS_RECORD, ".tmp")
  con <- file(tmp, "wb"); writeLines(lines, con); close(con)            # LF on every platform
  if (!identical(readLines(tmp), lines) || !file.rename(tmp, CS_RECORD)) stop("cannot write ", CS_RECORD, call. = FALSE)
  cat("\nsetup record written: ", CS_RECORD, "\n", sep = "")
}
rec <- cs_read_record(CS_RECORD)
if (length(cs_compare(rec, libs)$diffs)) stop(CS_RECORD, " does not read back as written", call. = FALSE)
cat(readLines(CS_RECORD), sep = "\n")
cat("md5 ", unname(tools::md5sum(CS_RECORD)), "  ", CS_RECORD, "\n\nEnvironment OK.\n", sep = "")
