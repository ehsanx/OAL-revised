# =============================================================================
# check_setup.R -- do the R packages still match setup_record.txt?
#   Rscript scripts/check_setup.R            one line when they match; exit 0
#   Rscript scripts/check_setup.R --quiet    nothing when they match; exit 0
# Exit 1 when there is no setup record ("R packages not set up: run bash
# setup_login.sh first"); when a recorded package now has another version,
# R build or library, or R's version or the library order changed, or the record
# no longer meets the package policy (a rebuilt zip) ("R packages changed since
# setup: <list>; do not mix results: README.md, ..."); or when this shell uses
# another library than the record's ("setup_record.txt was written for the
# library X: export OALR_RLIB=X ..."). The differences go to stderr, packages
# that can change an estimate marked, the advice last. Exit 2: bad usage.
# Packages are looked up as the jobs load them: OALR_RLIB (slurm/env.sh sets it
# to R's default user library), then R's own site and base libraries. When
# slurm/env.sh's exports are in effect (OALR_ENV_SH=1, or inside a Slurm job),
# .libPaths() must also be exactly that, so a library added by ~/.Renviron,
# ~/.Rprofile or R's Renviron.site fails too. Only DESCRIPTION files are read;
# no package is loaded. Run from the package root.
#   Rscript --vanilla scripts/check_setup.R --default-lib
# prints "OALR_DEFAULT_LIB=<R's default user library>" for slurm/env.sh.
# Sourced by scripts/00_install_deps.R and scripts/00_check_env.R, it only
# defines the package policy and the record helpers (CS_*, cs_*).
# =============================================================================

CS_RECORD   <- "setup_record.txt"   # package root; written by 00_check_env.R --record
CS_HISTORY  <- "setup_records"      # earlier records, named by the time they were written
CS_SNAPSHOT <- "https://packagemanager.posit.co/cran/2025-11-20"   # OALR_CRAN_SNAPSHOT overrides
CS_LQA_TARBALL <- file.path("pkg", "lqa_1.0-3.tar.gz")
CS_LQA_MD5     <- "cb854362a70b00a36bfd593fb40e85e4"   # the CRAN archive file

# The packages the run uses. "==": exactly this version (setup stops, installing
# nothing, if any other version is installed: it never replaces one another
# project may use; lqa alone is replaced when older); ">=": this version or
# newer (kept if installed; the version given is the one tested).
# source: snapshot (installed from CS_SNAPSHOT when missing or too old), bundled
# (pkg/, lqa is archived on CRAN), R (R's own copy; never installed).
#   tmle 2.1.1: evalATT first appears there; it also changed the target.gwt and
#     min.retain defaults (min.retain decides whether .prescreenW.g draws CV folds).
#   ctmle 0.1.2 (C-TMLE), hal9001 0.4.6 (fit_hal defaults), WeightIt 1.5.1 (PS
#     output changes between releases; 2.x untested), lqa 1.0-3 (OAL): tested only.
#   glmnet: 4.1-10 was tested; a newer copy in the shared library (5.0 in Oct 2026,
#     used by other projects) is kept and frozen by the record, not downgraded.
#   SuperLearner is only attached (tmle, ctmle Depend on it; Q and g1W are always
#     supplied). sandwich (IPTW SE), pROC (auc: end of the C-TMLE lambda grid),
#     future (workers), future.apply (only for R/utils.R's session stamp).
#   boot (GLiDeR's bootstrap) and Matrix: R's own copies, frozen by the record.
CS_POLICY <- utils::read.table(header = TRUE, colClasses = "character", text = "
package       need  version   source
tmle          ==    2.1.1     snapshot
ctmle         ==    0.1.2     snapshot
hal9001       ==    0.4.6     snapshot
lqa           ==    1.0-3     bundled
WeightIt      ==    1.5.1     snapshot
glmnet        >=    4.1-10    snapshot
SuperLearner  >=    2.0-29    snapshot
sandwich      >=    3.1-1     snapshot
pROC          >=    1.19.0.1  snapshot
future        >=    1.68.0    snapshot
future.apply  >=    1.20.0    snapshot
boot          >=    1.3-30    R
Matrix        >=    1.6-2     R
")
# The dependency closure of CS_POLICY (Oct 2026). The record holds
# the closure of the installed copies (Depends, Imports; LinkingTo when
# installed); those of these that are installed outside it are only noted.
CS_RECORD_ALSO <- c(
  "survival", "lattice", "codetools", "KernSmooth", "Rcpp", "RcppEigen", "origami",
  "data.table", "assertthat", "stringr", "stringi", "abind", "foreach", "iterators",
  "shape", "nnls", "gam", "cvAUC", "ROCR", "gplots", "gtools", "caTools", "bitops",
  "cobalt", "chk", "rlang", "cli", "glue", "lifecycle", "vctrs", "magrittr", "crayon",
  "generics", "ggplot2", "gtable", "gridExtra", "scales", "S7", "isoband", "farver",
  "labeling", "R6", "RColorBrewer", "viridisLite", "withr", "zoo", "digest", "globals",
  "listenv", "parallelly")
# Not required, not checked; their presence is noted in the record (caret: two
# extra comparisons in tests/test_equivalence.R; WeightedROC: tmle computes a g AUC).
CS_OPTIONAL <- c("caret", "WeightedROC")
# Packages whose version can change an estimate (README.md, "When another
# project changes a package"); their differences are marked.
CS_ESTIMATE <- c(CS_POLICY$package, "origami", "survival")
CS_ADVICE <- paste("do not mix results: README.md, \"When another project changes a package\"",
                   "(decide first; no oalr_* job queued), then bash setup_login.sh --accept-changes,",
                   "then the equivalence job again")

cs_mm   <- function() paste(R.version$major, strsplit(R.version$minor, ".", fixed = TRUE)[[1]][1], sep = ".")
cs_norm <- function(x) normalizePath(path.expand(x), winslash = "/", mustWork = FALSE)
cs_key  <- function(x) { x <- cs_norm(x); if (.Platform$OS.type == "windows") tolower(x) else x }

# R's own default for R_LIBS_USER (R_HOME/etc/Renviron), independent of the
# environment: ~/R/<platform>-library/<x.y> (Linux), LOCALAPPDATA/R/win-library/<x.y>.
cs_default_lib <- function() {
  if (.Platform$OS.type == "windows")
    return(cs_norm(file.path(Sys.getenv("LOCALAPPDATA"), "R", "win-library", cs_mm())))
  cs_norm(file.path("~", "R", paste0(R.version$platform, "-library"), cs_mm()))
}
cs_lib <- function() { v <- Sys.getenv("OALR_RLIB", ""); cs_norm(if (nzchar(v)) v else cs_default_lib()) }
# what a job sees: that library (once it exists), then R's own site and base libraries
cs_job_libs <- function() {
  l <- c(cs_lib(), .Library.site, .Library)
  l <- cs_norm(l[dir.exists(l)])
  l[!duplicated(cs_key(l))]
}

cs_desc <- function(p, libs, fields) {   # DESCRIPTION fields of the first copy along libs
  path <- find.package(p, lib.loc = libs, quiet = TRUE)
  if (!length(path)) return(NULL)
  d <- read.dcf(file.path(path[1], "DESCRIPTION"), fields = fields)
  c(stats::setNames(as.vector(d[1, ]), colnames(d)), lib = cs_norm(dirname(path[1])))
}
# version, R build ("4.4.0" from Built) and library of each package; NA when missing
cs_state <- function(pkgs, libs) {
  rows <- lapply(pkgs, function(p) {
    d <- cs_desc(p, libs, c("Version", "Built"))
    if (is.null(d)) return(c(p, NA, NA, NA))
    b <- if (is.na(d[["Built"]])) "-" else sub("^R ([^;[:space:]]+).*$", "\\1", d[["Built"]])
    c(p, d[["Version"]], b, d[["lib"]])
  })
  m <- matrix(as.character(unlist(rows)), ncol = 4, byrow = TRUE)   # 0 rows when pkgs is empty
  data.frame(package = m[, 1], version = m[, 2], built = m[, 3], lib = m[, 4], stringsAsFactors = FALSE)
}

cs_parse_reqs <- function(fields) {      # "a (>= 1.2), b" -> data.frame(pkg, op, ver)
  x <- trimws(unlist(strsplit(paste(fields[!is.na(fields)], collapse = ","), ",", fixed = TRUE)))
  m <- regmatches(x, regexec("^([A-Za-z][A-Za-z0-9.]*)\\s*(\\(\\s*([<>=!]+)\\s*([^)[:space:]]+)\\s*\\))?", x))
  m <- m[lengths(m) > 0]
  data.frame(pkg = vapply(m, `[`, "", 2), op = vapply(m, `[`, "", 4), ver = vapply(m, `[`, "", 5),
             stringsAsFactors = FALSE)
}
cs_meets <- function(v, op, req) !nzchar(op) || isTRUE(do.call(op, list(package_version(v), package_version(req))))
cs_need  <- function(p) { i <- match(p, CS_POLICY$package); paste(CS_POLICY$need[i], CS_POLICY$version[i]) }
cs_base_pkgs <- function() rownames(utils::installed.packages(lib.loc = .Library, priority = "base"))

# Depends/Imports closure of pkgs, from the installed copies (base packages left
# out). LinkingTo (build time only, as in 00_install_deps.R) is followed only into
# installed packages: recorded when present, never "missing".
cs_closure <- function(pkgs, libs) {
  base <- c("R", cs_base_pkgs())
  found <- character(0); missing <- character(0); queue <- pkgs; link <- character(0)
  while (length(queue)) {
    p <- queue[1]; queue <- queue[-1]
    if (p %in% c(found, missing, base)) next
    d <- cs_desc(p, libs, c("Depends", "Imports", "LinkingTo"))
    if (is.null(d)) { missing <- c(missing, p); next }
    found <- c(found, p)
    queue <- c(queue, cs_parse_reqs(d[c("Depends", "Imports")])$pkg)
    link <- c(link, cs_parse_reqs(d["LinkingTo"])$pkg)
  }
  link <- setdiff(unique(link), c(found, missing, base))
  link <- link[!is.na(cs_state(link, libs)$version)]
  list(found = c(found, link), missing = missing)
}
# what the record holds: CS_POLICY in its order, then the rest of the closure alphabetically
cs_record_set <- function(closure, libs) {
  rest <- setdiff(unique(closure), CS_POLICY$package)
  c(CS_POLICY$package, rest[order(tolower(rest))])
}

cs_record_lines <- function(state, libs, time, closure = state$package) {
  opt <- cs_state(CS_OPTIONAL, libs)
  noted <- cs_state(setdiff(CS_RECORD_ALSO, closure), libs)
  noted <- noted[!is.na(noted$version), ]
  lqa_md5 <- if (file.exists(CS_LQA_TARBALL)) unname(tools::md5sum(CS_LQA_TARBALL)) else "absent"
  c(sprintf("# OAL setup OK %s; %s; library order: %s", time, R.version.string, paste(libs, collapse = " : ")),
    sprintf("# platform %s; host %s; installs from %s; lqa tarball md5 %s", R.version$platform,
            Sys.info()[["nodename"]], Sys.getenv("OALR_CRAN_SNAPSHOT", CS_SNAPSHOT), lqa_md5),
    sprintf("# optional, not checked: %s", paste(ifelse(is.na(opt$version), paste(opt$package, "absent"),
                                                         paste(opt$package, opt$version)), collapse = "; ")),
    if (nrow(noted)) sprintf("# noted, not checked (installed, not a dependency here): %s",
                             paste(noted$package, noted$version, collapse = "; ")),
    "# Submit scripts and jobs refuse when a package below has another version, build or library (scripts/check_setup.R).",
    sprintf("%-14s %-10s %-7s %s", "package", "version", "built", "loaded from"),
    sprintf("%-14s %-10s %-7s %s", state$package, state$version, state$built, state$lib))
}

cs_read_record <- function(file = CS_RECORD) {   # NULL when absent; error when unreadable
  if (!file.exists(file)) return(NULL)
  x <- readLines(file, warn = FALSE)
  h <- regmatches(x[1], regexec("^# OAL setup OK (\\S+); (R version [^;]+); library order: (.+)$", x[1]))[[1]]
  top <- grep("^package\\s+version\\s+built\\s+loaded from\\s*$", x)
  if (length(h) != 4 || length(top) != 1) stop(file, " is not a setup record (header lines)", call. = FALSE)
  rows <- x[seq_along(x) > top & !grepl("^\\s*(#|$)", x)]
  m <- regmatches(rows, regexec("^(\\S+)\\s+(\\S+)\\s+(\\S+)\\s+(.*\\S)\\s*$", rows))
  if (!length(rows) || any(lengths(m) != 5)) stop(file, " has unreadable package lines", call. = FALSE)
  list(time = h[2], R = h[3], libs = strsplit(h[4], " : ", fixed = TRUE)[[1]],
       table = data.frame(package = vapply(m, `[`, "", 2), version = vapply(m, `[`, "", 3),
                          built = vapply(m, `[`, "", 4), lib = vapply(m, `[`, "", 5), stringsAsFactors = FALSE))
}

# differences between the record and what the jobs would load now
cs_compare <- function(rec, libs = cs_job_libs()) {
  d <- character(0); who <- character(0)
  if (!identical(rec$R, R.version.string)) {
    d <- c(d, sprintf("R: %s at setup, now %s", rec$R, R.version.string)); who <- c(who, "R")
  }
  if (!identical(cs_key(rec$libs), cs_key(libs))) {
    d <- c(d, sprintf("library order: %s at setup, now %s", paste(rec$libs, collapse = " : "),
                      paste(libs, collapse = " : "))); who <- c(who, "library order")
  }
  t <- rec$table; now <- cs_state(t$package, libs)
  for (i in seq_len(nrow(t))) {
    p <- t$package[i]; was <- sprintf("%s in %s", t$version[i], t$lib[i])
    msg <- if (is.na(now$version[i])) sprintf("%s: missing now (was %s)", p, was)
      else if (now$version[i] != t$version[i]) sprintf("%s: %s at setup, now %s (in %s)", p, t$version[i], now$version[i], now$lib[i])
      else if (cs_key(now$lib[i]) != cs_key(t$lib[i])) sprintf("%s %s: in %s at setup, now loads from %s", p, t$version[i], t$lib[i], now$lib[i])
      else if (now$built[i] != t$built[i]) sprintf("%s %s: built under R %s at setup, now R %s (reinstalled)", p, t$version[i], t$built[i], now$built[i])
      else ""
    if (nzchar(msg)) { d <- c(d, msg); who <- c(who, p) }
  }
  list(diffs = d, who = who)
}
cs_mark <- function(d, who) ifelse(who %in% c("R", CS_ESTIMATE), paste0(d, "   [can change estimates]"), d)

# CS_POLICY packages the record lacks or holds at a version the policy does not allow
cs_policy_gaps <- function(rec) {
  i <- match(CS_POLICY$package, rec$table$package)
  ok <- vapply(seq_len(nrow(CS_POLICY)), function(k) !is.na(i[k]) && isTRUE(tryCatch(
    cs_meets(rec$table$version[i[k]], CS_POLICY$need[k], CS_POLICY$version[k]), error = function(e) FALSE)), logical(1))
  p <- CS_POLICY$package[!ok]
  list(who = p, diffs = sprintf("%s: %s in %s, but the package policy needs %s", p,
                                ifelse(is.na(i[!ok]), "absent", rec$table$version[i[!ok]]), CS_RECORD, cs_need(p)))
}

# the record was written for another library than this shell's: the export to use
cs_lib_hint <- function(rec, lib = cs_lib()) {
  if (!is.list(rec) || inherits(rec, "error") || cs_key(rec$libs[1]) == cs_key(lib)) return(NULL)
  sprintf(paste0("%s was written for the library %s, but this shell uses %s: export OALR_RLIB=%s in this ",
                 "shell (as at setup) and try again; to move to %s on purpose, see README.md, \"R packages\""),
          CS_RECORD, rec$libs[1], lib, rec$libs[1], lib)
}

# a library R's startup files add on top of slurm/env.sh's exports (R/setup.R puts OALR_RLIB first)
cs_startup_extra <- function(libs = cs_job_libs()) {
  if (!nzchar(Sys.getenv("OALR_ENV_SH")) && !nzchar(Sys.getenv("SLURM_JOB_ID"))) return(character(0))
  now <- cs_norm(c(libs[1], .libPaths()))
  now <- now[!duplicated(cs_key(now))]
  if (identical(cs_key(now), cs_key(libs))) return(character(0))
  sprintf("R adds a library at startup (check ~/.Renviron, ~/.Rprofile and R's Renviron.site): .libPaths() is %s, expected %s",
          paste(now, collapse = " : "), paste(libs, collapse = " : "))
}

if (sys.nframe() == 0L) local({
  args <- commandArgs(trailingOnly = TRUE)
  if (identical(args, "--default-lib")) { cat("OALR_DEFAULT_LIB=", cs_default_lib(), "\n", sep = ""); quit(status = 0) }
  if (length(setdiff(args, "--quiet"))) {
    message("usage: Rscript scripts/check_setup.R [--quiet]  |  Rscript --vanilla scripts/check_setup.R --default-lib")
    quit(status = 2)
  }
  quiet <- "--quiet" %in% args
  if (!file.exists(file.path("scripts", "check_setup.R"))) {
    message("run scripts/check_setup.R from the package root"); quit(status = 2)
  }
  rec <- tryCatch(cs_read_record(), error = function(e) e)
  if (is.null(rec) || inherits(rec, "error")) {
    if (inherits(rec, "error")) message(conditionMessage(rec))
    message("R packages not set up: run bash setup_login.sh first"); quit(status = 1)
  }
  libs <- cs_job_libs()
  cmp <- cs_compare(rec, libs)
  pol <- cs_policy_gaps(rec)
  extra <- cs_startup_extra(libs)
  hint <- cs_lib_hint(rec)
  d <- c(extra, cs_mark(cmp$diffs, cmp$who), pol$diffs)
  if (length(d)) {
    message(paste0("  ", d, collapse = "\n"))
    who <- unique(c(cmp$who, pol$who))
    if (!is.null(hint)) message(hint)
    else if (length(cmp$who)) message("R packages changed since setup: ", paste(who, collapse = ", "), "; ", CS_ADVICE)
    else if (length(pol$who)) message("the package policy in scripts/check_setup.R changed since setup (a rebuilt zip?): ",
                                      paste(pol$who, collapse = ", "), "; bash setup_login.sh --dry-run shows what setup ",
                                      "would change; ", CS_ADVICE)
    else message("R packages not as at setup: R's startup files add a library (above); remove it there")
    quit(status = 1)
  }
  if (!quiet) cat(sprintf("R packages match %s (%d packages; written %s; md5 %s); library order: %s\n",
                          CS_RECORD, nrow(rec$table), rec$time, unname(tools::md5sum(CS_RECORD)),
                          paste(libs, collapse = " : ")))
})
