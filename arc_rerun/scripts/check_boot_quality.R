# =============================================================================
# check_boot_quality.R -- flag bootstrap intervals built from too few draws.
#
#   Rscript scripts/check_boot_quality.R [methods|all] [scenarios|all] [--empirical]
#
# Pre-specified quality rule (see the bootstrap rule in the README): a row with CI.Type
# "percentile-bootstrap" (OAL_IPTW, GLiDeR, HAL_GCOMP; HAL_TMLE and every Wald
# row are exempt) has inadequate inference when
#   N_Successful_Boots < ceiling(0.9 * n_boot),   i.e. fewer than 180 of 200.
# It is a pragmatic rule, not a test: in 2025 every replicate but one lost at
# most 10 of 200 draws, and above a 10% loss the surviving draws may understate
# the spread. A missing N_Successful_Boots counts as flagged. n_boot comes from each
# file's meta, so the pilot and reduced (smoke-test) results are checked against
# their own n_boot; reduced results are marked and are not for the paper.
#
# Reads results/raw/<method>/<scenario>/rep_*.rds (default: every method and
# scenario present) and, with --empirical, results/empirical/<method>.rds.
# Changes nothing in them: point estimates and draws stay as saved, and the
# failed-inference counts are reported separately from them. Writes
#   results/summary/boot_quality.csv   one row per scenario x pipeline checked
# (rewritten on every run, so give every scenario of interest in one call, e.g.
# all lowerOut,lowerExp for the pilots). Run it on the pilot results before the
# full launch (about 20 files: fine on a login node), and again after the final
# collect AS A JOB, since it then reads every OAL, GLiDeR and HAL result file:
#   sbatch --account=<allocation> --job-name=oalr_bootq --nodes=1 --ntasks=1 \
#     --cpus-per-task=1 --mem=8G --time=01:00:00 \
#     --output=results/logs/slurm/%x_%j.out --error=results/logs/slurm/%x_%j.err \
#     --mail-user=<your-email> --mail-type=END,FAIL \
#     --wrap="cd $PWD && source slurm/config.sh && source slurm/env.sh && Rscript scripts/check_boot_quality.R oal,glider,hal all"
# then read its exit status with sacct -j <id> -o JobName,State,ExitCode.
# Exit status: 0 nothing flagged; 5 some row flagged; 1 a result file could not
# be read or checked (takes precedence over 5), there was nothing to check, or
# the arguments were bad (unknown method, scenario or option).
# =============================================================================

source("R/setup.R")
cfg <- CFG
args <- commandArgs(trailingOnly = TRUE)
flags <- args[grepl("^--", args)]
args <- args[!grepl("^--", args)]
bad_flags <- setdiff(flags, "--empirical")
if (length(bad_flags)) stop("unknown option: ", paste(bad_flags, collapse = " "), call. = FALSE)
with_emp <- "--empirical" %in% flags
pick <- function(i, valid, what) {
  if (length(args) < i || args[i] == "all") return(NULL)
  v <- strsplit(args[i], ",")[[1]]
  if (length(setdiff(v, valid))) stop("unknown ", what, ": ", paste(setdiff(v, valid), collapse = ", "), call. = FALSE)
  v
}
sel_m <- pick(1, cfg$methods, "method")
sel_s <- pick(2, cfg$scenario_names, "scenario")
subdirs <- function(d) if (dir.exists(d)) list.dirs(d, full.names = FALSE, recursive = FALSE) else character(0)
ord <- function(v, ref) ref[ref %in% v]   # keep the config order
need_ok <- function(nb) ceiling(round(0.9 * nb, 6))

raw_root <- file.path(cfg$results_dir, "raw")
methods <- if (is.null(sel_m)) ord(subdirs(raw_root), cfg$methods) else sel_m
cells <- list()   # scenario, method, files
for (m in methods) {
  scens <- if (is.null(sel_s)) ord(subdirs(file.path(raw_root, m)), cfg$scenario_names) else sel_s
  if (!length(scens)) log_msg(sprintf("%-8s no results folder", m))
  for (s in scens) {
    f <- sort(list.files(raw_dir(cfg, m, s), pattern = "^rep_[0-9]+[.]rds$", full.names = TRUE))
    if (length(f)) cells[[length(cells) + 1]] <- list(s = s, m = m, files = f)
    else log_msg(sprintf("%-8s %-9s no result files", m, s))
  }
}
if (with_emp) {
  emp <- file.path(cfg$results_dir, "empirical", paste0(if (is.null(sel_m)) cfg$methods else sel_m, ".rds"))
  for (f in emp[file.exists(emp)]) {
    cells[[length(cells) + 1]] <- list(s = "empirical", m = sub("[.]rds$", "", basename(f)), files = f)
  }
}

# one data frame row per percentile-bootstrap row; a character string on a read problem
check_file <- function(f, s, m) {
  x <- tryCatch(readRDS(f), error = function(e) e)
  if (inherits(x, "error")) return(paste("unreadable:", conditionMessage(x)))
  if (!is.list(x) || !is.data.frame(x$rows) || !"CI.Type" %in% names(x$rows)) return("no result rows")
  r <- x$rows[x$rows$CI.Type %in% "percentile-bootstrap", , drop = FALSE]
  if (!nrow(r)) return(NULL)
  nb <- x$meta$n_boot
  if (length(nb) != 1 || is.na(nb) || nb < 1) return("meta$n_boot missing")
  if (!"N_Successful_Boots" %in% names(r)) return("N_Successful_Boots column missing")
  rep_id <- if (s == "empirical") NA_integer_ else as.integer(sub("^rep_([0-9]+)[.]rds$", "\\1", basename(f)))
  data.frame(scenario = s, method = m, pipeline = r$Method, rep = rep_id, n_boot = as.integer(nb),
             n_ok = as.integer(r$N_Successful_Boots),
             n_err = if ("N_Boot_Errors" %in% names(r)) as.integer(r$N_Boot_Errors) else NA_integer_,
             reduced = isTRUE(x$meta$reduced), stringsAsFactors = FALSE)
}

per_rep <- list()
read_err <- data.frame(scenario = character(0), method = character(0), file = character(0), problem = character(0))
for (cl in cells) {
  for (f in cl$files) {
    v <- check_file(f, cl$s, cl$m)
    if (is.character(v)) {
      read_err <- rbind(read_err, data.frame(scenario = cl$s, method = cl$m, file = basename(f), problem = v))
    } else if (!is.null(v)) {
      per_rep[[length(per_rep) + 1]] <- v
    }
  }
}
pr <- bind_rows_fill(per_rep)

tab <- NULL
if (!is.null(pr)) {
  pr$need <- need_ok(pr$n_boot)
  pr$flag <- is.na(pr$n_ok) | pr$n_ok < pr$need
  key <- paste(pr$scenario, pr$method, pr$pipeline, sep = "\t")
  tab <- do.call(rbind, lapply(split(pr, factor(key, levels = unique(key))), function(d) {
    fl <- d[d$flag, , drop = FALSE]
    ok0 <- ifelse(is.na(d$n_ok), 0L, d$n_ok)   # a missing count: no usable draw
    data.frame(scenario = d$scenario[1], method = d$method[1], pipeline = d$pipeline[1],
               n_reps = nrow(d), n_boot = paste(unique(d$n_boot), collapse = "/"),
               min_required = paste(unique(d$need), collapse = "/"),
               n_flagged = nrow(fl),
               min_successful = if (all(is.na(d$n_ok))) NA_integer_ else min(d$n_ok, na.rm = TRUE),
               failed_draws_pct = round(100 * sum(d$n_boot - ok0) / sum(d$n_boot), 3),
               sum_boot_errors = if (all(is.na(d$n_err))) NA_integer_ else sum(d$n_err, na.rm = TRUE),
               reduced = any(d$reduced),
               flagged_ids = paste(if (d$scenario[1] == "empirical") rep("empirical", nrow(fl)) else sort(fl$rep),
                                   collapse = ","),
               stringsAsFactors = FALSE)
  }))
  rownames(tab) <- NULL
}
if (nrow(read_err)) {
  # cells with read problems are listed even when nothing in them could be checked
  rc <- aggregate(file ~ scenario + method, data = read_err, FUN = length)
  names(rc)[3] <- "n_unreadable"
  tab <- if (is.null(tab)) cbind(rc[, 1:2], pipeline = NA_character_, rc[3]) else
    merge(tab, rc, by = c("scenario", "method"), all = TRUE, sort = FALSE)
}
if (!is.null(tab)) {
  if (!"n_unreadable" %in% names(tab)) tab$n_unreadable <- 0L
  tab$n_unreadable[is.na(tab$n_unreadable)] <- 0L
  tab <- tab[order(match(tab$scenario, c(cfg$scenario_names, "empirical")), match(tab$method, cfg$methods),
                   tab$pipeline), , drop = FALSE]
  rownames(tab) <- NULL
}

out_dir <- file.path(cfg$results_dir, "summary")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_csv <- file.path(out_dir, "boot_quality.csv")
cols <- c("scenario", "method", "pipeline", "n_reps", "n_boot", "min_required", "n_flagged", "min_successful",
          "failed_draws_pct", "sum_boot_errors", "reduced", "n_unreadable", "flagged_ids")
if (is.null(tab)) {
  tab <- as.data.frame(setNames(replicate(length(cols), character(0), simplify = FALSE), cols))
} else {
  for (k in setdiff(cols, names(tab))) tab[[k]] <- NA
  tab <- tab[, cols]
}
write.csv(tab, out_csv, row.names = FALSE)

# ---- report -----------------------------------------------------------------------
if (nrow(tab)) {
  show <- tab[, setdiff(cols, "flagged_ids")]
  show$reduced <- ifelse(show$reduced %in% TRUE, "REDUCED", "")
  print(show, row.names = FALSE)
}
if (any(tab$reduced %in% TRUE)) {
  log_msg("REDUCED (smoke-test) settings in the cells marked REDUCED: checked against their own n_boot; not for the paper")
}
fl <- if (is.null(pr)) NULL else pr[pr$flag, , drop = FALSE]
if (length(fl) && nrow(fl)) {
  log_msg("bootstrap-inadequate rows (replicate: successful/n_boot):")
  fk <- paste(fl$scenario, fl$method, fl$pipeline, sep = "\t")
  for (k in unique(fk)) {
    d <- fl[fk == k, , drop = FALSE]
    d <- d[order(d$rep), , drop = FALSE]
    lab <- ifelse(is.na(d$rep), "empirical", as.character(d$rep))
    items <- sprintf("%s: %s/%d", lab, ifelse(is.na(d$n_ok), "NA", d$n_ok), d$n_boot)
    more <- if (length(items) > 50) sprintf(" ... (+%d more; all in boot_quality.csv)", length(items) - 50) else ""
    log_msg(sprintf("  %s/%s %s: %s%s", d$method[1], d$scenario[1], d$pipeline[1],
                    paste(head(items, 50), collapse = ", "), more))
  }
}
if (nrow(read_err)) {
  for (i in seq_len(nrow(read_err))) {
    log_msg(sprintf("READ PROBLEM %s/%s %s: %s", read_err$method[i], read_err$scenario[i], read_err$file[i],
                    read_err$problem[i]))
  }
}
log_msg("wrote ", out_csv)
n_flag <- if (is.null(pr)) 0L else sum(pr$flag)
if (nrow(read_err)) {
  log_msg(nrow(read_err), " result file(s) could not be checked; ", n_flag, " row(s) flagged among the rest")
  quit(status = 1)
}
if (is.null(pr)) { log_msg("nothing to check: no percentile-bootstrap rows in the selected results"); quit(status = 1) }
if (n_flag > 0) {
  log_msg(sprintf("FLAGGED: %d of %d percentile-bootstrap row(s) have fewer than ceiling(0.9 * n_boot) successful draws",
                  n_flag, nrow(pr)))
  quit(status = 5)
}
log_msg(sprintf("OK: all %d percentile-bootstrap row(s) have at least ceiling(0.9 * n_boot) successful draws", nrow(pr)))
