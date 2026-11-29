# =============================================================================
# setup.R -- sourced first by every script. Run scripts from the project root
# (the folder that contains R/, config/, scripts/ and slurm/).
# =============================================================================

if (!file.exists(file.path("config", "config.R")) || !file.exists(file.path("R", "setup.R"))) {
  stop("Run this script from the project root (the folder containing R/ and config/).",
       call. = FALSE)
}

# The pinned package library installed by scripts/00_install_deps.R. Default:
# ~/R/oal_rerun_lib_4.4 (under /home, so a /scratch purge cannot touch it;
# compute nodes can read /home). OALR_RLIB overrides it; a project-local
# ./Rlib is also honoured if present.
oalr_rlib <- function() {
  v <- Sys.getenv("OALR_RLIB", "")
  if (!nzchar(v)) v <- file.path(path.expand("~"), "R", "oal_rerun_lib_4.4")
  normalizePath(v, winslash = "/", mustWork = FALSE)
}
local({
  for (lib in c(oalr_rlib(), normalizePath(file.path(getwd(), "Rlib"), winslash = "/", mustWork = FALSE))) {
    if (dir.exists(lib)) { .libPaths(c(lib, .libPaths())); break }
  }
})

# One BLAS/OpenMP thread per R process; parallelism comes from R workers.
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")

source(file.path("config", "config.R"))
source(file.path("R", "utils.R"))
source(file.path("R", "data_prep.R"))
source(file.path("R", "dgp.R"))
source(file.path("R", "runner.R"))   # job control only; not part of code_md5
source(file.path("R", "worker.R"))
for (f in sort(list.files(file.path("R", "methods"), pattern = "[.]R$", full.names = TRUE))) source(f)

CFG <- oalr_config(root = normalizePath(getwd(), winslash = "/"))
