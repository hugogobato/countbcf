#!/usr/bin/env Rscript
# Validate that a reused applied-analysis output was produced with the same
# executable source, data, installed sampler, R packages, and MCMC budgets.

root <- normalizePath(Sys.getenv("CBCF_ROOT", "."), mustWork = TRUE)
out <- Sys.getenv("CBCF_OUTDIR", file.path(root, "Applied_Study", "analysis"))
active_library <- Sys.getenv("CBCF_R_LIBRARY", "")
if (nzchar(active_library)) .libPaths(c(active_library, .libPaths()))
suppressMessages(library(countbcf))
source(file.path(root, "Applied_Study", "code", "common.R"))

files <- c(list.files(file.path(root, "R"), "[.]R$", full.names = TRUE),
           list.files(file.path(root, "src"), "[.](cpp|h)$", full.names = TRUE),
           list.files(file.path(root, "Applied_Study", "code"),
                      "[.](R|sh|py)$", full.names = TRUE),
           file.path(root, c("DESCRIPTION", "NAMESPACE", "src/Makevars",
                             "src/Makevars.win", "Applied_Study/lssinc07.csv")))
files <- unique(files[file.exists(files)])
source_data_md5 <- tools::md5sum(files)
names(source_data_md5) <- substring(names(source_data_md5), nchar(root) + 2L)
native <- file.path(find.package("countbcf"), "libs",
                    paste0("countbcf", .Platform$dynlib.ext))
versions <- installed.packages()[, c("Package", "Version"), drop = FALSE]
versions <- versions[order(rownames(versions)), , drop = FALSE]
identity <- list(
  source_data_md5 = source_data_md5,
  R = R.version.string,
  native_md5 = unname(tools::md5sum(native)),
  versions = versions,
  budgets = list(
    main = c(nburn = NBURN_MAIN, nsim = NSIM_MAIN, nthin = NTHIN_MAIN),
    low = c(nburn = NBURN_LOW, nsim = NSIM_LOW, nthin = NTHIN_LOW),
    sensitivity = c(NBURN_SENS, NSIM_SENS),
    profile = c(
      nburn = as.integer(Sys.getenv("CBCF_PROFILE_NBURN", "5000")),
      nsim = as.integer(Sys.getenv("CBCF_PROFILE_NSIM", "1000")),
      thin = as.integer(Sys.getenv("CBCF_PROFILE_THIN", "10")),
      nchains = as.integer(Sys.getenv("CBCF_PROFILE_NCHAINS", "2"))),
    cores = Sys.getenv("CBCF_CORES", "1"),
    worker_mem_gb = Sys.getenv("CBCF_WORKER_MEM_GB", "2.5"),
    OMP_NUM_THREADS = Sys.getenv("OMP_NUM_THREADS", ""),
    OPENBLAS_NUM_THREADS = Sys.getenv("OPENBLAS_NUM_THREADS", ""),
    MKL_NUM_THREADS = Sys.getenv("MKL_NUM_THREADS", "")))

path <- file.path(out, "logs", "pipeline_identity.rds")
dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
if (file.exists(path)) {
  if (!identical(readRDS(path), identity))
    stop("Applied run identity changed; use a fresh output directory")
} else {
  saveRDS(identity, path)
}
