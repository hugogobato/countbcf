#!/usr/bin/env Rscript
# Merge independently executed endpoint/contrast analyses without loading
# all training draw matrices into one R process.
source(file.path(Sys.getenv("CBCF_ROOT", "."), "Applied_Study/code/common.R"))
labels <- as.vector(outer(c("solid", "stomach"), c("low", "medium", "high"), paste, sep = ":"))
dirs <- file.path(OUTDIR, "main_shards", gsub(":", "_", labels))
stopifnot(all(file.exists(file.path(dirs, "main_cells.rds"))))
files <- list.files(file.path(dirs[1], "tables"), pattern = "^T(11|12|13|14|15|16|17|18|19).*\\.csv(\\.gz)?$")
for (name in files) {
  tables <- lapply(file.path(dirs, "tables", name), read_csv, show_col_types = FALSE)
  out <- bind_rows(tables) %>% distinct()
  if (name == "T15b_multiplicity_accounting.csv") {
    out <- out %>% filter(label != "TOTAL")
    out <- bind_rows(out, summarise(out, label = "TOTAL", across(where(is.numeric), sum)))
  }
  write_csv(out, file.path(TAB, name))
}
objects <- lapply(file.path(dirs, "main_cells.rds"), readRDS)
saveRDS(unlist(objects, recursive = FALSE), file.path(OUTDIR, "main_cells.rds"))
stats <- lapply(file.path(dirs, "main_statistic_draws.rds"), readRDS)
stopifnot(all(vapply(stats, function(x) identical(x$settings, stats[[1]]$settings), logical(1))))
saveRDS(list(draws = unlist(lapply(stats, `[[`, "draws"), recursive = FALSE),
  settings = stats[[1]]$settings), file.path(OUTDIR, "main_statistic_draws.rds"))
stamp("All six main-analysis shards merged")
