suppressPackageStartupMessages({
  library(data.table)
})

out_dir <- "sctype_perm_results"

files <- list.files(
  out_dir,
  pattern = "^sctype_null_perm_\\d+\\.rds$",
  full.names = TRUE
)

cat("Found", length(files), "files\n")

null_dt <- rbindlist(lapply(files, readRDS), use.names = TRUE)

setorder(null_dt, perm)

saveRDS(null_dt, "sctype_null_all_permutations.rds")

cat("Saved:", nrow(null_dt), "rows\n")
cat("Permutations:", uniqueN(null_dt$perm), "\n")
