# Configuration file for Offringa PDAC project paths
# Centralize all directory paths here to avoid hardcoding throughout scripts

# Base directories
work_dir <- "/hpc/group/hartmanlab/dts32/Offringa_project"

DIRS <- list(

  # HPC paths
   raw = "/hpc/group/hartmanlab/dts32/Offringa_project/rawdata",
   work = work_dir,

  # Output directories
  qc_plots = file.path(work_dir, "QC_plots"),
  results = file.path(work_dir, "initial_results"),
  sctype_perms = file.path(work_dir, "sctype_perm_results"),

  # Scripts directory (relative to project root)
  scripts = "scripts",

  # Modular analysis directories
  processed = file.path(work_dir, "processed_data"),
  cellular_data = file.path(work_dir, "cellular_data"),
  nuclear_data = file.path(work_dir, "nuclear_data")
)

# Ensure output directories exist
for (dir_path in c(DIRS$qc_plots, DIRS$results, DIRS$sctype_perms, DIRS$processed,
                   DIRS$cellular_data, DIRS$nuclear_data)) {
  if (!dir.exists(dir_path)) {
    dir.create(dir_path, recursive = TRUE)
    message("Created directory: ", dir_path)
  }
}