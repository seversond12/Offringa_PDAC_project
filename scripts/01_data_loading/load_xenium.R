# Data loading functions for Offringa PDAC Xenium analysis
# Author: David Severson
# Purpose: Load and QC filter Xenium data
# Date: 2025-12-05

#' Load Xenium data with QC filtering
#'
#' @param data_type Character string: "cellular" or "nuclear"
#' @param assay_name Character string: assay name for Seurat object
#' @param min_genes Minimum genes expressed per cell (default: MIN_GENES)
#' @param max_genes Maximum genes expressed per cell (default: MAX_GENES)
#' @param min_counts Minimum UMI counts per cell (default: MIN_COUNTS)
#' @param max_counts Maximum UMI counts per cell (default: MAX_COUNTS)
#' @return Seurat object with QC-filtered data
#' @export
load_xenium_data <- function(data_type = c("cellular", "nuclear"),
                            assay_name = DEFAULT_ASSAY,
                            min_genes = MIN_GENES,
                            max_genes = MAX_GENES,
                            min_counts = MIN_COUNTS,
                            max_counts = MAX_COUNTS) {

  data_type <- match.arg(data_type)

  message("Loading ", data_type, " Xenium data...")

  # Determine data path based on type
  if (data_type == "cellular") {
    data_path <- DIRS$cellular_data
  } else {
    data_path <- DIRS$nuclear_data
  }

  # Check if pre-processed data exists
  processed_file <- file.path(DIRS$processed, paste0("xenium_", data_type, "_filtered.rds"))

  if (file.exists(processed_file)) {
    message("Loading pre-processed ", data_type, " data from: ", processed_file)
    seurat_obj <- readRDS(processed_file)
    return(seurat_obj)
  }

  # Load raw data
  message("Loading raw ", data_type, " data from: ", data_path)

  # For now, assume data is in a single RDS file
  # In the future, this could load multiple samples and merge them
  raw_file <- list.files(data_path, pattern = "\\.rds$", full.names = TRUE)[1]

  if (is.na(raw_file)) {
    stop("No RDS file found in ", data_path)
  }

  seurat_obj <- readRDS(raw_file)
  message("Loaded ", ncol(seurat_obj), " cells")

  # Apply QC filtering
  message("Applying QC filters...")
  message("  Min genes: ", min_genes)
  message("  Max genes: ", max_genes)
  message("  Min counts: ", min_counts)
  message("  Max counts: ", max_counts)

  cells_before <- ncol(seurat_obj)

  seurat_obj <- subset(
    seurat_obj,
    subset = nFeature_RNA >= min_genes &
             nFeature_RNA <= max_genes &
             nCount_RNA >= min_counts &
             nCount_RNA <= max_counts
  )

  cells_after <- ncol(seurat_obj)
  filtered_cells <- cells_before - cells_after

  message("QC filtering complete:")
  message("  Cells before: ", cells_before)
  message("  Cells after: ", cells_after)
  message("  Cells filtered: ", filtered_cells, " (", round(filtered_cells/cells_before*100, 1), "%)")

  # Save processed data
  message("Saving processed data to: ", processed_file)
  saveRDS(seurat_obj, processed_file)

  return(seurat_obj)
}

#' Generate QC plots for loaded data
#'
#' @param seurat_obj Seurat object
#' @param data_type Character string: "cellular" or "nuclear"
#' @param output_dir Output directory for plots
#' @return List of ggplot objects
#' @export
plot_qc_metrics <- function(seurat_obj, data_type, output_dir = DIRS$qc_plots) {

  # Create QC data table
  qc_dt <- as.data.table(seurat_obj[[]], keep.rownames = "cell")

  # Genes per cell plots
  p1_1 <- ggplot(qc_dt, aes(x = nFeature_RNA)) +
    geom_histogram(bins = 50, fill = "steelblue", color = "black") +
    labs(title = paste(data_type, "- Genes per cell across cohort"),
         x = "Genes expressed", y = "Count") +
    geom_vline(xintercept = MIN_GENES, size = 1)

  p1_2 <- ggplot(qc_dt, aes(x = nFeature_RNA)) +
    geom_histogram(bins = 50, fill = "steelblue", color = "black", linewidth = 0.2) +
    facet_wrap(~sample, scales = "free_y") +
    labs(title = paste(data_type, "- Genes per cell by sample"),
         x = "Genes expressed", y = "Count") +
    geom_vline(xintercept = MIN_GENES, size = 1)

  # UMIs per cell plots
  p2_1 <- ggplot(qc_dt, aes(x = log10(nCount_RNA + 0.1))) +
    geom_histogram(bins = 50, fill = "darkorange", color = "black") +
    labs(title = paste(data_type, "- UMIs per cell across cohort"),
         x = "UMIs detected (log10)", y = "Count") +
    geom_vline(xintercept = log10(MIN_COUNTS + 0.1), size = 1)

  p2_2 <- ggplot(qc_dt, aes(x = log10(nCount_RNA + 0.1))) +
    geom_histogram(bins = 50, fill = "darkorange", color = "black", linewidth = 0.2) +
    facet_wrap(~sample, scales = "free_y") +
    labs(title = paste(data_type, "- UMIs per cell by sample"),
         x = "UMIs detected (log10)", y = "Count") +
    geom_vline(xintercept = log10(MIN_COUNTS + 0.1), size = 1)

  # Combine plots
  combined_plot <- plot_grid(p1_1, p2_1, p1_2, p2_2, ncol = 2, labels = "AUTO")

  # Save plot
  plot_file <- file.path(output_dir, paste0("QC_metrics_", data_type, ".png"))
  ggsave(filename = plot_file, plot = combined_plot, width = 6, height = 5)

  message("QC plots saved to: ", plot_file)

  return(list(
    genes_cohort = p1_1,
    genes_sample = p1_2,
    umis_cohort = p2_1,
    umis_sample = p2_2,
    combined = combined_plot
  ))
}