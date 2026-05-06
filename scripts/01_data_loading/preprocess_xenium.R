# Preprocessing functions for Offringa PDAC Xenium analysis
# Author: David Severson
# Purpose: Normalize and preprocess Xenium data before clustering
# Date: 2025-12-05

#' Preprocess Xenium data (normalization, dimensionality reduction)
#'
#' @param seurat_obj Seurat object
#' @param data_type Character string: "cellular" or "nuclear"
#' @param assay_name Character string: assay name (default: "RNA")
#' @param n_pcs Number of PCs to compute (default: 100)
#' @param integration_method Integration method for batch correction (default: "RPCA")
#' @return Preprocessed Seurat object
#' @export
preprocess_xenium_data <- function(seurat_obj,
                                  data_type = c("cellular", "nuclear"),
                                  assay_name = "RNA",
                                  n_pcs = 100,
                                  integration_method = "RPCA") {

  data_type <- match.arg(data_type)

  message("Preprocessing ", data_type, " data...")

  # Check if already preprocessed
  processed_file <- file.path(DIRS$processed, paste0("xenium_", data_type, "_preprocessed.rds"))

  if (file.exists(processed_file)) {
    message("Loading preprocessed ", data_type, " data from: ", processed_file)
    return(readRDS(processed_file))
  }

  # SCTransform normalization
  message("Running SCTransform normalization...")
  seurat_obj <- SCTransform(seurat_obj, verbose = TRUE)

  # Run PCA
  message("Running PCA with ", n_pcs, " components...")
  seurat_obj <- RunPCA(seurat_obj, features = VariableFeatures(seurat_obj), npcs = n_pcs)

  # Generate elbow plot
  elbow_plot <- ElbowPlot(seurat_obj, ndims = n_pcs)
  ggsave(file.path(DIRS$qc_plots, paste0("elbow_plot_", data_type, ".png")), elbow_plot)

  # Batch correction (RPCA integration)
  message("Running batch correction with ", integration_method, "...")
  seurat_obj <- IntegrateLayers(
    object = seurat_obj,
    orig.reduction = "pca",
    new.reduction = "integrated.rpca",
    method = RPCAIntegration,
    normalization.method = "SCT",
    verbose = TRUE
  )

  # Run UMAP on integrated data
  message("Running UMAP on integrated data...")
  seurat_obj <- RunUMAP(
    seurat_obj,
    dims = 1:CLUSTERING_DIMS,
    reduction = "integrated.rpca",
    reduction.name = "umap.integrated"
  )

  # Save preprocessed data
  message("Saving preprocessed data to: ", processed_file)
  saveRDS(seurat_obj, processed_file)

  return(seurat_obj)
}

#' Generate preprocessing QC plots
#'
#' @param seurat_obj Preprocessed Seurat object
#' @param data_type Character string: "cellular" or "nuclear"
#' @param output_dir Output directory for plots
#' @return List of ggplot objects
#' @export
plot_preprocessing_qc <- function(seurat_obj, data_type, output_dir = DIRS$qc_plots) {

  plots <- list()

  # UMAP by sample
  plots$umap_sample <- DimPlot(seurat_obj, group.by = "sample", shuffle = TRUE, alpha = 0.25) +
    ggtitle(paste(data_type, "- UMAP by sample"))

  # Feature plots for key markers
  key_markers <- c("KRT19", "CD8A", "CD3", "MUC5AC", "IGKC", "CHGA")
  plots$feature_plots <- FeaturePlot(seurat_obj, features = key_markers)

  # Save plots
  ggsave(file.path(output_dir, paste0("UMAP_sample_", data_type, ".png")),
         plots$umap_sample, width = 6, height = 5)

  ggsave(file.path(output_dir, paste0("feature_plots_", data_type, ".png")),
         plots$feature_plots, width = 10, height = 8)

  return(plots)
}