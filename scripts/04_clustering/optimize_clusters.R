# Clustering optimization functions for Offringa PDAC analysis
# Author: David Severson
# Purpose: Multi-resolution clustering and optimization
# Date: 2025-12-05

#' Perform multi-resolution clustering on preprocessed data
#'
#' @param seurat_obj Preprocessed Seurat object with integrated reduction
#' @param resolutions Vector of clustering resolutions to test
#' @param reduction Reduction to use for clustering (default: "integrated.rpca")
#' @param dims Number of dimensions to use
#' @param k Number of neighbors for FindNeighbors
#' @return Seurat object with clustering results added
#' @export
multi_resolution_clustering <- function(seurat_obj,
                                       resolutions = CLUSTERING_RESOLUTIONS,
                                       reduction = CLUSTERING_REDUCTION,
                                       dims = CLUSTERING_DIMS,
                                       k = CLUSTERING_K) {

  message("Performing multi-resolution clustering...")

  # Find neighbors using integrated reduction
  message("Finding neighbors...")
  seurat_obj <- FindNeighbors(
    seurat_obj,
    reduction = reduction,
    dims = dims,
    k.param = k
  )

  # Perform clustering at multiple resolutions
  message("Clustering at resolutions: ", paste(resolutions, collapse = ", "))
  for (res in resolutions) {
    cluster_name <- paste0(reduction, "_clusters_", res)
    message("  Resolution ", res, "...")

    seurat_obj <- FindClusters(
      seurat_obj,
      resolution = res,
      cluster.name = cluster_name
    )
  }

  # Set default clustering resolution as active identities
  default_cluster_col <- paste0(reduction, "_clusters_", DEFAULT_CLUSTERING_RESOLUTION)
  Idents(seurat_obj) <- default_cluster_col

  message("Clustering complete. Default resolution: ", DEFAULT_CLUSTERING_RESOLUTION)
  return(seurat_obj)
}

#' Generate clustering QC plots
#'
#' @param seurat_obj Seurat object with clustering results
#' @param data_type Character string: "cellular" or "nuclear"
#' @param resolutions Vector of resolutions to plot
#' @param output_dir Output directory for plots
#' @return List of ggplot objects
#' @export
plot_clustering_qc <- function(seurat_obj, data_type, resolutions = CLUSTERING_RESOLUTIONS,
                              output_dir = DIRS$qc_plots) {

  plots <- list()

  # UMAP plots for each resolution
  for (res in resolutions) {
    cluster_col <- paste0(CLUSTERING_REDUCTION, "_clusters_", res)
    plot_name <- paste0("umap_clusters_", data_type, "_res", res)

    plots[[plot_name]] <- DimPlot(seurat_obj, group.by = cluster_col, shuffle = TRUE, alpha = 0.25) +
      ggtitle(paste(data_type, "- Clusters (res =", res, ")"))

    # Save individual plots
    ggsave(file.path(output_dir, paste0(plot_name, ".png")),
           plots[[plot_name]], width = 6, height = 5)
  }

  # Cluster size distribution for default resolution
  default_cluster_col <- paste0(CLUSTERING_REDUCTION, "_clusters_", DEFAULT_CLUSTERING_RESOLUTION)
  cluster_sizes <- as.data.table(table(seurat_obj[[default_cluster_col]]))

  plots$cluster_sizes <- ggplot(cluster_sizes, aes(x = V1, y = N)) +
    geom_bar(stat = "identity", fill = "steelblue") +
    labs(title = paste(data_type, "- Cluster sizes (res =", DEFAULT_CLUSTERING_RESOLUTION, ")"),
         x = "Cluster", y = "Number of cells") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

  ggsave(file.path(output_dir, paste0("cluster_sizes_", data_type, ".png")),
         plots$cluster_sizes, width = 6, height = 4)

  return(plots)
}