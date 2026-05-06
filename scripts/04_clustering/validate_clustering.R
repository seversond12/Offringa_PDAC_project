# Clustering validation functions for Offringa PDAC analysis
# Author: David Severson
# Purpose: Validate clustering quality using cell type labels and other metrics
# Date: 2025-12-05

library(mclust)  # For adjustedRandIndex
library(dplyr)   # For data manipulation

#' Validate clustering quality using multiple metrics
#'
#' @param seurat_obj Seurat object with clustering and cell type assignments
#' @param reference_col Column name containing reference cell type labels
#' @param resolutions Vector of clustering resolutions to evaluate
#' @param reduction Clustering reduction name
#' @return List containing validation results and plots
#' @export
validate_clustering <- function(seurat_obj,
                               reference_col = "cell.class.final",
                               resolutions = CLUSTERING_RESOLUTIONS,
                               reduction = CLUSTERING_REDUCTION) {

  message("Validating clustering quality...")

  results <- list()
  plots <- list()

  # Calculate Adjusted Rand Index (ARI) for each resolution
  ari_results <- data.frame()
  purity_results <- data.frame()

  for (res in resolutions) {
    cluster_col <- paste0(reduction, "_clusters_", res)

    # ARI calculation
    if (reference_col %in% colnames(seurat_obj@meta.data)) {
      ari_val <- adjustedRandIndex(
        seurat_obj[[cluster_col]][,1],
        seurat_obj[[reference_col]][,1]
      )

      ari_results <- rbind(ari_results, data.frame(
        resolution = res,
        ari = ari_val
      ))
    }

    # Cluster purity calculation
    purity_val <- calculate_cluster_purity(seurat_obj, cluster_col, reference_col)
    purity_results <- rbind(purity_results, data.frame(
      resolution = res,
      purity = purity_val
    ))
  }

  results$ari <- ari_results
  results$purity <- purity_results

  # Create validation plots
  plots$ari_plot <- ggplot(ari_results, aes(x = resolution, y = ari)) +
    geom_line() + geom_point() +
    labs(title = "Adjusted Rand Index by Clustering Resolution",
         x = "Resolution", y = "ARI") +
    theme_minimal()

  plots$purity_plot <- ggplot(purity_results, aes(x = resolution, y = purity)) +
    geom_line() + geom_point() +
    labs(title = "Cluster Purity by Clustering Resolution",
         x = "Resolution", y = "Purity") +
    theme_minimal()

  # Combined plot
  ari_long <- ari_results %>% mutate(metric = "ARI", value = ari)
  purity_long <- purity_results %>% mutate(metric = "Purity", value = purity)
  combined_data <- rbind(ari_long, purity_long)

  plots$combined_plot <- ggplot(combined_data, aes(x = resolution, y = value, color = metric)) +
    geom_line() + geom_point() +
    labs(title = "Clustering Validation Metrics",
         x = "Resolution", y = "Value") +
    theme_minimal()

  results$plots <- plots

  # Save plots
  ggsave(file.path(DIRS$results, "ARI_by_resolution.png"), plots$ari_plot)
  ggsave(file.path(DIRS$results, "purity_by_resolution.png"), plots$purity_plot)
  ggsave(file.path(DIRS$results, "clustering_validation_combined.png"), plots$combined_plot)

  return(results)
}

#' Calculate cluster purity
#'
#' @param seurat_obj Seurat object
#' @param cluster_col Column name for cluster assignments
#' @param reference_col Column name for reference labels
#' @return Mean cluster purity score
#' @export
calculate_cluster_purity <- function(seurat_obj, cluster_col, reference_col) {

  # Get cluster and reference assignments
  clusters <- seurat_obj[[cluster_col]][,1]
  references <- seurat_obj[[reference_col]][,1]

  # Calculate purity for each cluster
  cluster_purities <- sapply(unique(clusters), function(cluster_id) {
    cluster_cells <- references[clusters == cluster_id]
    if (length(cluster_cells) == 0) return(0)

    # Find most common reference label in this cluster
    ref_counts <- table(cluster_cells)
    max_count <- max(ref_counts)

    # Purity = proportion of cells in cluster that have the majority label
    purity <- max_count / length(cluster_cells)
    return(purity)
  })

  # Return mean purity across all clusters
  mean_purity <- mean(cluster_purities, na.rm = TRUE)
  return(mean_purity)
}

#' Generate cluster-celltype interaction plots
#'
#' @param seurat_obj Seurat object with clustering and cell types
#' @param data_type Character string: "cellular" or "nuclear"
#' @param cluster_col Column name for cluster assignments
#' @param celltype_col Column name for cell type assignments
#' @param output_dir Output directory for plots
#' @return List of ggplot objects
#' @export
plot_cluster_celltype_interactions <- function(seurat_obj, data_type,
                                              cluster_col = paste0(CLUSTERING_REDUCTION, "_clusters_", DEFAULT_CLUSTERING_RESOLUTION),
                                              celltype_col = "cell.class.final",
                                              output_dir = DIRS$results) {

  plots <- list()

  # Create contingency table
  contingency <- table(seurat_obj[[cluster_col]][,1], seurat_obj[[celltype_col]][,1])

  # Heatmap of cluster-celltype interactions
  plots$heatmap <- ggplot(as.data.frame(contingency), aes(Var1, Var2, fill = Freq)) +
    geom_tile() +
    scale_fill_viridis_c() +
    labs(title = paste(data_type, "- Cluster-Cell Type Interactions"),
         x = "Cluster", y = "Cell Type") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

  # Stacked bar plot
  cluster_data <- as.data.table(seurat_obj@meta.data[, c(cluster_col, celltype_col)])
  colnames(cluster_data) <- c("cluster", "celltype")

  plots$stacked_bar <- ggplot(cluster_data, aes(x = cluster, fill = celltype)) +
    geom_bar(position = "fill") +
    labs(title = paste(data_type, "- Cell Type Composition by Cluster"),
         x = "Cluster", y = "Proportion", fill = "Cell Type") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

  # Save plots
  ggsave(file.path(output_dir, paste0("cluster_celltype_heatmap_", data_type, ".png")),
         plots$heatmap, width = 8, height = 6)

  ggsave(file.path(output_dir, paste0("cluster_celltype_stacked_", data_type, ".png")),
         plots$stacked_bar, width = 8, height = 6)

  return(plots)
}