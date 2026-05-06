# Visualization functions for Offringa PDAC analysis
# Author: David Severson
# Purpose: Create plots for QC, clustering, cell typing, and analysis results
# Date: 2025-12-05

library(ggplot2)
library(patchwork)
library(Seurat)
library(dplyr)
library(RColorBrewer)

# Note: color_palettes.R should be sourced before this file in the main pipeline

#' Plot QC metrics for Xenium data
#'
#' @param seurat_obj Seurat object with QC metrics
#' @param data_type Either "cellular" or "nuclear"
#' @return ggplot object with QC plots
plot_qc_metrics <- function(seurat_obj, data_type = "cellular") {
  # Extract QC metrics
  qc_data <- data.frame(
    nFeature_RNA = seurat_obj$nFeature_RNA,
    nCount_RNA = seurat_obj$nCount_RNA,
    percent_mt = PercentageFeatureSet(seurat_obj, pattern = "^MT-")
  )

  # Create plots
  p1 <- ggplot(qc_data, aes(x = nFeature_RNA)) +
    geom_histogram(bins = 50, fill = "skyblue", color = "black") +
    theme_minimal() +
    labs(title = paste(data_type, "data: Genes per cell"),
         x = "Number of genes", y = "Count")

  p2 <- ggplot(qc_data, aes(x = nCount_RNA)) +
    geom_histogram(bins = 50, fill = "lightgreen", color = "black") +
    theme_minimal() +
    labs(title = paste(data_type, "data: UMIs per cell"),
         x = "Number of UMIs", y = "Count")

  p3 <- ggplot(qc_data, aes(x = nFeature_RNA, y = nCount_RNA)) +
    geom_point(alpha = 0.6, color = "darkblue") +
    theme_minimal() +
    labs(title = paste(data_type, "data: Genes vs UMIs"),
         x = "Number of genes", y = "Number of UMIs")

  # Combine plots
  combined_plot <- p1 / p2 / p3
  combined_plot <- combined_plot + plot_annotation(
    title = paste("QC Metrics -", data_type, "data"),
    theme = theme(plot.title = element_text(hjust = 0.5, size = 16))
  )

  return(combined_plot)
}

#' Plot clustering QC metrics
#'
#' @param seurat_obj Seurat object with clustering results
#' @param data_type Either "cellular" or "nuclear"
#' @return List of ggplot objects
plot_clustering_qc <- function(seurat_obj, data_type = "cellular") {
  plots <- list()

  # Get cluster resolution columns
  cluster_cols <- grep("^RNA_snn_res", colnames(seurat_obj@meta.data), value = TRUE)

  if (length(cluster_cols) == 0) {
    warning("No clustering results found in Seurat object")
    return(NULL)
  }

  # Plot cluster sizes for each resolution
  for (col in cluster_cols) {
    res <- sub("RNA_snn_res\\.", "", col)
    cluster_counts <- table(seurat_obj@meta.data[[col]])

    plot_data <- data.frame(
      cluster = names(cluster_counts),
      count = as.numeric(cluster_counts)
    )

    p <- ggplot(plot_data, aes(x = reorder(cluster, -count), y = count)) +
      geom_bar(stat = "identity", fill = "steelblue") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
      labs(title = paste(data_type, "data - Resolution", res),
           x = "Cluster", y = "Number of cells")

    plots[[paste0("res_", res)]] <- p
  }

  return(plots)
}

#' Plot cluster-celltype interactions
#'
#' @param seurat_obj Seurat object with clustering and cell type assignments
#' @param data_type Either "cellular" or "nuclear"
#' @return List of ggplot objects showing cluster-celltype relationships
plot_cluster_celltype_interactions <- function(seurat_obj, data_type = "cellular") {
  plots <- list()

  # Get cell type column
  celltype_col <- if (data_type == "cellular") "celltype_short" else "nucclass"

  if (!celltype_col %in% colnames(seurat_obj@meta.data)) {
    warning(paste("Cell type column", celltype_col, "not found in Seurat object"))
    return(NULL)
  }

  # Get cluster resolution columns
  cluster_cols <- grep("^RNA_snn_res", colnames(seurat_obj@meta.data), value = TRUE)

  if (length(cluster_cols) == 0) {
    warning("No clustering results found in Seurat object")
    return(NULL)
  }

  # For each resolution, create interaction plots
  for (col in cluster_cols) {
    res <- sub("RNA_snn_res\\.", "", col)

    # Create contingency table
    contingency <- table(seurat_obj@meta.data[[col]], seurat_obj@meta.data[[celltype_col]])

    # Convert to data frame for plotting
    plot_data <- as.data.frame(contingency)
    colnames(plot_data) <- c("cluster", "celltype", "count")

    # Heatmap of cluster-celltype interactions
    p1 <- ggplot(plot_data, aes(x = cluster, y = celltype, fill = count)) +
      geom_tile() +
      scale_fill_gradient(low = "white", high = "red") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
      labs(title = paste(data_type, "data - Cluster-Celltype Heatmap (Res", res, ")"),
           x = "Cluster", y = "Cell Type", fill = "Count")

    # Stacked bar plot
    p2 <- ggplot(plot_data, aes(x = cluster, y = count, fill = celltype)) +
      geom_bar(stat = "identity", position = "fill") +
      scale_fill_manual(values = get_color_palette(data_type)) +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
      labs(title = paste(data_type, "data - Celltype Composition (Res", res, ")"),
           x = "Cluster", y = "Proportion", fill = "Cell Type")

    plots[[paste0("heatmap_res_", res)]] <- p1
    plots[[paste0("stacked_res_", res)]] <- p2
  }

  return(plots)
}

#' Plot UMAP visualizations with clustering and cell types
#'
#' @param seurat_obj Seurat object with UMAP coordinates
#' @param data_type Either "cellular" or "nuclear"
#' @return List of ggplot objects
plot_umap_visualizations <- function(seurat_obj, data_type = "cellular") {
  plots <- list()

  # Check if UMAP exists
  if (!"umap" %in% names(seurat_obj@reductions)) {
    warning("UMAP reduction not found in Seurat object")
    return(NULL)
  }

  # Get cell type column
  celltype_col <- if (data_type == "cellular") "celltype_short" else "nucclass"

  # Get cluster resolution columns
  cluster_cols <- grep("^RNA_snn_res", colnames(seurat_obj@meta.data), value = TRUE)

  # UMAP colored by cell types
  if (celltype_col %in% colnames(seurat_obj@meta.data)) {
    p_celltype <- DimPlot(seurat_obj, reduction = "umap", group.by = celltype_col,
                         cols = get_color_palette(data_type)) +
      labs(title = paste(data_type, "data - UMAP by Cell Type"))
    plots[["umap_celltype"]] <- p_celltype
  }

  # UMAPs colored by clusters for each resolution
  for (col in cluster_cols) {
    res <- sub("RNA_snn_res\\.", "", col)
    p_cluster <- DimPlot(seurat_obj, reduction = "umap", group.by = col) +
      labs(title = paste(data_type, "data - UMAP by Clusters (Res", res, ")"))
    plots[[paste0("umap_clusters_res_", res)]] <- p_cluster
  }

  return(plots)
}

#' Save plots to file
#'
#' @param plot_list List of ggplot objects
#' @param output_dir Directory to save plots
#' @param prefix Filename prefix
#' @param width Plot width in inches
#' @param height Plot height in inches
save_plots <- function(plot_list, output_dir, prefix = "plot", width = 8, height = 6) {
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }

  for (name in names(plot_list)) {
    filename <- file.path(output_dir, paste0(prefix, "_", name, ".png"))
    ggsave(filename, plot_list[[name]], width = width, height = height, dpi = 300)
    message("Saved plot: ", filename)
  }
}