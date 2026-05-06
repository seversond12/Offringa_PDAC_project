# Analysis functions for Offringa PDAC analysis
# Author: David Severson
# Purpose: Perform downstream analyses including entropy calculations, cell type validation, and statistical tests
# Date: 2025-12-05

library(dplyr)
library(ggplot2)
library(Seurat)
library(purrr)

# Note: score_metrics.R should be sourced before this file in the main pipeline

#' Calculate sample-level entropy metrics
#'
#' @param seurat_obj Seurat object with cell type assignments
#' @param group_by Column to group by (e.g., "sample", "condition")
#' @param celltype_col Column containing cell type labels
#' @return Data frame with entropy metrics per group
calculate_sample_entropy <- function(seurat_obj, group_by = "sample", celltype_col = "celltype_short") {
  if (!group_by %in% colnames(seurat_obj@meta.data)) {
    stop(paste("Grouping column", group_by, "not found in Seurat object"))
  }

  if (!celltype_col %in% colnames(seurat_obj@meta.data)) {
    stop(paste("Cell type column", celltype_col, "not found in Seurat object"))
  }

  # Calculate cell type proportions per group
  proportions <- seurat_obj@meta.data %>%
    group_by(.data[[group_by]], .data[[celltype_col]]) %>%
    summarise(count = n(), .groups = "drop") %>%
    group_by(.data[[group_by]]) %>%
    mutate(total = sum(count),
           proportion = count / total) %>%
    ungroup()

  # Calculate Shannon entropy per group
  entropy_df <- proportions %>%
    group_by(.data[[group_by]]) %>%
    summarise(
      shannon_entropy = -sum(proportion * log2(proportion)),
      total_cells = sum(count),
      n_celltypes = n_distinct(.data[[celltype_col]]),
      .groups = "drop"
    )

  # Calculate evenness (Pielou's evenness)
  entropy_df <- entropy_df %>%
    mutate(evenness = shannon_entropy / log2(n_celltypes))

  return(list(
    entropy = entropy_df,
    proportions = proportions
  ))
}

#' Calculate experiment-level entropy across all samples
#'
#' @param seurat_obj Seurat object with cell type assignments
#' @param group_by Column to group by for entropy calculation
#' @param celltype_col Column containing cell type labels
#' @return Data frame with experiment-level entropy
calculate_experiment_entropy <- function(seurat_obj, group_by = "sample", celltype_col = "celltype_short") {
  entropy_results <- calculate_sample_entropy(seurat_obj, group_by, celltype_col)

  # Calculate overall experiment entropy
  overall_proportions <- entropy_results$proportions %>%
    group_by(.data[[celltype_col]]) %>%
    summarise(total_count = sum(count), .groups = "drop") %>%
    mutate(total_cells = sum(total_count),
           proportion = total_count / total_cells)

  experiment_entropy <- data.frame(
    experiment = "overall",
    shannon_entropy = -sum(overall_proportions$proportion * log2(overall_proportions$proportion)),
    total_cells = sum(overall_proportions$total_count),
    n_celltypes = nrow(overall_proportions),
    evenness = NA  # Not applicable for overall experiment
  )

  return(list(
    experiment_entropy = experiment_entropy,
    celltype_proportions = overall_proportions
  ))
}

#' Validate cell type assignments using permutation testing
#'
#' @param seurat_obj Seurat object with cell type assignments
#' @param gene_signatures List of gene signatures for cell types
#' @param n_permutations Number of permutations for null distribution
#' @param celltype_col Column containing cell type labels
#' @return Data frame with validation statistics
validate_cell_types <- function(seurat_obj, gene_signatures, n_permutations = 1000,
                               celltype_col = "celltype_short") {
  if (!celltype_col %in% colnames(seurat_obj@meta.data)) {
    stop(paste("Cell type column", celltype_col, "not found in Seurat object"))
  }

  # Get observed scores
  observed_scores <- score_cell_types(seurat_obj, gene_signatures)

  # Perform permutation testing
  perm_results <- list()

  message("Running permutation testing with ", n_permutations, " permutations...")

  for (i in 1:n_permutations) {
    if (i %% 100 == 0) message("Permutation ", i, " of ", n_permutations)

    # Shuffle cell type labels
    shuffled_labels <- sample(seurat_obj@meta.data[[celltype_col]])

    # Create temporary Seurat object with shuffled labels
    temp_seurat <- seurat_obj
    temp_seurat@meta.data[[celltype_col]] <- shuffled_labels

    # Score with shuffled labels
    perm_scores <- score_cell_types(temp_seurat, gene_signatures)

    # Store results
    perm_results[[i]] <- perm_scores$scores
  }

  # Combine permutation results
  perm_matrix <- do.call(rbind, perm_results)

  # Calculate p-values and z-scores
  validation_results <- observed_scores$scores %>%
    mutate(
      mean_perm = apply(perm_matrix, 2, mean),
      sd_perm = apply(perm_matrix, 2, sd),
      z_score = (score - mean_perm) / sd_perm,
      p_value = pnorm(z_score, lower.tail = FALSE),
      significant = p_value < 0.05
    )

  return(list(
    validation = validation_results,
    observed_scores = observed_scores,
    permutation_scores = perm_matrix
  ))
}

#' Perform differential expression analysis between clusters
#'
#' @param seurat_obj Seurat object with clustering results
#' @param cluster_col Column containing cluster assignments
#' @param group1 Clusters to compare (vector)
#' @param group2 Clusters to compare against (vector)
#' @return Data frame with DE results
cluster_differential_expression <- function(seurat_obj, cluster_col = "RNA_snn_res.0.5",
                                          group1 = NULL, group2 = NULL) {
  if (!cluster_col %in% colnames(seurat_obj@meta.data)) {
    stop(paste("Cluster column", cluster_col, "not found in Seurat object"))
  }

  # If no groups specified, compare all clusters against each other
  if (is.null(group1) || is.null(group2)) {
    clusters <- unique(seurat_obj@meta.data[[cluster_col]])
    if (length(clusters) < 2) {
      stop("Need at least 2 clusters for DE analysis")
    }

    # Compare first cluster vs all others
    group1 <- clusters[1]
    group2 <- clusters[-1]
  }

  # Subset to comparison groups
  cells_group1 <- which(seurat_obj@meta.data[[cluster_col]] %in% group1)
  cells_group2 <- which(seurat_obj@meta.data[[cluster_col]] %in% group2)

  if (length(cells_group1) == 0 || length(cells_group2) == 0) {
    stop("No cells found in specified groups")
  }

  # Perform DE analysis
  de_results <- FindMarkers(seurat_obj,
                           ident.1 = cells_group1,
                           ident.2 = cells_group2,
                           test.use = "wilcox",
                           min.pct = 0.1,
                           logfc.threshold = 0.25)

  # Add cluster comparison info
  de_results <- de_results %>%
    mutate(
      cluster_comparison = paste(paste(group1, collapse = "+"), "vs",
                                paste(group2, collapse = "+")),
      cluster_col = cluster_col
    ) %>%
    rownames_to_column("gene")

  return(de_results)
}

#' Analyze cell type enrichment in clusters
#'
#' @param seurat_obj Seurat object with clustering and cell type assignments
#' @param cluster_col Column containing cluster assignments
#' @param celltype_col Column containing cell type labels
#' @return Data frame with enrichment statistics
analyze_celltype_enrichment <- function(seurat_obj, cluster_col = "RNA_snn_res.0.5",
                                       celltype_col = "celltype_short") {
  if (!cluster_col %in% colnames(seurat_obj@meta.data)) {
    stop(paste("Cluster column", cluster_col, "not found in Seurat object"))
  }

  if (!celltype_col %in% colnames(seurat_obj@meta.data)) {
    stop(paste("Cell type column", celltype_col, "not found in Seurat object"))
  }

  # Create contingency table
  contingency <- table(seurat_obj@meta.data[[cluster_col]],
                      seurat_obj@meta.data[[celltype_col]])

  # Perform Fisher's exact test for each cell type in each cluster
  enrichment_results <- list()

  for (cluster in rownames(contingency)) {
    for (celltype in colnames(contingency)) {
      # Create 2x2 contingency table for this cluster-celltype pair
      cluster_cells <- sum(contingency[cluster, ])
      celltype_cells <- sum(contingency[, celltype])
      total_cells <- sum(contingency)

      observed <- contingency[cluster, celltype]
      expected <- (cluster_cells * celltype_cells) / total_cells

      # Fisher's exact test
      test_matrix <- matrix(c(observed,
                             cluster_cells - observed,
                             celltype_cells - observed,
                             total_cells - cluster_cells - celltype_cells + observed),
                           nrow = 2)

      fisher_result <- fisher.test(test_matrix)

      enrichment_results[[paste(cluster, celltype, sep = "_")]] <- data.frame(
        cluster = cluster,
        celltype = celltype,
        observed = observed,
        expected = expected,
        enrichment_ratio = observed / expected,
        odds_ratio = fisher_result$estimate,
        p_value = fisher_result$p.value,
        cluster_total = cluster_cells,
        celltype_total = celltype_cells
      )
    }
  }

  # Combine results
  enrichment_df <- do.call(rbind, enrichment_results) %>%
    mutate(fdr = p.adjust(p_value, method = "fdr"),
           significant = fdr < 0.05)

  return(enrichment_df)
}

#' Generate comprehensive analysis report
#'
#' @param seurat_obj Seurat object with complete analysis results
#' @param output_dir Directory to save analysis results
#' @param data_type Either "cellular" or "nuclear"
#' @return List with analysis results
generate_analysis_report <- function(seurat_obj, output_dir, data_type = "cellular") {
  message("Generating comprehensive analysis report for ", data_type, " data...")

  results <- list()

  # Entropy analysis
  message("Calculating entropy metrics...")
  entropy_results <- calculate_sample_entropy(seurat_obj, celltype_col = if(data_type == "cellular") "celltype_short" else "nucclass")
  results$entropy <- entropy_results

  # Cell type enrichment in clusters
  message("Analyzing cell type enrichment in clusters...")
  cluster_cols <- grep("^RNA_snn_res", colnames(seurat_obj@meta.data), value = TRUE)

  enrichment_results <- list()
  for (col in cluster_cols) {
    res <- sub("RNA_snn_res\\.", "", col)
    enrichment_results[[paste0("res_", res)]] <- analyze_celltype_enrichment(
      seurat_obj, cluster_col = col,
      celltype_col = if(data_type == "cellular") "celltype_short" else "nucclass"
    )
  }
  results$enrichment <- enrichment_results

  # Save results
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }

  # Save entropy results
  write.csv(entropy_results$entropy,
            file.path(output_dir, paste0(data_type, "_entropy_metrics.csv")),
            row.names = FALSE)
  write.csv(entropy_results$proportions,
            file.path(output_dir, paste0(data_type, "_celltype_proportions.csv")),
            row.names = FALSE)

  # Save enrichment results
  for (name in names(enrichment_results)) {
    write.csv(enrichment_results[[name]],
              file.path(output_dir, paste0(data_type, "_", name, "_enrichment.csv")),
              row.names = FALSE)
  }

  message("Analysis report saved to: ", output_dir)
  return(results)
}