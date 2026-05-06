# Cell type assignment functions
# Author: David Severson
# Purpose: Assign cell types based on scType scores and handle unclassified cells
# Date: 2025-12-05

library(data.table)
library(Seurat)

#' Assign cell types to Seurat object
#'
#' @param seurat_obj Seurat object
#' @param gene_signatures Named list of gene signatures
#' @param score_threshold Threshold below which cells are unclassified
#' @param run_null Whether to run null distribution simulation
#' @param n_perms Number of permutations for null testing
#' @return List with updated Seurat object and assignment results
#' @export
assign_cell_types <- function(seurat_obj,
                              gene_signatures,
                              score_threshold = 1.3,
                              run_null = FALSE,
                              n_perms = 100) {

  message("Assigning cell types to ", ncol(seurat_obj), " cells")

  # Run scType scoring
  sctype_results <- run_sctype_scoring(
    seurat_obj = seurat_obj,
    gs = gene_signatures$gs,
    gs2 = gene_signatures$gs2,
    run_null = run_null,
    n_perms = n_perms
  )

  # Extract assignments
  assignments <- sctype_results$assignments

  # Apply unclassified threshold
  assignments[, cell_class := ifelse(top1_score >= score_threshold, top1_type, "Unclassified")]
  assignments[, cell_class_final := cell_class]

  # Add to Seurat object metadata
  seurat_obj <- AddMetaData(seurat_obj, assignments$cell_class, "cell.class")
  seurat_obj <- AddMetaData(seurat_obj, assignments$cell_class_final, "cell.class.final")
  seurat_obj <- AddMetaData(seurat_obj, assignments$top1_score, "sctype_score")
  seurat_obj <- AddMetaData(seurat_obj, assignments$top2_score, "sctype_score_2nd")
  seurat_obj <- AddMetaData(seurat_obj, assignments$dist_closest, "dist.closest")

  # Add all scores as metadata (optional - can be memory intensive)
  scores_wide <- dcast(sctype_results$scores_long, cell ~ cell_type, value.var = "score")
  scores_matrix <- as.matrix(scores_wide[, -1])
  rownames(scores_matrix) <- scores_wide$cell

  # Only add if not too many cell types
  if (ncol(scores_matrix) <= 50) {
    for (cell_type in colnames(scores_matrix)) {
      seurat_obj <- AddMetaData(seurat_obj,
                               scores_matrix[, cell_type],
                               paste0("score_", make.names(cell_type)))
    }
  }

  list(
    seurat = seurat_obj,
    assignments = assignments,
    scores = sctype_results$scores,
    signature_correlations = sctype_results$signature_correlations,
    null_results = if(run_null) list(
      null_scores = sctype_results$null_scores,
      null_assignments = sctype_results$null_assignments
    ) else NULL
  )
}

#' Refine unclassified cells using clustering information
#'
#' @param seurat_obj Seurat object with cell type assignments
#' @param cluster_col Column name for cluster assignments
#' @param score_col Column name for scType scores
#' @param min_cluster_size Minimum cluster size to consider for refinement
#' @return Updated Seurat object with refined assignments
#' @export
refine_unclassified_cells <- function(seurat_obj,
                                      cluster_col = "integrated.rpca_clusters_0.6",
                                      score_col = "sctype_score",
                                      min_cluster_size = 10) {

  message("Refining unclassified cells using clustering information")

  # Get metadata
  meta <- seurat_obj@meta.data

  # Find clusters with high proportion of unclassified cells
  cluster_composition <- meta[, .(
    total_cells = .N,
    unclassified_count = sum(cell.class.final == "Unclassified"),
    unclassified_prop = mean(cell.class.final == "Unclassified")
  ), by = c(cluster_col)]

  # Filter to clusters with enough cells and high unclassified proportion
  clusters_to_refine <- cluster_composition[
    total_cells >= min_cluster_size &
    unclassified_prop > 0.5
  ]

  message("Found ", nrow(clusters_to_refine), " clusters with high unclassified proportion")

  if (nrow(clusters_to_refine) == 0) {
    message("No clusters need refinement")
    return(seurat_obj)
  }

  # For each cluster to refine, assign based on most common non-unclassified type
  for (i in 1:nrow(clusters_to_refine)) {
    cluster_id <- clusters_to_refine[[cluster_col]][i]

    # Get cells in this cluster
    cluster_cells <- meta[[cluster_col]] == cluster_id
    cluster_meta <- meta[cluster_cells, ]

    # Find most common cell type in this cluster (excluding unclassified)
    type_counts <- cluster_meta[cell.class.final != "Unclassified",
                               .N, by = cell.class.final][order(-N)]

    if (nrow(type_counts) > 0) {
      dominant_type <- type_counts$cell.class.final[1]

      # Reassign unclassified cells in this cluster
      unclassified_in_cluster <- cluster_cells & meta$cell.class.final == "Unclassified"
      seurat_obj <- AddMetaData(seurat_obj,
                               ifelse(unclassified_in_cluster, dominant_type, meta$cell.class.final),
                               "cell.class.final")

      message("Reassigned ", sum(unclassified_in_cluster), " cells in cluster ",
              cluster_id, " to ", dominant_type)
    }
  }

  seurat_obj
}

#' Calculate cell type assignment statistics
#'
#' @param assignments Data.table with cell type assignments
#' @return Summary statistics
#' @export
summarize_assignments <- function(assignments) {

  # Overall statistics
  total_cells <- nrow(assignments)
  unclassified_count <- sum(assignments$cell_class == "Unclassified")
  unclassified_rate <- unclassified_count / total_cells

  # Per cell type statistics
  type_stats <- assignments[, .(
    count = .N,
    proportion = .N / total_cells,
    mean_score = mean(top1_score, na.rm = TRUE),
    median_score = median(top1_score, na.rm = TRUE),
    score_range = paste0(round(min(top1_score, na.rm = TRUE), 2), "-",
                        round(max(top1_score, na.rm = TRUE), 2))
  ), by = cell_class][order(-count)]

  # Score distribution statistics
  score_stats <- assignments[, .(
    mean_top1 = mean(top1_score, na.rm = TRUE),
    sd_top1 = sd(top1_score, na.rm = TRUE),
    mean_dist = mean(dist_closest, na.rm = TRUE),
    sd_dist = sd(dist_closest, na.rm = TRUE),
    ambiguous_rate = mean(dist_closest < 0.5, na.rm = TRUE)
  )]

  list(
    overall = data.table(
      total_cells = total_cells,
      unclassified_count = unclassified_count,
      unclassified_rate = unclassified_rate,
      classified_rate = 1 - unclassified_rate
    ),
    by_type = type_stats,
    scores = score_stats
  )
}