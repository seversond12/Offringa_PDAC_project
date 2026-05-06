# Score metrics and threshold tuning functions
# Author: David Severson
# Purpose: Functions for evaluating cell type assignments and optimizing thresholds
# Date: 2025-12-05

library(data.table)

# Shannon entropy (base 2)
#' @export
shannon_entropy <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0L) return(NA_real_)
  p <- prop.table(table(x))
  as.numeric(-sum(p * log2(p)))
}

# Purity = max class proportion
#' @export
purity <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0L) return(NA_real_)
  p <- prop.table(table(x))
  as.numeric(max(p))
}

#' Apply unclassified threshold rule
#'
#' @param seurat_obj Seurat object
#' @param score_col Column with scType scores
#' @param threshold Score threshold below which cells are unclassified
#' @param output_col Name for output column
#' @return Updated Seurat object
#' @export
assign_unclassified <- function(seurat_obj,
                                score_col = "sctype_score",
                                threshold = 1.3,
                                output_col = "cell.class.final") {

  meta <- seurat_obj@meta.data

  # Apply threshold
  new_assignments <- ifelse(meta[[score_col]] >= threshold,
                           meta$cell.class,
                           "Unclassified")

  # Update metadata
  seurat_obj <- AddMetaData(seurat_obj, new_assignments, output_col)

  seurat_obj
}

#' Calculate cluster-wise purity and entropy metrics
#'
#' @param meta Data.table with metadata
#' @param cluster_col Column name for clusters
#' @param class_col Column name for cell classes
#' @param unclassified_label Label for unclassified cells
#' @return Data.table with cluster metrics
#' @export
cluster_metrics_classified <- function(meta,
                                       cluster_col,
                                       class_col,
                                       unclassified_label = "Unclassified") {

  # Totals per cluster (ALL cells)
  cluster_totals <- meta[, .(n_total = .N), by = cluster_col]

  # Classified subset (exclude Unclassified) for metric computations
  classified <- meta[get(class_col) != unclassified_label & !is.na(get(class_col))]

  # Metrics per cluster (CLASSIFIED cells only)
  cluster_metrics <- classified[, .(
    n_classified = .N,
    entropy = shannon_entropy(get(class_col)),
    purity = purity(get(class_col))
  ), by = cluster_col]

  # Join totals + metrics (keep clusters even if n_classified == 0)
  setkeyv(cluster_totals, cluster_col)
  setkeyv(cluster_metrics, cluster_col)
  out <- cluster_totals[cluster_metrics]  # left join

  # Fill clusters with zero classified cells
  out[is.na(n_classified), `:=`(
    n_classified = 0L,
    entropy = NA_real_,
    purity = NA_real_
  )]

  out[, frac_classified := fifelse(n_total > 0, n_classified / n_total, NA_real_)]
  out[, frac_unclassified := 1 - frac_classified]

  out[order(get(cluster_col))]
}

#' Summarize cluster metrics across all clusters
#'
#' @param cluster_metrics Data.table from cluster_metrics_classified
#' @return Summary statistics
#' @export
summarize_cluster_metrics <- function(cluster_metrics) {
  total_classified <- sum(cluster_metrics$n_classified, na.rm = TRUE)

  cluster_metrics[, .(
    clusters = .N,
    total_classified = total_classified,

    # Weighted by classified cell count
    entropy_weighted = sum(entropy * n_classified, na.rm = TRUE) / total_classified,
    purity_weighted = sum(purity * n_classified, na.rm = TRUE) / total_classified,

    # Unweighted averages
    entropy_mean = mean(entropy, na.rm = TRUE),
    purity_mean = mean(purity, na.rm = TRUE)
  )]
}

#' Evaluate purity vs entropy across different thresholds
#'
#' @param seurat_obj Seurat object with cell type assignments
#' @param cluster_col Column name for clusters
#' @param score_col Column name for scType scores
#' @param thresholds Vector of thresholds to test
#' @param unclassified_label Label for unclassified cells
#' @return List with summary and cluster-level results
#' @export
purity_entropy_vs_threshold <- function(seurat_obj,
                                        cluster_col = "integrated.rpca_clusters_0.6",
                                        score_col = "sctype_score",
                                        thresholds = seq(1, 4, by = 0.1),
                                        unclassified_label = "Unclassified") {

  meta <- as.data.table(seurat_obj@meta.data)
  total_cells <- nrow(meta)

  summary_list <- vector("list", length(thresholds))
  cluster_list <- vector("list", length(thresholds))

  for (i in seq_along(thresholds)) {
    thr <- thresholds[i]

    # Apply threshold
    tmp_meta <- copy(meta)
    tmp_meta[, class_thr := ifelse(get(score_col) >= thr, cell.class, unclassified_label)]

    # Overall unclassified stats
    unclassified_count <- sum(tmp_meta$class_thr == unclassified_label)
    classified_count <- total_cells - unclassified_count

    # Cluster metrics (classified cells only)
    cluster_metrics <- cluster_metrics_classified(
      tmp_meta,
      cluster_col = cluster_col,
      class_col = "class_thr",
      unclassified_label = unclassified_label
    )
    cluster_metrics[, threshold := thr]

    # Summary metrics across clusters
    summary_metrics <- summarize_cluster_metrics(cluster_metrics)

    summary_list[[i]] <- data.table(
      threshold = thr,
      total_cells = total_cells,
      classified_count = classified_count,
      classified_fraction = classified_count / total_cells,
      unclassified_count = unclassified_count,
      unclassified_fraction = unclassified_count / total_cells,
      summary_metrics
    )

    cluster_list[[i]] <- cluster_metrics
  }

  list(
    summary = rbindlist(summary_list, fill = TRUE),
    cluster = rbindlist(cluster_list, fill = TRUE)
  )
}

#' Find optimal threshold based on purity-entropy trade-off
#'
#' @param threshold_results Output from purity_entropy_vs_threshold
#' @param method Method for selecting optimal threshold
#' @return Optimal threshold value
#' @export
find_optimal_threshold <- function(threshold_results,
                                   method = c("max_purity_weighted", "elbow", "manual")) {

  method <- match.arg(method)
  summary <- threshold_results$summary

  switch(method,
    "max_purity_weighted" = {
      # Choose threshold with maximum weighted purity
      summary[which.max(purity_weighted), threshold]
    },
    "elbow" = {
      # Find elbow point in purity-entropy curve
      # Simple heuristic: maximum second derivative
      purity <- summary$purity_weighted
      entropy <- summary$entropy_weighted

      # Calculate second differences
      second_diff <- diff(diff(purity))

      # Find maximum curvature point
      elbow_idx <- which.max(abs(second_diff)) + 1
      summary$threshold[elbow_idx]
    },
    "manual" = {
      # Return all results for manual inspection
      summary[order(-purity_weighted)]
    }
  )
}

#' Generate threshold optimization plots
#'
#' @param threshold_results Output from purity_entropy_vs_threshold
#' @param optimal_threshold Optional optimal threshold to highlight
#' @return List of ggplot objects
#' @export
plot_threshold_optimization <- function(threshold_results, optimal_threshold = NULL) {

  summary <- threshold_results$summary
  cluster <- threshold_results$cluster

  # Main purity-entropy plot
  p1 <- ggplot(summary, aes(x = entropy_weighted, y = purity_weighted,
                           color = threshold)) +
    geom_point(size = 3) +
    geom_path(alpha = 0.5) +
    scale_color_viridis_c() +
    labs(x = "Weighted Entropy", y = "Weighted Purity",
         title = "Purity vs Entropy Across Thresholds") +
    theme_minimal()

  if (!is.null(optimal_threshold)) {
    optimal_row <- summary[threshold == optimal_threshold]
    p1 <- p1 + geom_point(data = optimal_row, size = 5, shape = 1, color = "red")
  }

  # Classification rate plot
  p2 <- ggplot(summary, aes(x = threshold)) +
    geom_line(aes(y = classified_fraction, color = "Classified")) +
    geom_line(aes(y = unclassified_fraction, color = "Unclassified")) +
    scale_color_manual(values = c("Classified" = "blue", "Unclassified" = "red")) +
    labs(x = "Threshold", y = "Fraction", title = "Classification Rate vs Threshold") +
    theme_minimal()

  # Cluster-level metrics
  p3 <- ggplot(cluster, aes(x = factor(threshold), y = purity, fill = factor(get(names(cluster)[1])))) +
    geom_boxplot() +
    labs(x = "Threshold", y = "Purity", title = "Cluster Purity Distribution") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

  list(
    purity_entropy = p1,
    classification_rate = p2,
    cluster_purity = p3
  )
}