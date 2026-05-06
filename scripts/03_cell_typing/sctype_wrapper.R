# scType wrapper with null distribution simulation
# Author: David Severson
# Purpose: Efficient scType scoring with optional null distribution testing
# Date: 2025-12-05

library(data.table)
library(Matrix)

#' Load and process scType gene signatures
#'
#' @param signature_file Path to scType signature file
#' @param remove_types Character vector of cell types to remove
#' @return List with gs (positive markers) and gs2 (negative markers)
#' @export
load_sctype_signatures <- function(signature_file,
                                   remove_types = c("Megakaryocytes",
                                                    "HSC/MPP Cells",
                                                    "Pancreatic Progenitor Cells",
                                                    "Pancreatic Mesenchymal Cells")) {

  # Load signatures
  sctype_sigs.dt <- fread(signature_file)

  # Drop header-like first row if present
  if (nrow(sctype_sigs.dt) > 0 && all(sapply(sctype_sigs.dt[1,], is.character))) {
    sctype_sigs.dt <- sctype_sigs.dt[-1]
  }

  # Clean trailing commas from all character columns
  char_cols <- names(sctype_sigs.dt)[vapply(sctype_sigs.dt, is.character, logical(1))]
  sctype_sigs.dt[, (char_cols) := lapply(.SD, function(x) gsub(",$", "", x)), .SDcols = char_cols]

  # Helper function to split genes
  split_genes <- function(x) {
    x <- trimws(x)
    if (is.na(x) || x == "") return(character(0))
    g <- unlist(strsplit(x, ",", fixed = TRUE))
    g <- trimws(g)
    g <- g[g != ""]
    unique(g)
  }

  # Build positive and negative gene sets
  cell_types <- sctype_sigs.dt$V1
  gs <- setNames(lapply(sctype_sigs.dt$V2, split_genes), cell_types)
  gs2 <- setNames(lapply(sctype_sigs.dt$V3, split_genes), cell_types)

  # Remove specified cell types
  for (type in remove_types) {
    gs[[type]] <- NULL
    gs2[[type]] <- NULL
  }

  # Validate
  stopifnot(identical(names(gs), names(gs2)))

  list(gs = gs, gs2 = gs2)
}

#' Run scType scoring with optional null distribution
#'
#' @param seurat_obj Seurat object with scaled data
#' @param gs Positive gene signatures (named list)
#' @param gs2 Negative gene signatures (named list)
#' @param assay Assay name (default: "RNA")
#' @param slot Data slot (default: "scale.data")
#' @param run_null Whether to run null distribution simulation (default: FALSE)
#' @param n_perms Number of permutations for null distribution (default: 100)
#' @param null_mode Permutation mode: "simple", "mean_matched", or "mean_deranged"
#' @return List with scores, assignments, and optional null results
#' @export
run_sctype_scoring <- function(seurat_obj,
                               gs,
                               gs2,
                               assay = "RNA",
                               slot = "scale.data",
                               run_null = FALSE,
                               n_perms = 100,
                               null_mode = "mean_matched") {

  # Get expression matrix
  expr_mat <- as.matrix(GetAssayData(seurat_obj, assay = assay, slot = slot))

  message("Running scType scoring on ", nrow(expr_mat), " genes × ", ncol(expr_mat), " cells")

  # Run actual scoring
  scores <- sctype_score(
    scRNAseqData = expr_mat,
    scaled = TRUE,
    gs = gs,
    gs2 = gs2,
    gene_names_to_uppercase = FALSE
  )

  # Convert to data.table format
  scores_dt <- as.data.table(as.matrix(scores), keep.rownames = "cell_type")
  scores_dt <- melt(scores_dt, id.vars = "cell_type",
                    variable.name = "cell", value.name = "score")
  scores_dt[, cell := as.character(cell)]

  # Get top 2 assignments per cell
  cell_assignments <- scores_dt[, {
    ordered <- .SD[order(-score)]
    .(top1_type = ordered$cell_type[1],
      top1_score = ordered$score[1],
      top2_type = ordered$cell_type[2],
      top2_score = ordered$score[2],
      dist_closest = ordered$score[1] - ordered$score[2])
  }, by = cell]

  # Calculate correlations between signatures
  signature_correlations <- calculate_signature_correlations(scores)

  results <- list(
    scores = scores,
    scores_long = scores_dt,
    assignments = cell_assignments,
    signature_correlations = signature_correlations
  )

  # Run null distribution if requested
  if (run_null) {
    message("Running null distribution simulation with ", n_perms, " permutations")

    # Load scTypeNull package
    if (!requireNamespace("scTypeNull", quietly = TRUE)) {
      stop("scTypeNull package required for null distribution. Install from ~/code/scTypeNull")
    }

    # Prepare gene statistics for permutation
    gene_stats <- data.table(
      gene = rownames(expr_mat),
      mean_expr = rowMeans(expr_mat)
    )

    # Create mean bins for matched permutations
    gene_stats[, mean_bin := cut(mean_expr,
                                  breaks = quantile(mean_expr, probs = seq(0, 1, 0.1)),
                                  include.lowest = TRUE,
                                  labels = FALSE)]

    null_results <- run_null_distributions(
      expr_mat = expr_mat,
      gs = gs,
      gs2 = gs2,
      gene_stats = gene_stats,
      n_perms = n_perms,
      mode = null_mode
    )

    results$null_scores <- null_results$null_scores
    results$null_assignments <- null_results$null_assignments
    results$permutation_maps <- null_results$permutation_maps
  }

  results
}

#' Calculate correlations between cell type signatures
#'
#' @param scores Matrix of scType scores (cell types × cells)
#' @return Data.table with signature correlations
#' @export
calculate_signature_correlations <- function(scores) {
  # Calculate correlation matrix between cell types
  cor_mat <- cor(t(scores), use = "pairwise.complete.obs")

  # Convert to long format
  cor_dt <- as.data.table(as.matrix(cor_mat), keep.rownames = "cell_type_1")
  cor_dt <- melt(cor_dt, id.vars = "cell_type_1",
                 variable.name = "cell_type_2", value.name = "correlation")

  # Remove self-correlations and duplicates
  cor_dt <- cor_dt[cell_type_1 != cell_type_2]
  cor_dt <- cor_dt[cell_type_1 < cell_type_2]  # Keep only upper triangle

  cor_dt[order(-correlation)]
}

#' Run null distribution simulations
#'
#' @param expr_mat Expression matrix
#' @param gs Positive signatures
#' @param gs2 Negative signatures
#' @param gene_stats Gene statistics for permutation
#' @param n_perms Number of permutations
#' @param mode Permutation mode
#' @return List with null results
run_null_distributions <- function(expr_mat, gs, gs2, gene_stats,
                                   n_perms = 100, mode = "mean_matched") {

  library(scTypeNull)

  null_scores_list <- vector("list", n_perms)
  null_assignments_list <- vector("list", n_perms)
  perm_maps <- vector("list", n_perms)

  for (i in 1:n_perms) {
    if (i %% 10 == 0) message("Running permutation ", i, "/", n_perms)

    # Create permutation map
    perm_map <- make_perm_map(gene_stats, mode = mode)
    perm_maps[[i]] <- perm_map

    # Apply permutation to expression matrix
    expr_perm <- expr_mat
    rownames(expr_perm) <- perm_map[rownames(expr_mat)]

    # Run scType on permuted data
    null_scores <- sctype_score(
      scRNAseqData = expr_perm,
      scaled = TRUE,
      gs = gs,
      gs2 = gs2,
      gene_names_to_uppercase = FALSE
    )

    # Convert to long format
    null_scores_dt <- as.data.table(as.matrix(null_scores), keep.rownames = "cell_type")
    null_scores_dt <- melt(null_scores_dt, id.vars = "cell_type",
                          variable.name = "cell", value.name = "score")
    null_scores_dt[, cell := as.character(cell)]

    # Get assignments
    null_assignments <- null_scores_dt[, {
      ordered <- .SD[order(-score)]
      .(top1_type = ordered$cell_type[1],
        top1_score = ordered$score[1],
        top2_type = ordered$cell_type[2],
        top2_score = ordered$score[2])
    }, by = cell]

    null_scores_list[[i]] <- null_scores
    null_assignments_list[[i]] <- null_assignments
  }

  list(
    null_scores = null_scores_list,
    null_assignments = null_assignments_list,
    permutation_maps = perm_maps
  )
}