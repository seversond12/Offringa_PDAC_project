# MASTER PIPELINE: Offringa PDAC Xenium Analysis
# Author: David Severson
# Purpose: High-level orchestrator for the complete analysis workflow
# Date: 2025-12-05

# =============================================================================
# SETUP AND CONFIGURATION
# =============================================================================

# Load configuration and dependencies
source("00_config/paths.R")
source("00_config/parameters.R")
source("00_config/theme.R")

# Load required libraries
library(Seurat)
library(data.table)
library(ggplot2)
library(patchwork)
library(mclust)

# Set random seed for reproducibility
set.seed(RANDOM_SEED)

message("Starting Offringa PDAC analysis pipeline...")
message("Working directory: ", getwd())

# =============================================================================
# STEP 1: DATA LOADING
# =============================================================================

message("\n=== STEP 1: Loading Xenium Data ===")

# Load data loading functions
source("01_data_loading/load_xenium.R")
source("01_data_loading/preprocess_xenium.R")

# Load cellular and nuclear data
message("Loading cellular data...")
seurat_cellular <- load_xenium_data(
  data_type = "cellular",
  assay_name = DEFAULT_ASSAY
)

message("Loading nuclear data...")
seurat_nuclear <- load_xenium_data(
  data_type = "nuclear",
  assay_name = DEFAULT_ASSAY
)

# Generate QC plots
message("Generating QC plots...")

# Source visualization functions
source("02_reference_data/color_palettes.R")
source("05_visualization/visualization_functions.R")

cellular_qc_plots <- plot_qc_metrics(seurat_cellular, "cellular")
nuclear_qc_plots <- plot_qc_metrics(seurat_nuclear, "nuclear")

# =============================================================================
# STEP 2: NORMALIZATION AND PREPROCESSING
# =============================================================================

message("\n=== STEP 2: Normalization and Preprocessing ===")

# Load preprocessing functions
source("01_data_loading/preprocess_xenium.R")

# Normalize and preprocess cellular data
message("Preprocessing cellular data...")
seurat_cellular <- preprocess_xenium_data(
  seurat_obj = seurat_cellular,
  data_type = "cellular"
)

# Normalize and preprocess nuclear data
message("Preprocessing nuclear data...")
seurat_nuclear <- preprocess_xenium_data(
  seurat_obj = seurat_nuclear,
  data_type = "nuclear"
)

# Generate preprocessing QC plots
message("Generating preprocessing QC plots...")
cellular_preprocessing_plots <- plot_preprocessing_qc(seurat_cellular, "cellular")
nuclear_preprocessing_plots <- plot_preprocessing_qc(seurat_nuclear, "nuclear")

# =============================================================================
# STEP 3: CLUSTERING
# =============================================================================

message("\n=== STEP 3: Clustering ===")

# Load clustering functions
source("04_clustering/optimize_clusters.R")
source("04_clustering/validate_clustering.R")

# Perform multi-resolution clustering on cellular data
message("Performing multi-resolution clustering on cellular data...")
seurat_cellular <- multi_resolution_clustering(
  seurat_obj = seurat_cellular,
  resolutions = CLUSTERING_RESOLUTIONS,
  reduction = CLUSTERING_REDUCTION,
  dims = CLUSTERING_DIMS,
  k = CLUSTERING_K
)

# Perform multi-resolution clustering on nuclear data
message("Performing multi-resolution clustering on nuclear data...")
seurat_nuclear <- multi_resolution_clustering(
  seurat_obj = seurat_nuclear,
  resolutions = CLUSTERING_RESOLUTIONS,
  reduction = CLUSTERING_REDUCTION,
  dims = CLUSTERING_DIMS,
  k = CLUSTERING_K
)

# Generate clustering QC plots
message("Generating clustering QC plots...")
cellular_clustering_plots <- plot_clustering_qc(seurat_cellular, "cellular")
nuclear_clustering_plots <- plot_clustering_qc(seurat_nuclear, "nuclear")

# =============================================================================
# STEP 4: CELL TYPE ASSIGNMENT
# =============================================================================

message("\n=== STEP 4: Cell Type Assignment ===")

# Load cell typing functions
source("03_cell_typing/sctype_wrapper.R")
source("03_cell_typing/assign_cell_types.R")
source("03_cell_typing/score_metrics.R")

# Load scType signatures
sctype_sigs <- load_sctype_signatures(file.path(DIRS$work, "Offringa_sctype_120825.txt"))

# Assign cell types to cellular data (now applied to clustered data)
message("Assigning cell types to cellular data...")
cellular_results <- assign_cell_types(
  seurat_obj = seurat_cellular,
  gene_signatures = sctype_sigs,
  score_threshold = DEFAULT_UNCLASSIFIED_THRESHOLD,
  run_null = TRUE,  # Enable null distribution simulation
  n_perms = 100
)

seurat_cellular <- cellular_results$seurat

# Assign cell types to nuclear data (now applied to clustered data)
message("Assigning cell types to nuclear data...")
nuclear_results <- assign_cell_types(
  seurat_obj = seurat_nuclear,
  gene_signatures = sctype_sigs,
  score_threshold = DEFAULT_UNCLASSIFIED_THRESHOLD,
  run_null = FALSE  # Skip null simulation for nuclear (optional)
)

seurat_nuclear <- nuclear_results$seurat

# Generate cluster-celltype interaction plots
message("Generating cluster-celltype interaction plots...")
cellular_interaction_plots <- plot_cluster_celltype_interactions(seurat_cellular, "cellular")
nuclear_interaction_plots <- plot_cluster_celltype_interactions(seurat_nuclear, "nuclear")

# Generate UMAP visualizations
message("Generating UMAP visualizations...")
cellular_umap_plots <- plot_umap_visualizations(seurat_cellular, "cellular")
nuclear_umap_plots <- plot_umap_visualizations(seurat_nuclear, "nuclear")

# =============================================================================
# 06. ANALYSIS
# =============================================================================

message("Performing downstream analysis...")

# Source analysis functions
source("03_cell_typing/score_metrics.R")
source("06_analysis/analysis_functions.R")

# Generate comprehensive analysis reports
message("Generating analysis reports...")
cellular_analysis <- generate_analysis_report(seurat_cellular, DIRS$results, "cellular")
nuclear_analysis <- generate_analysis_report(seurat_nuclear, DIRS$results, "nuclear")

# =============================================================================
# 07. SAVE RESULTS
# =============================================================================

message("Saving final results...")

# Save processed Seurat objects
saveRDS(seurat_cellular, file.path(DIRS$processed, "seurat_cellular_processed.rds"))
saveRDS(seurat_nuclear, file.path(DIRS$processed, "seurat_nuclear_processed.rds"))

message("Pipeline completed successfully!")
message("Results saved to: ", DIRS$results)
message("Processed data saved to: ", DIRS$processed)
# STEP 5: CLUSTERING VALIDATION AND ANALYSIS
# =============================================================================

message("\n=== STEP 5: Clustering Validation and Analysis ===")

# Validate clustering quality using cell type labels
message("Validating clustering quality...")
clustering_validation <- validate_clustering(
  seurat_obj = seurat_cellular,
  reference_col = "cell.class.final",
  resolutions = CLUSTERING_RESOLUTIONS
)

# =============================================================================
# STEP 6: THRESHOLD OPTIMIZATION
# =============================================================================

message("\n=== STEP 6: Unclassified Threshold Optimization ===")

# Load threshold tuning functions
source("03_cell_typing/score_metrics.R")

# Optimize unclassified threshold using cluster information
message("Optimizing unclassified cell threshold...")
threshold_results <- purity_entropy_vs_threshold(
  seurat_obj = seurat_cellular,
  score_col = "sctype_score",
  cluster_col = paste0("integrated.rpca_clusters_", DEFAULT_CLUSTERING_RESOLUTION),
  thresholds = SCORE_THRESHOLDS
)

# Find optimal threshold
optimal_threshold <- find_optimal_threshold(threshold_results, method = "max_purity_weighted")
message("Optimal threshold: ", optimal_threshold)

# Apply optimal threshold
seurat_cellular <- assign_unclassified(
  seurat_obj = seurat_cellular,
  score_col = "sctype_score",
  threshold = optimal_threshold
)

# Generate threshold optimization plots
threshold_plots <- plot_threshold_optimization(threshold_results, optimal_threshold)
ggsave(
  file.path(DIRS$results, "threshold_optimization_purity_entropy.png"),
  threshold_plots$purity_entropy,
  width = 8, height = 6
)
ggsave(
  file.path(DIRS$results, "threshold_optimization_rates.png"),
  threshold_plots$classification_rate,
  width = 8, height = 6
)

# =============================================================================
# STEP 5: ANALYSIS AND VISUALIZATION
# =============================================================================

message("\n=== STEP 5: Analysis and Visualization ===")

# Analysis functions already sourced above

# Calculate entropy metrics for cellular data
message("Calculating sample/experiment entropy for cellular data...")
cellular_entropy <- calculate_sample_entropy(seurat_cellular, "sample", "celltype_short")
cellular_experiment_entropy <- calculate_experiment_entropy(seurat_cellular, "sample", "celltype_short")

# Calculate entropy metrics for nuclear data
message("Calculating sample/experiment entropy for nuclear data...")
nuclear_entropy <- calculate_sample_entropy(seurat_nuclear, "sample", "nucclass")
nuclear_experiment_entropy <- calculate_experiment_entropy(seurat_nuclear, "sample", "nucclass")

# Generate entropy plots (using general plotting functions)
message("Generating entropy distribution plots...")
# Note: Specific entropy plotting functions can be added to visualization_functions.R if needed

# Save plots
ggsave(
  file.path(DIRS$results, ENTROPY_HISTOGRAMS_PLOT),
  entropy_plots$histogram,
  width = 12, height = 8
)

ggsave(
  file.path(DIRS$results, ENTROPY_BOXPLOTS_PLOT),
  entropy_plots$boxplot,
  width = 10, height = 6
)

# =============================================================================
# STEP 6: SAVE RESULTS
# =============================================================================

message("\n=== STEP 6: Saving Results ===")

# Save processed Seurat objects
message("Saving processed Seurat objects...")
saveRDS(seurat_cellular, file.path(DIRS$results, "Offringa_scTyped_cellular.rds"))
saveRDS(seurat_nuclear, file.path(DIRS$results, "Offringa_scTyped_nuclear.rds"))

# Save cell typing results
saveRDS(cellular_results, file.path(DIRS$results, "cellular_cell_typing_results.rds"))
saveRDS(nuclear_results, file.path(DIRS$results, "nuclear_cell_typing_results.rds"))

# Save threshold optimization results
saveRDS(threshold_results, file.path(DIRS$results, "threshold_optimization_results.rds"))
fwrite(threshold_results$summary, file.path(DIRS$results, "threshold_summary.tsv"), sep = "\t")

# Save entropy data
fwrite(entropy_data, file.path(DIRS$results, ENTROPY_DATA_FILE))

# Save clustering validation results
fwrite(clustering_validation$summary, file.path(DIRS$results, ARI_SUMMARY_FILE))

message("Pipeline completed successfully!")
message("Results saved to: ", DIRS$results)

# =============================================================================
# OPTIONAL: ADDITIONAL ANALYSES
# =============================================================================

# Uncomment to run additional analyses as needed

# # Analyze permutation results
# source("06_analysis/analyze_permutations.R")
# perm_results <- combine_sctype_perms()
# saveRDS(perm_results, file.path(DIRS$results, "combined_permutation_results.rds"))

# # Generate additional visualizations
# source("05_visualization/plot_cell_type_assignments.R")
# cell_type_plots <- plot_cell_type_umaps(seurat_cellular)
# ggsave(file.path(DIRS$results, "cell_type_umaps.png"), cell_type_plots, width = 16, height = 12)

message("\n=== Pipeline Complete ===")
message("All results saved. Check the results directory for outputs.")