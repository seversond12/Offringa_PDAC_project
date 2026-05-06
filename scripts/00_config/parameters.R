# Global parameters for Offringa PDAC analysis
# Centralize all constants, thresholds, and configuration values here

# Patient information
PATIENT_IDS <- c("309", "249")
PATIENT_COLORS <- c("309" = "green4", "249" = "purple3")

# Clustering parameters
CLUSTERING_RESOLUTIONS <- c(0.6, 1.2, 1.8, 2.4, 3.0, 3.6, 4.8, 6.4)
DEFAULT_CLUSTERING_RESOLUTION <- 0.6
CLUSTERING_DIMS <- 1:50
CLUSTERING_K <- 30
CLUSTERING_REDUCTION <- "integrated.rpca"

# Cell typing parameters
SCORE_THRESHOLDS <- seq(1, 4, by = 0.1)
DEFAULT_UNCLASSIFIED_THRESHOLD <- 1.3
ENTROPY_BASE <- 2

# Data types
DATA_TYPES <- c("cellular", "nuclear")

# Cell type signature levels
SIGNATURE_LEVELS <- c("long", "short", "cellular")

# File patterns
XENIUM_FILE_PATTERN <- "transcripts\\.parquet$"
SCTYPE_PERM_PATTERN <- "sctype_null_perm_.*\\.rds$"

# Output file names
CELL_TYPE_SCORES_FILE <- "Offringa_scType_scores_nuclear.txt"
ENTROPY_DATA_FILE <- "combined_entropy_data"
ARI_SUMMARY_FILE <- "cellular_ARI_summary.tsv"
UNCLASSIFIED_THRESHOLD_PLOT <- "FigS2_Offringa_unclassified_threshold_cluster_metrics.png"
ENTROPY_HISTOGRAMS_PLOT <- "entropy_histograms.png"
ENTROPY_BOXPLOTS_PLOT <- "entropy_boxplots.png"
ARI_PLOT <- "ARI_byintegratedclustering_res_cellular.png"

# Seurat assay name
DEFAULT_ASSAY <- "RNA"

# QC filtering parameters
MIN_GENES <- 25      # Minimum genes expressed per cell
MAX_GENES <- Inf     # Maximum genes expressed per cell
MIN_COUNTS <- 25     # Minimum UMI counts per cell
MAX_COUNTS <- Inf    # Maximum UMI counts per cell

# Random seed for reproducibility
RANDOM_SEED <- 42