# ===========================================================
# Script: calculate_sample_experiment_entropy.R
# Author: David T. Severson
# Disclaimer: This script was generated with the help of ChatGPT (OpenAI).
# Purpose: This script calculates Shannon entropy for Seurat clustering fields (`unintegrated_clusters` and `integrated.rpca_clusters`)
#          with respect to the `sample` and `experiment` metadata. The entropy for each cluster is calculated, and the differences
#          between `sample` and `experiment` entropy are also computed. Results are prepared in a data.table format suitable for 
#          generating histograms to assess cluster entropy distributions.
# 
# Dependencies:
# - Seurat: Used for Seurat object handling.
# - data.table: Used for efficient data manipulation.
# - ggplot2: Used for data visualization.
# - EntropyEstimation: (optional) Used for entropy calculations.
#
# Usage:
# 1. Run this script in R with an existing Seurat object (`combined_seurat`).
# 2. This script will calculate the entropy for both `unintegrated_clusters` and `integrated.rpca_clusters`.
# 3. It will return a data.table with entropy information and prepare it for plotting histograms.
#
# Notes:
# - Ensure the Seurat object has the necessary metadata fields (`sample`, `experiment`, `unintegrated_clusters`, `integrated.rpca_clusters`).
# ===========================================================

# Libraries
library(Seurat)             # For Seurat object handling
library(data.table)         # For efficient data manipulation
library(ggplot2)            # For data visualization
library(EntropyEstimation)  # For entropy calculation (optional)

# Function to calculate entropy for a given field
calc_entropy <- function(x) {
  # Calculate the probabilities for each unique value
  probs <- table(x) / length(x)
  # Use the Entropy formula
  entropy <- -sum(probs * log(probs))
  return(entropy)
}

# Function to calculate and return the entropy data for both unintegrated and integrated clusterings
calculate_cluster_entropy <- function(seurat_obj) {
  # Convert Seurat metadata to data.table for efficiency
  meta_data <- as.data.table(seurat_obj@meta.data)
  
  # Calculate entropy for unintegrated_clusters
  cluster_entropy_sample_unintegrated <- meta_data[, .(entropy_sample = calc_entropy(sample)), by = unintegrated_clusters]
  cluster_entropy_experiment_unintegrated <- meta_data[, .(entropy_experiment = calc_entropy(experiment)), by = unintegrated_clusters]
  
  # Combine the results for unintegrated_clusters
  entropy_data_unintegrated <- merge(cluster_entropy_sample_unintegrated, cluster_entropy_experiment_unintegrated, by = "unintegrated_clusters")
  
  # Calculate entropy for integrated.rpca_clusters
  cluster_entropy_sample_integrated <- meta_data[, .(entropy_sample = calc_entropy(sample)), by = integrated.rpca_clusters]
  cluster_entropy_experiment_integrated <- meta_data[, .(entropy_experiment = calc_entropy(experiment)), by = integrated.rpca_clusters]
  
  # Combine the results for integrated.rpca_clusters
  entropy_data_integrated <- merge(cluster_entropy_sample_integrated, cluster_entropy_experiment_integrated, by = "integrated.rpca_clusters")
  
  # Combine both unintegrated and integrated entropy data
  entropy_data_unintegrated$Type <- "Unintegrated"
  entropy_data_integrated$Type <- "Integrated"
  
  # Add the cluster information for both types of clustering
  combined_entropy_data <- rbind(entropy_data_unintegrated, entropy_data_integrated, fill = TRUE)
  
  # Calculate the difference in entropy between sample and experiment for each cluster
  combined_entropy_data[, Entropy_Diff := entropy_sample - entropy_experiment]
  
  return(combined_entropy_data)
}

# Example usage of the function:
# Assuming your Seurat object is called `combined_seurat`
combined_entropy_data <- calculate_cluster_entropy(combined_seurat)

# Return the data.table with all the necessary information
head(combined_entropy_data)

# Optionally, you can write the data to a CSV file for further use
# write.csv(combined_entropy_data, "cluster_entropy_data.csv", row.names = FALSE)

# ===========================================================
# End of Script
# ===========================================================
