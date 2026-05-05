# Title: make_entropy_plots.R
# Description: This script calculates and visualizes entropy distributions
#              for different clusters (unintegrated and integrated) in a
#              Seurat object. It generates box plots and histograms comparing
#              entropy values for both 'sample' and 'experiment' conditions
#              across different cluster types.
#
# Author: David T. Severson
# Date: March 2025


# Prepare the data for four panels: entropy for sample and experiment, for both unintegrated and integrated clusters
entropy_data_long <- melt(combined_entropy_data, 
                          id.vars = c("unintegrated_clusters", "integrated.rpca_clusters", "Type"), 
                          variable.name = "Entropy_Type", 
                          value.name = "Entropy")

# Add Cluster_Type based on the Type column in the data (already distinguishes Unintegrated vs Integrated)
entropy_data_long$Cluster_Type <- entropy_data_long$Type

# Plotting the four panels (original entropies for sample and experiment, for both unintegrated and integrated clusters)
ggplot(entropy_data_long, aes(x = Entropy, fill = Entropy_Type)) +
  geom_histogram(position = "dodge", bins = 20, alpha = 0.6, color = "black") +
  facet_wrap(~ Cluster_Type + Entropy_Type) +  # Four panels: Unintegrated/Integrated and Sample/Experiment
  labs(title = "Entropy Distributions for Sample and Experiment", 
       x = "Entropy", y = "Count") +
  theme(legend.position = "top", strip.text = element_text(size = 10))
ggsave(file.path(qc_plot_dir, "entropy_histograms.png"))


# First, ensure that `combined_entropy_data` contains `entropy_sample`, `entropy_experiment`, and `Entropy_Diff` fields
combined_entropy_data$Entropy_Diff <- combined_entropy_data$entropy_sample - combined_entropy_data$entropy_experiment

# Reshape the data into long format with columns for the three distributions we want to compare
entropy_data_long <- melt(combined_entropy_data, 
                          id.vars = c("unintegrated_clusters", "integrated.rpca_clusters", "Type"), 
                          measure.vars = c("entropy_sample", "entropy_experiment", "Entropy_Diff"),
                          variable.name = "Distribution_Type", 
                          value.name = "Entropy")

# Add a new variable that distinguishes between unintegrated and integrated clusters
entropy_data_long$Cluster_Type <- entropy_data_long$Type

# Plotting the box plot to compare the three distributions under the two clustering conditions
unique(entropy_data_long$Distribution_Type)
entropy_data_long[, Distribution_Type := as.character(Distribution_Type)]
entropy_data_long[, Distribution_Type := 
    fifelse(Distribution_Type == "entropy_sample", "Sample", 
    fifelse(Distribution_Type == "entropy_experiment", "Experiment", 
    fifelse(Distribution_Type == "Entropy_Diff", "Entropy delta", 
    Distribution_Type)))]
entropy_data_long[, Distribution_Type := factor(Distribution_Type, 
    levels = c("Sample", "Experiment", "Entropy delta"))]
ggplot(entropy_data_long, aes(x = Cluster_Type, y = Entropy, fill = Cluster_Type)) +
  geom_boxplot(outlier.colour = "red", outlier.size = 2) +
  facet_wrap(~ Distribution_Type) +  # Separate the plots for Unintegrated and Integrated
  labs(title = "Comparison of Entropy Distributions under Unintegrated and Integrated Clustering", 
       x = "", 
       y = "Entropy") +
  theme(legend.position = "top", axis.text.x = element_text(angle=90, hjust=1, 
  vjust=0.5)) +
  scale_fill_manual(values = c("skyblue", "salmon")) 
ggsave(file.path(qc_plot_dir, "entropy_boxplots.png"))


# Reshape the data.table to have each row as a cluster with entropy values (sample, experiment, and diff)
final_entropy_table.dt <- melt(combined_entropy_data, 
                               id.vars = c("unintegrated_clusters", "integrated.rpca_clusters", "Type"), 
                               measure.vars = c("entropy_sample", "entropy_experiment"),
                               variable.name = "Entropy_Type", 
                               value.name = "Entropy")

# Create a single 'Cluster' column by combining 'unintegrated_clusters' and 'integrated.rpca_clusters'
final_entropy_table.dt[, Cluster := ifelse(!is.na(unintegrated_clusters), as.character(unintegrated_clusters), as.character(integrated.rpca_clusters))]

# Drop the old cluster columns (unintegrated_clusters and integrated.rpca_clusters)
final_entropy_table.dt[, c("unintegrated_clusters", "integrated.rpca_clusters") := NULL]

# Step 1: Cast the table so that entropy_sample and entropy_experiment are in separate columns
final_entropy_table.dt <- dcast(final_entropy_table.dt, 
                                Cluster + Type ~ Entropy_Type, 
                                value.var = "Entropy")

# Step 2: Recalculate the entropy distance (absolute difference between sample and experiment)
final_entropy_table.dt[, entropy_distance := abs(entropy_sample - entropy_experiment)]

# Step 3: Create a new column 'type_cluster' that pastes 'Cluster' and 'Type' together
final_entropy_table.dt[, type_cluster := paste(Cluster, Type, sep = "_")]

# Optional: Reorder columns for clarity
setcolorder(final_entropy_table.dt, c("type_cluster", "Cluster", "Type", 
                        "entropy_sample", "entropy_experiment", "entropy_distance"))

# Save the result as a data.table object
final_entropy_table.dt
write.table(final_entropy_table.dt, file.path(qc_plot_dir, "entropy_table.txt"), 
    sep="\t", quote=FALSE, col.names = T, row.names = F)
