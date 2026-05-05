#----------------------------------------------------------------------------#
# Script: Offringa_final_celltyping.R
# Author: David T Severson, MD DPhil
# Date:   2025-09-15
# Description: Process Xenium spatial transcriptomics data using Seurat.
#              Handles new .parquet output, extracts gene_expression, builds
#              Seurat object, keeps negative controls separately for QC.
#----------------------------------------------------------------------------#

library(Seurat)
library(arrow)
library(Matrix)
library(ggplot2)
library(data.table)
library(cowplot)
library(devtools)
library(stringi)
library(pheatmap)
library(entropy)
library(mclust)
library(patchwork)  # for combining plots

#Set plot themes
theme_set(theme_cowplot()+
              theme(
                  plot.title = element_text(
                      hjust = 0.5,       # center
                      face = "bold",     # bold
                      size = 16          # bigger font
                  ),
                  axis.title = element_text(size = 14),   # bigger axis labels
                  axis.text  = element_text(size = 12)    # bigger tick labels
              )
)


# Set directories
raw_dir<-"/work/dts32/Offringa_project/rawdata"
work_dir<-"/work/dts32/Offringa_project"
qcplot_dir <- file.path(work_dir, "QC_plots")
res_dir <- file.path(work_dir, "initial_results")
options(future.globals.maxSize = 20 * 1024^3)

# load color scheme
source("Offringa_color_scheme.R")

# load Seurat object and meta.data
combined_seurat<-readRDS(file.path(work_dir, "Offringa_scTyped_seurat_nuclear.rds"))
meta.dt<-data.table(combined_seurat@meta.data, keep.rownames = "cell")

# Redo the integrated clustering with more N
combined_seurat<- FindNeighbors(combined_seurat,
    reduction = "integrated.rpca", dims = 1:50)
colnames(combined_seurat@meta.data)[15]<-"integrated.rpca_clusters_0.6"
combined_seurat<- FindClusters(combined_seurat, 
    resolution = c(1.2), 
    cluster.name="integrated.rpca_clusters_1.2")
saveRDS(combined_seurat, file = file.path(work_dir, "Offringa_scTyped2_seurat_nuclear.rds"))
combined_seurat<- FindClusters(combined_seurat, 
    resolution = c(2.4), 
    cluster.name="integrated.rpca_clusters_2.4")
saveRDS(combined_seurat, file = file.path(work_dir, "Offringa_scTyped2_seurat_nuclear.rds"))
combined_seurat<- FindClusters(combined_seurat, 
                               resolution = c(1.8), 
                               cluster.name="integrated.rpca_clusters_1.8")
saveRDS(combined_seurat, file = file.path(work_dir, "Offringa_scTyped2_seurat_nuclear.rds"))
combined_seurat<- FindClusters(combined_seurat, 
                               resolution = c(3.0), 
                               cluster.name="integrated.rpca_clusters_3.0")
saveRDS(combined_seurat, file = file.path(work_dir, "Offringa_scTyped2_seurat_nuclear.rds"))
combined_seurat<- FindClusters(combined_seurat, 
                               resolution = c(3.6), 
                               cluster.name="integrated.rpca_clusters_3.6")
saveRDS(combined_seurat, file = file.path(work_dir, "Offringa_scTyped2_seurat_nuclear.rds"))
combined_seurat<- FindClusters(combined_seurat, 
                               resolution = c(4.8), 
                               cluster.name="integrated.rpca_clusters_4.8")
saveRDS(combined_seurat, file = file.path(work_dir, "Offringa_scTyped2_seurat_nuclear.rds"))
combined_seurat<- FindClusters(combined_seurat, 
                               resolution = c(6.4), 
                               cluster.name="integrated.rpca_clusters_6.4")
saveRDS(combined_seurat, file = file.path(work_dir, "Offringa_scTyped2_seurat_nuclear.rds"))
combined_seurat<-readRDS(file.path(work_dir, 
    "Offringa_scTyped2_seurat_nuclear.rds"))

combined_seurat@meta.data$cell.class.final<-gsub("cell","Cell",
    combined_seurat@meta.data$cell.class.final)
colnames(combined_seurat@meta.data)<-gsub("integrated.rpca_clusters_3.0",
    "integrated.rpca_clusters_3",colnames(combined_seurat@meta.data))
saveRDS(combined_seurat, file = file.path(work_dir, 
     "Offringa_scTyped3_seurat_nuclear.rds"))

combined_seurat<-readRDS(file.path(work_dir, 
    "Offringa_scTyped3_seurat_nuclear.rds"))


colnames(combined_seurat@meta.data)
resolutions<-c(0.6, 1.2, 1.8, 2.4,3, 3.6, 4.8, 6.4)



combined_seurat[[paste0("integrated.rpca_clusters_", 3)]]
# get cluster assignments
clust_list <- lapply(resolutions, function(r) {
    combined_seurat[[paste0("integrated.rpca_clusters_", r)]][, 1]
})
names(clust_list) <- as.character(resolutions)

# reference clusterings
clust_ref <- clust_list[["0.6"]]   # resolution 0.6
clust_bio <- combined_seurat$cell.class.final

# compute ARI
ari_dt <- data.table(
    resolution = resolutions,
    ARI_vs_0.6 = sapply(clust_list, function(cl) adjustedRandIndex(clust_ref, cl)),
    ARI_vs_cellclass = sapply(clust_list, function(cl) adjustedRandIndex(clust_bio, cl))
)

# reshape for plotting
ari_long <- melt(ari_dt, id.vars = "resolution",
                 variable.name = "comparison", value.name = "ARI")

# clean labels
ari_long[, comparison := fifelse(comparison == "ARI_vs_0.6", "vs 0.6", "vs cell.class.final")]

# plot
ggplot(ari_long, aes(x = resolution, y = ARI, color = comparison)) +
    geom_line(size = 1.2) +
    geom_point(size = 2) +
    labs(x = "Resolution", y = "Adjusted Rand Index", color = "Comparison") +
    theme_minimal(base_size = 14)
ggsave(file = file.path(res_dir, 
    "ARI_byintegratedclustering_res_nuclear.png"),width=6, height = 6)

ari_long$dataset<-"nuclear"
ari_nuclear.dt<-copy(ari_long)
ari_nuclear.dt<-ari_nuclear.dt[comparison=="vs cell.class.final"]
write.table(ari_nuclear.dt, quote=F, col.names = T, row.names=F, sep="\t",
            file=file.path(res_dir, "nuclear_ARI_summary.tsv"))

# Patient cluster UMAP comparisons
p1 <- DimPlot(
    combined_seurat,
    reduction = "umap.unintegrated",
    group.by = "unintegrated_clusters",
    shuffle=TRUE, label.size = 3,
    label=TRUE, label.box = TRUE
) + ggtitle("Unintegrated UMAP")+guides(color="none")+xlab("Dim. 1")+
    ylab("Dim. 2")
p2 <- DimPlot(
    combined_seurat,
    reduction = "umap.integrated.rpca",
    group.by = "integrated.rpca_clusters_0.6",
    shuffle=TRUE, label.size = 3,
    label=TRUE, label.box = TRUE
) + ggtitle("Integrated UMAP")+guides(color="none")+xlab("Dim. 1")+
    ylab("Dim. 2")
p1 + p2
ggsave(file = file.path(res_dir, 
    "UMAP_comparisons_byintegrationchoce_nuclear.png"),width=12, height = 8)




#Compare cell class UMAP of two approaches
p1 <- DimPlot(
    combined_seurat,
    reduction = "umap.integrated.rpca",
    group.by = "integrated.rpca_clusters_0.6",
    #  cols = cellclass_cols,
    shuffle=TRUE, label.size = 3,
    label=TRUE, label.box = TRUE,
) + ggtitle("Integrated UMAP - 0.6")+guides(color="none")+xlab("Dim. 1")+
    ylab("Dim. 2")
p2 <- DimPlot(
    combined_seurat,
    reduction = "umap.integrated.rpca",
    group.by = "integrated.rpca_clusters_1.2",
  #  cols = cellclass_cols,
    shuffle=TRUE, label.size = 3,
    label=TRUE, label.box = TRUE,
) + ggtitle("Integrated UMAP - 1.2")+guides(color="none")+xlab("Dim. 1")+
    ylab("Dim. 2")
p3 <- DimPlot(
    combined_seurat,
    reduction = "umap.integrated.rpca",
    group.by = "integrated.rpca_clusters_1.8",
#    cols = cellclass_cols,
    shuffle=TRUE, label.size = 3,
    label=TRUE, label.box = TRUE,
) + ggtitle("Integrated UMAP - 1.8")+guides(color="none")+xlab("Dim. 1")+
    ylab("Dim. 2")
p4 <- DimPlot(
    combined_seurat,
    reduction = "umap.integrated.rpca",
    group.by = "integrated.rpca_clusters_2.4",
#    cols = cellclass_cols,
    shuffle=TRUE, label.size = 3,
    label=TRUE, label.box = TRUE,
) + ggtitle("Integrated UMAP - 2.4")+guides(color="none")+xlab("Dim. 1")+
    ylab("Dim. 2")
p1 + p2+ p3+p4
ggsave(file = file.path(res_dir, 
    "UMAP_comparisons_integretated0.6_1.2_1.8_2.4_nuclear.png"),width=12, height = 12)


p5 <- DimPlot(
    combined_seurat,
    reduction = "umap.integrated.rpca",
    group.by = "integrated.rpca_clusters_3",
    #    cols = cellclass_cols,
    shuffle=TRUE, label.size = 3,
    label=TRUE, label.box = TRUE,
) + ggtitle("Integrated UMAP - 3.0")+guides(color="none")+xlab("Dim. 1")+
    ylab("Dim. 2")
p6 <- DimPlot(
    combined_seurat,
    reduction = "umap.integrated.rpca",
    group.by = "integrated.rpca_clusters_3.6",
    #    cols = cellclass_cols,
    shuffle=TRUE, label.size = 3,
    label=TRUE, label.box = TRUE,
) + ggtitle("Integrated UMAP - 3.6")+guides(color="none")+xlab("Dim. 1")+
    ylab("Dim. 2")
p7 <- DimPlot(
    combined_seurat,
    reduction = "umap.integrated.rpca",
    group.by = "integrated.rpca_clusters_4.8",
    #    cols = cellclass_cols,
    shuffle=TRUE, label.size = 3,
    label=TRUE, label.box = TRUE,
) + ggtitle("Integrated UMAP - 4.8")+guides(color="none")+xlab("Dim. 1")+
    ylab("Dim. 2")
p4+p5+p6+p7
p8 <- DimPlot(
    combined_seurat,
    reduction = "umap.integrated.rpca",
    group.by = "integrated.rpca_clusters_6.4",
    #    cols = cellclass_cols,
    shuffle=TRUE, label.size = 3,
    label=TRUE, label.box = TRUE,
) + ggtitle("Integrated UMAP - 6.4")+guides(color="none")+xlab("Dim. 1")+
    ylab("Dim. 2")
p4+p6+p7+p8
ggsave(file = file.path(res_dir, 
    "UMAP_comparisons_integretated2.4_3.6_4.8_6.4_nuclear.png"),width=12, height = 12)


# Patient UMAP comparisons
p1 <- DimPlot(
    combined_seurat,
    reduction = "umap.unintegrated",
    group.by = "patient",
    shuffle=TRUE, label.size = 3,
    label=TRUE, label.box = TRUE
) + ggtitle("Unintegrated UMAP")+guides(color="none")+xlab("Dim. 1")+
    ylab("Dim. 2")
p2 <- DimPlot(
    combined_seurat,
    reduction = "umap.integrated.rpca",
    group.by = "patient",
    shuffle=TRUE, label.size = 3,
    label=TRUE, label.box = TRUE
) + ggtitle("Integrated UMAP")+guides(color="none")+xlab("Dim. 1")+
    ylab("Dim. 2")
p1 + p2
ggsave(file = file.path(res_dir, 
    "UMAP_integrationcomparisons_bypatient_nuclear.png"),width=12, height = 8)



#Compare entropy of two approaches
meta.dt<-data.table(combined_seurat@meta.data)
meta.dt[, unintegrated_clusters := factor(unintegrated_clusters, 
    levels = sort(unique(as.integer(as.character(unintegrated_clusters)))))]
meta.dt[, integrated.rpca_clusters_0.6 := factor(integrated.rpca_clusters_0.6, 
    levels = sort(unique(as.integer(as.character(integrated.rpca_clusters_0.6)))))]
meta.dt[, integrated.rpca_clusters_1.2 := factor(integrated.rpca_clusters_1.2, 
   levels = sort(unique(as.integer(as.character(integrated.rpca_clusters_1.2)))))]
meta.dt[, integrated.rpca_clusters_1.8 := factor(integrated.rpca_clusters_1.8, 
levels = sort(unique(as.integer(as.character(integrated.rpca_clusters_1.8)))))]
meta.dt[, integrated.rpca_clusters_2.4 := factor(integrated.rpca_clusters_2.4, 
    levels = sort(unique(as.integer(as.character(integrated.rpca_clusters_2.4)))))]
meta.dt[, integrated.rpca_clusters_3 := factor(integrated.rpca_clusters_3, 
    levels = sort(unique(as.integer(as.character(integrated.rpca_clusters_3)))))]
meta.dt[, integrated.rpca_clusters_3.6 := factor(integrated.rpca_clusters_3.6, 
    levels = sort(unique(as.integer(as.character(integrated.rpca_clusters_3.6)))))]
meta.dt[, integrated.rpca_clusters_4.8 := factor(integrated.rpca_clusters_4.8, 
    levels = sort(unique(as.integer(as.character(integrated.rpca_clusters_4.8)))))]
meta.dt[, integrated.rpca_clusters_6.4 := factor(integrated.rpca_clusters_6.4, 
    levels = sort(unique(as.integer(as.character(integrated.rpca_clusters_6.4)))))]


p2 <- ggplot(meta.dt, aes(x = integrated.rpca_clusters_0.6, fill = cell.class.final)) +
    geom_bar(color = "grey35") +
    scale_fill_manual(values = cellclass_cols, name="") +
    labs(title = "Integrated Clusters - 0.6", x = "Cluster", y = "") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
p3<- ggplot(meta.dt, aes(x = integrated.rpca_clusters_1.2, fill = cell.class.final)) +
    geom_bar(color = "grey35") +
    scale_fill_manual(values = cellclass_cols, name="") +
    labs(title = "Integrated Clusters - 1.2", x = "Cluster", y = "") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
p4 <- ggplot(meta.dt, aes(x = integrated.rpca_clusters_2.4, fill = cell.class.final)) +
    geom_bar(color = "grey35") +
    scale_fill_manual(values = cellclass_cols, name="") +
    labs(title = "Integrated Clusters - 1.8", x = "Cluster", y = "") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
p1 <- ggplot(meta.dt, aes(x = integrated.rpca_clusters_2.4, fill = cell.class.final)) +
    geom_bar(color = "grey35") +
    scale_fill_manual(values = cellclass_cols, name="") +
    labs(title = "Integrated Clusters - 2.4", x = "Cluster", y = "") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
combined_plot <- p2 +p3+p4+p1+ plot_layout(ncol = 2, guides = "collect")
combined_plot & theme(legend.position = "bottom", , legend.text = element_text(size=6))
ggsave(file = file.path(res_dir, 
    "Cluster_bycellclass_0.6_1.2_1.8_2.4_nuclear.png"),width=15, height = 12)




p2 <- ggplot(meta.dt, aes(x = integrated.rpca_clusters_2.4, fill = cell.class.final)) +
    geom_bar(color = "grey35") +
    scale_fill_manual(values = cellclass_cols, name="") +
    labs(title = "Integrated Clusters - 2.4", x = "Cluster", y = "") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
p3<- ggplot(meta.dt, aes(x = integrated.rpca_clusters_3, fill = cell.class.final)) +
    geom_bar(color = "grey35") +
    scale_fill_manual(values = cellclass_cols, name="") +
    labs(title = "Integrated Clusters - 3.0", x = "Cluster", y = "") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
p4 <- ggplot(meta.dt, aes(x = integrated.rpca_clusters_3.6, fill = cell.class.final)) +
    geom_bar(color = "grey35") +
    scale_fill_manual(values = cellclass_cols, name="") +
    labs(title = "Integrated Clusters - 3.6", x = "Cluster", y = "") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
p1 <- ggplot(meta.dt, aes(x = integrated.rpca_clusters_4.8, fill = cell.class.final)) +
    geom_bar(color = "grey35") +
    scale_fill_manual(values = cellclass_cols, name="") +
    labs(title = "Integrated Clusters - 4.8", x = "Cluster", y = "") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
combined_plot <- p2 +p3+p4+p1+ plot_layout(ncol = 2, guides = "collect")
combined_plot & theme(legend.position = "bottom", , legend.text = element_text(size=6))
ggsave(file = file.path(res_dir, 
    "Cluster_bycellclass_2.4_3.0_3.6_4.8_nuclear.png"),width=15, height = 12)

p1 <- ggplot(meta.dt, aes(x = integrated.rpca_clusters_2.4, fill = cell.class.final)) +
    geom_bar(color = "grey35") +
    scale_fill_manual(values = cellclass_cols, name="") +
    labs(title = "Integrated Clusters - 2.4", x = "Cluster", y = "") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size=5))
p2 <- ggplot(meta.dt, aes(x = integrated.rpca_clusters_3.6, fill = cell.class.final)) +
    geom_bar(color = "grey35") +
    scale_fill_manual(values = cellclass_cols, name="") +
    labs(title = "Integrated Clusters - 3.6", x = "Cluster", y = "") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size=5))
p3<- ggplot(meta.dt, aes(x = integrated.rpca_clusters_4.8, fill = cell.class.final)) +
    geom_bar(color = "grey35") +
    scale_fill_manual(values = cellclass_cols, name="") +
    labs(title = "Integrated Clusters - 4.8", x = "Cluster", y = "") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size=5))
p4 <- ggplot(meta.dt, aes(x = integrated.rpca_clusters_6.4, fill = cell.class.final)) +
    geom_bar(color = "grey35") +
    scale_fill_manual(values = cellclass_cols, name="") +
    labs(title = "Integrated Clusters - 6.4", x = "Cluster", y = "") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size=5))
combined_plot <- p1 + p2 +p3+p4+ plot_layout(ncol = 2, guides = "collect")
combined_plot & theme(legend.position = "bottom", , legend.text = element_text(size=6))
ggsave(file = file.path(res_dir, 
    "Cluster_bycellclass_2.4_3.6_4.8_6.4_nuclear.png"),width=15, height = 12)





## explore the clusterings

# Assuming combined_seurat@meta.data is already a data.table or can be converted:
meta.dt <- as.data.table(combined_seurat@meta.data)

# Define your clustering columns of interest
clustering_vars <- grep("^integrated\\.rpca_clusters_", colnames(meta.dt), value = TRUE)

# Compute entropy and per-cluster metrics
entropy_summary.dt <- rbindlist(lapply(clustering_vars, function(clust_col) {
    
    # Calculate composition per cluster
    comp.dt <- meta.dt[, .N, by = .(cluster = get(clust_col), cell.class.final)]
    comp.dt[, frac := N / sum(N), by = cluster]
    
    # Entropy and purity per cluster
    ent.dt <- comp.dt[, .(
        entropy = -sum(frac * log2(frac)),
        max_frac = max(frac),
        dominant_class = cell.class.final[which.max(frac)]
    ), by = cluster]
    
    # Add mean UMI and mean features from the same metadata
    umi_gene.dt <- meta.dt[, .(
        mean_UMI = mean(nCount_SCT),
        mean_genes = mean(nFeature_SCT)
    ), by = get(clust_col)]
    
    setnames(umi_gene.dt, "get", "cluster")
    
    # Merge entropy with UMI/gene data
    ent.dt <- merge(ent.dt, umi_gene.dt, by = "cluster")
    
    # Annotate which clustering it came from
    ent.dt[, clustering := clust_col]
    
    return(ent.dt)
}))


entropy_summary.dt[is.na(dominant_class),]

ggplot(entropy_summary.dt, aes(x=clustering, y=entropy))+geom_boxplot()+
    geom_jitter(aes(color=dominant_class))+scale_color_manual(values=cellclass_cols)+
    theme(axis.text.x = element_text(angle=90, hjust=0.5, vjust=0.5))+ylab("Entropy")+
    xlab("")
ggsave(file = file.path(res_dir, 
    "entropy_byresanddomcelltype_boxplot_nuclear.png"),width=10, height = 10)
ggplot(entropy_summary.dt, aes(x=clustering, y=max_frac))+geom_boxplot()+
    geom_jitter(aes(color=dominant_class))+
   scale_color_manual(values=cellclass_cols)+
      theme(axis.text.x = element_text(angle=90, hjust=0.5, vjust=0.5))+ylab("Purity")+
    xlab("")
ggsave(file = file.path(res_dir, 
    "purity_byresanddomcelltype_boxplot_nuclear.png"),width=10, height = 10)

entropy_summary.dt[,clustering2:=gsub("integrated.rpca_clusters_","", clustering )]
ggplot(entropy_summary.dt, aes(x=max_frac, y=mean_UMI))+geom_point(aes(color=clustering2))+
    ylab("Mean UMI detected")+xlab("Purity")
ggsave(file = file.path(res_dir, 
    "purity_vs_UMIs_scatterplot_nuclear.png"),width=8, height = 8)
ggplot(entropy_summary.dt, aes(x=max_frac, y=mean_genes))+geom_point(aes(color=clustering2))+
    ylab("Mean genes detected")+xlab("Purity")
ggsave(file = file.path(res_dir, 
    "purity_vs_expgenes_scatterplot_nuclear.png"),width=8, height = 8)
ggplot(entropy_summary.dt, aes(x=entropy, y=mean_UMI))+geom_point(aes(color=clustering2))+
    ylab("Mean UMI detected")+xlab("Entropy")
ggsave(file = file.path(res_dir, 
    "entropy_vs_UMIs_scatterplot_nuclear.png"),width=8, height = 8)
ggplot(entropy_summary.dt, aes(x=entropy, y=mean_genes))+geom_point(aes(color=clustering2))+
    ylab("Mean genes detected")+xlab("Entropy")
ggsave(file = file.path(res_dir, 
    "entropy_vs_expgenes_scatterplot_nuclear.png"),width=8, height = 8)


# 1️⃣ Create quartile bins for entropy and purity
entropy_summary.dt[, entropy_quartile := cut(entropy,
    breaks = quantile(entropy, probs = seq(0, 1, 0.25), na.rm = TRUE),
    include.lowest = TRUE, labels = paste0("Q", 1:4)
)]
entropy_summary.dt[, purity_quartile := cut(max_frac,
    breaks = quantile(max_frac, probs = seq(0, 1, 0.25), na.rm = TRUE),
    include.lowest = TRUE, labels = paste0("Q", 1:4)
)]

# Optional: make clustering2 a clean factor for plotting
entropy_summary.dt[, clustering2 := factor(clustering, 
    levels = unique(clustering),
    labels = gsub("integrated\\.rpca_clusters_", "", unique(clustering))
)]

# 2️⃣ Boxplots of mean_UMI and mean_genes vs quartile groupings
p1 <- ggplot(entropy_summary.dt, aes(x = entropy_quartile, y = mean_UMI, fill = clustering2)) +
    geom_boxplot(outlier.size = 0.8) +
    ylab("Mean UMI detected") + xlab("Entropy quartile") +
    theme_bw(base_size = 12) +
    theme(axis.text.x = element_text(angle = 0, hjust = 0.5),
          legend.position = "right")
p2 <- ggplot(entropy_summary.dt, aes(x = entropy_quartile, y = mean_genes, fill = clustering2)) +
    geom_boxplot(outlier.size = 0.8) +
    ylab("Mean genes detected") + xlab("Entropy quartile") +
    theme_bw(base_size = 12) +
    theme(axis.text.x = element_text(angle = 0, hjust = 0.5),
          legend.position = "right")
p3 <- ggplot(entropy_summary.dt, aes(x = purity_quartile, y = mean_UMI, fill = clustering2)) +
    geom_boxplot(outlier.size = 0.8) +
    ylab("Mean UMI detected") + xlab("Purity quartile") +
    theme_bw(base_size = 12) +
    theme(axis.text.x = element_text(angle = 0, hjust = 0.5),
          legend.position = "right")
p4 <- ggplot(entropy_summary.dt, aes(x = purity_quartile, y = mean_genes, fill = clustering2)) +
    geom_boxplot(outlier.size = 0.8) +
    ylab("Mean genes detected") + xlab("Purity quartile") +
    theme_bw(base_size = 12) +
    theme(axis.text.x = element_text(angle = 0, hjust = 0.5),
          legend.position = "right")
combined_plot <- (p1 | p2) / (p3 | p4)
combined_plot
ggsave(file = file.path(res_dir, 
    "QCmetrics_vs_clustermetrics_boxplot_nuclear.png"),width=8, height = 8)

## compare entropy and purity across clusterings
sum_entropy.dt <- entropy_summary.dt[, .(
    mean_entropy = mean(entropy, na.rm = TRUE),
    mean_purity  = mean(max_frac, na.rm = TRUE)
), by = clustering]

sum_entropy.dt[,clustering:=gsub("integrated.rpca_clusters_","", clustering )]
ggplot(sum_entropy.dt, aes(x = mean_entropy, y = mean_purity, label = clustering)) +
    geom_point(size = 4, color = "steelblue") +
    geom_text(vjust = -0.8, size = 3.2) +
    xlab("Mean Entropy") +
    ylab("Mean Purity") +
    ggtitle("Mean Entropy vs Purity per Integration Resolution") +
    theme(axis.text.x = element_text(angle = 90, hjust = 0.5, vjust = 0.5))
ggsave(file = file.path(res_dir, 
    "meanEntropyvsPurity_nuclear.png"),width=8, height = 8)


## combine cellular and nuclear
cellular_sum_entropy.dt<-fread(file = file.path(res_dir, 
    "cellular_entropy_summary.tsv"))
sum_entropy.dt$dataset<-"nuclear"
cellular_sum_entropy.dt$dataset<-"cellular"
sum_entropy_final.dt<-rbind(sum_entropy.dt, cellular_sum_entropy.dt)
ggplot(sum_entropy_final.dt, aes(x = mean_entropy, y = mean_purity, label = clustering)) +
    geom_point(size = 4, aes(color=dataset)) +
    geom_text(vjust = -0.8, size = 3.2) +
    xlab("Mean Entropy") +
    ylab("Mean Purity") +
    ggtitle("Mean Entropy vs Purity per Integration Resolution") +
    theme(axis.text.x = element_text(angle = 90, hjust = 0.5, vjust = 0.5))
ggsave(file = file.path(res_dir, 
    "meanEntropyvsPurity_both.png"),width=8, height = 8)


ari_cellular.dt<-fread(file=file.path(res_dir, "cellular_ARI_summary.tsv"))
ARI.dt<-rbind(ari_nuclear.dt, ari_cellular.dt)
ARI.dt[,is(resolution)]
ARI.dt[,resolution:=as.character(resolution)]
sum_entropy_final.dt[,is(clustering)]
setkeyv(ARI.dt, c("resolution", "dataset"))
setkeyv(sum_entropy_final.dt, c("clustering", "dataset") )
cluster_stats.dt<-ARI.dt[sum_entropy_final.dt]
cluster_stats.dt[,class.quality:=mean_purity-mean_entropy/10]
ggplot(cluster_stats.dt, aes(x = class.quality, y = ARI, label = resolution)) +
    geom_point(size = 4, aes(color=dataset)) +
    geom_text(vjust = -0.8, size = 3.2) +
    xlab("Mean Purity - (Mean Entropy / 10)") +
    ylab("Adj. Rand Index") +
    ggtitle("Adj. Rand Index vs Cluster Quality Re: Class") +
    theme(axis.text.x = element_text(angle = 90, hjust = 0.5, vjust = 0.5))
ggsave(file = file.path(res_dir, 
                        "classQualityvsARI_both.png"),width=8, height = 8)



dominant_class_order
entropy_summary.dt[,unique(dominant_class)]
entropy_summary.dt[!dominant_class%in%dominant_class_order,unique(dominant_class)]
entropy_summary.dt[,dominant_class:=factor(dominant_class, levels=dominant_class_order)]
cluster6.4_order<-entropy_summary.dt[clustering=="integrated.rpca_clusters_6.4", 
    ][order(dominant_class, entropy)][,cluster]
entropy_summary.dt[clustering=="integrated.rpca_clusters_6.4", 
][order(dominant_class, entropy)]
cluster3_order<-entropy_summary.dt[clustering=="integrated.rpca_clusters_3", 
][order(dominant_class, entropy)][,cluster]

combined_seurat<-readRDS(file.path(work_dir, 
    "Offringa_scTyped3_seurat_nuclear.rds"))

source("Offringa_cell_types_short_cellular.R")

# Dot plots
colnames(combined_seurat@meta.data)

unique(combined_seurat@meta.data$cell.type.final)
marker.genes <- unique(marker_genes.dt$gene)  # adjust column name if needed
marker.genes <- intersect(marker.genes, rownames(combined_seurat))  # keep only present genes
combined_seurat$integrated.rpca_clusters_6.4<-factor(
    combined_seurat@meta.data$integrated.rpca_clusters_6.4, 
    levels= cluster6.4_order)
p1 <- DotPlot(
    combined_seurat,
    features = marker.genes,
    group.by = "integrated.rpca_clusters_6.4"
) +
    RotatedAxis() +ylab("Cluster")+xlab("")+
    labs(title = "Marker genes across integrated clusters - 6.4") +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust=0.5, size=9),
          axis.text.y=element_text(size=7))
p1
ggsave(file = file.path(res_dir, 
    "cluster6.4_markergene_dotplot_nuclear.png"),width=12, height = 10)

sum(combined_seurat$integrated.rpca_clusters_3%in%cluster3_order)==dim(combined_seurat)[2]
marker.genes <- intersect(marker.genes, rownames(combined_seurat))  # keep only present genes
combined_seurat$integrated.rpca_clusters_3<-factor(
    combined_seurat@meta.data$integrated.rpca_clusters_3, 
    levels= cluster3_order)
p1 <- DotPlot(
    combined_seurat,
    features = marker.genes,
    group.by = "integrated.rpca_clusters_3"
) +
    RotatedAxis()  +ylab("Cluster")+xlab("")+
    labs(title = "Marker genes across integrated clusters - 3.0") +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust=0.5, size=9),
          axis.text.y=element_text(size=7))
p1
ggsave(file = file.path(res_dir, 
    "cluster3.0_markergene_dotplot_nuclear.png"),width=12, height = 10)


DimPlot(
    combined_seurat,
    reduction = "umap.integrated.rpca",
    group.by = "cell.class.final",
    cols = cellclass_cols,
    shuffle=TRUE, label.size = 3,
    label=TRUE, label.box = TRUE,
) + ggtitle("UMAP by Cell Class")+guides(color="none")+xlab("Dim. 1")+
    ylab("Dim. 2")
ggsave(file = file.path(res_dir, 
    "UMAP_bycellclass_nuclear.png"),width=12, height = 12)


########### Not used ###########################################

# patient comparison with optimal cluster
p1 <- ggplot(meta.dt, aes(x = unintegrated_clusters, fill = patient)) +
    geom_bar(color = "grey35") +
    labs(title = "Unintegrated Clusters", x = "Cluster", y = "Cell count") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
p2 <- ggplot(meta.dt, aes(x = integrated.rpca_clusters, fill = patient)) +
    geom_bar(color = "grey35") +
    labs(title = "Integrated Clusters", x = "Cluster", y = "") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
combined_patients <- p1 + p2 + plot_layout(ncol = 2, guides = "collect")
combined_patients & theme(legend.position = "bottom", , legend.text = element_text(size=6))
ggsave(file = file.path(res_dir, 
                        "Cellclass_bypatient_normalization.png"),width=10, height = 8)



entropy <- function(x) {
    p <- prop.table(table(x))
    -sum(p * log2(p))
}
# entropy by patient within each cluster
patient_entropy <- rbind(
    meta.dt[, .(entropy = entropy(patient)), by = .(cluster = unintegrated_clusters)][, integration := "unintegrated"],
    meta.dt[, .(entropy = entropy(patient)), by = .(cluster = integrated_clusters)][, integration := "integrated"]
)[, type := "patient"]
# entropy by cell.class within each cluster
class_entropy <- rbind(
    meta.dt[, .(entropy = entropy(cell.class.final)), by = .(cluster = unintegrated_clusters)][, integration := "unintegrated"],
    meta.dt[, .(entropy = entropy(cell.class.final)), by = .(cluster = integrated_clusters)][, integration := "integrated"]
)[, type := "cell.class.final"]

# combine
entropy.dt <- rbind(patient_entropy, class_entropy)
entropy.dt[, type := fifelse(type == "cell.class.final", "Cell class", "Patient")]

ggplot(entropy.dt, aes(x = type, y = entropy, fill = integration)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7) +
    stat_summary(aes(color = integration), fun = mean, 
                 geom = "crossbar", width = 0.5, fatten = 2) +
    scale_color_manual(values = c("unintegrated" = "#E64B35", 
                                  "integrated"   = "#4DBBD5")) +
    labs(x = "Grouping", y = "Entropy",
         title = "Cluster-level entropy by Patient vs Cell Class")
ggsave(file = file.path(res_dir, 
                        "entropy_by_normilization_boxplot.png"),width=10, height = 8)

## Tumor score by cluster

# Make long format: one cluster column, one integration column
pdac.dt <- rbind(
    meta.dt[, .(cluster = unintegrated_clusters,
                PDAC.tumor.cells,
                integration = "Unintegrated")],
    meta.dt[, .(cluster = integrated.rpca_clusters,
                PDAC.tumor.cells,
                integration = "Integrated")]
)
pdac.dt[, cluster := factor(cluster,
                            levels = sort(unique(as.integer(as.character(cluster)))))]
ggplot(pdac.dt, aes(x = cluster, y = PDAC.tumor.cells, fill = integration)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7) +
    facet_wrap(~integration, nrow = 1) +
    labs(x = "Cluster", y = "PDAC tumor signature score",
         title = "PDAC Tumor Cells by Cluster")

