#----------------------------------------------------------------------------#
# Script: Offringa_xenium_processing.R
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
library(dplyr)
library(patchwork)  # for combining plots
source("~/Offringa_project/sc-type-master/R/sctype_score_.R")
source("~/Offringa_project/sc-type-master/R/sctype_wrapper.R")
source("~/Offringa_project/sc-type-master/R/auto_detect_tissue_type.R")
source("~/Offringa_project/sc-type-master/R/gene_sets_prepare.R")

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

#---------------------------#
# Functions
#---------------------------#

#----------------------------------------------------------------------------#
# Function: extract relevant sample information
#----------------------------------------------------------------------------#
extract_sample_metadata <- function(filename) {
    fname <- basename(filename)
    
    # Split by "__"
    parts <- strsplit(fname, "__")[[1]]
    if(length(parts) != 5) stop("Filename does not have 5 parts separated by '__'")
    
    # Part 1: "output-XETG00447" -> instrument
    instrument <- sub("^output-", "", parts[1])
    
    # Part 2: slide ID
    slide_id <- parts[2]
    
    # Part 3: patient and region together, e.g., "309_R1"
    pat_region <- strsplit(parts[3], "_")[[1]]
    patient <- pat_region[1]
    region  <- pat_region[2]
    
    # Part 4: date
    date <- parts[4]
    
    # Part 5: run
    run <- parts[5]
    
    return(list(
        instrument = instrument,
        slide_id   = slide_id,
        patient    = patient,
        region     = region,
        date       = date,
        run        = run
    ))
}


#----------------------------------------------------------------------------#
# Function: Load a single Xenium sample
#----------------------------------------------------------------------------#
load_xenium_sample <- function(sample_dir, sample_index, assay_name = "RNA") {
    print(paste("Loading Xenium data as Seurat object for: ",sample_dir,sep=""))
    tx_path <- file.path(sample_dir, "transcripts.parquet")
    print(tx_path)
    tx <- read_parquet(tx_path)
    # quick sanity check
    table(tx$overlaps_nucleus, useNA = "ifany")
    tx_nuc <- tx %>% filter(overlaps_nucleus == 1, is_gene)
    tx_non_nuc <- tx %>% filter(overlaps_nucleus == 0, is_gene)
    summary(tx$nucleus_distance)
    tx_nuc_dt <- as.data.table(tx_nuc)
    tx_dt<-as.data.table(tx)
    print(tx_dt[is_gene == TRUE,
      .(N = .N),
      by = overlaps_nucleus][,
      frac := N / sum(N)])
    nuc_counts <- tx_nuc_dt[
        cell_id != "UNASSIGNED", 
        .N, 
        by = .(cell_id, feature_name)
    ]
    # cast to cell × gene dgCMatrix
    nuc_mat_dt <- dcast(
        nuc_counts,
        cell_id ~ feature_name,
        value.var = "N",
        fill = 0
    )
    # convert to sparse Matrix
    cell_ids <- nuc_mat_dt$cell_id
    nuc_mat <- as.matrix(nuc_mat_dt[ , -"cell_id"])
    nuc_mat <- as(nuc_mat, "dgCMatrix")
    rownames(nuc_mat) <- cell_ids
    gene_counts<-t(nuc_mat)
    print(colnames(gene_counts))
    print(rownames(gene_counts))
    # Extract sample metadata
    meta_list <- extract_sample_metadata(sample_dir)
    n_cells <- ncol(gene_counts)
    meta_df <- as.data.frame(lapply(meta_list, rep, n_cells))
    rownames(meta_df) <- colnames(gene_counts)
    
    #append unique ID to each cell
    colnames(gene_counts) <- paste0("sample", sample_index, "_",
        colnames(gene_counts))
    
    # Create Seurat Object
    seurat_obj <- CreateSeuratObject(
        counts = gene_counts,
        assay = assay_name,
        meta.data = meta_df
    )
    seurat_obj@meta.data$orig.ident<-gsub(".*output-","",sample_dir)
    return(seurat_obj)
}

#----------------------------------------------------------------------------#
# Function: Load multiple Xenium samples into a list
#----------------------------------------------------------------------------#
load_xenium_samples <- function(sample_dirs, assay_name = "RNA") {
    seurat_list <- lapply(seq_along(sample_dirs), function(i) {
    load_xenium_sample(sample_dirs[i], sample_index = i,assay_name=assay_name)})
    names(seurat_list) <- basename(sample_dirs)
    return(seurat_list)
}

#----------------------------------------------------------------------------#
# Function: Merge a list of Seurat objects
#----------------------------------------------------------------------------#
merge_xenium_samples <- function(seurat_list) {
    merged <- merge(
        x = seurat_list[[1]],
        y = seurat_list[-1],
        project = "Offringa"
    )
    return(merged)
}

###### Code to read in and perform initial normalization on Offringa ######

# Filter directories (exclude H&E)
all_dirs <- list.dirs("/work/dts32/Offringa_project/rawdata", recursive = FALSE)
xenium_dirs <- all_dirs[!grepl("H&E", all_dirs)]


# Load each sample individually
xenium_list <- load_xenium_samples(xenium_dirs)

# Inspect objects before merging
xenium_list[[1]]
# Fraction nuclear in order: 0.682, 0.645, 0.630, 0.608, 0.555, 0.551

# Merge only if everything looks correct
xenium_merged <- merge_xenium_samples(xenium_list)

# save merged file
unique(paste(xenium_merged@meta.data$patient, xenium_merged@meta.data$slide_id, 
    xenium_merged$region, sep="_"))

xenium_merged@meta.data$sample<-paste(xenium_merged@meta.data$patient, 
    xenium_merged@meta.data$slide_id, xenium_merged$region, sep="_")
saveRDS(xenium_merged, file = file.path(work_dir, "xenium_merged_nuclear_only.rds"))


#Filter file for low quality cells
min_genes <- 25
max_genes <- Inf
min_counts <- 25
max_counts <- Inf   # Updated max counts threshold

#Plot QC-metrics
qc.dt <- as.data.table(xenium_merged[[]], keep.rownames = "cell")
p1.1<-ggplot(qc.dt, aes(x = nFeature_RNA)) +
    geom_histogram(bins = 50, fill = "steelblue", color = "black") +
    labs(title = "Genes per cell across cohort", x = "Genes expressed", 
    y = "Count")+
    geom_vline(xintercept = 25, size=1)
p1.2 <- ggplot(qc.dt, aes(x = nFeature_RNA)) +
    geom_histogram(bins = 50, fill = "steelblue", color = "black", 
    linewidth=0.2) +
    facet_wrap(~sample, scales = "free_y") +
    labs(title = "Genes per cell by sample", x = "Genes expressed", 
    y = "Count")+
    geom_vline(xintercept = 25, size=1)
p2.1<-ggplot(qc.dt, aes(x = log10(nCount_RNA+0.1))) +
    geom_histogram(bins = 50, fill = "darkorange", color = "black") +
    labs(title = "UMIs per cell across cohort", x = "UMIs detected", 
    y = "Count")+    geom_vline(xintercept = log10(25), size=1)
p2.2 <- ggplot(qc.dt, aes(x = log10(nCount_RNA+0.1))) +
    geom_histogram(bins = 50, fill = "darkorange", color = "black", 
    linewidth=0.2) +
    facet_wrap(~sample, scales = "free_y") +
    labs(title = "UMIs per cell by sample", x = "UMIs detected", y = "Count")+
    geom_vline(xintercept = log10(25), size=1)
plot_grid(p1.1, p2.1, p1.2, p2.2, ncol = 2, labels = "AUTO")
ggsave(filename = file.path(qcplot_dir, "Nuc_only_QC_metrics_barplot.png"),
       width=6, height=5)
rm(p1.1, p2.1, p1.2, p2.2)

#Filter low-quality cells. 
xenium_filtered <- subset(
    xenium_merged,
    subset = nFeature_RNA >= min_genes &
        nFeature_RNA <= max_genes &
        nCount_RNA   >= min_counts &
        nCount_RNA   <= max_counts
)
saveRDS(xenium_filtered, file = file.path(work_dir, "xenium_filtered_nuclear.rds"))


# Extract the sample information from the Seurat object's metadata
cell_counts_per_sample_pre <- as.data.table(table(xenium_merged$sample))
colnames(cell_counts_per_sample_pre)<-c("sample", "cells")
cell_counts_per_sample <- as.data.table(table(xenium_filtered$sample))
cell_counts_per_sample$QC_failed<-cell_counts_per_sample_pre$cells-cell_counts_per_sample$N
colnames(cell_counts_per_sample)<-c("sample", "QC_passed", "QC_failed")
cell_counts.dt<-melt(cell_counts_per_sample, id.vars = "sample")
colnames(cell_counts.dt)<-c("sample", "QC", "cell #")

# Plot the number of cells per sample using ggplot2
ggplot(cell_counts.dt, aes(x = sample, y = `cell #`)) +
    geom_bar(stat = "identity", aes(fill=factor(QC,levels=c("QC_failed", 
    "QC_passed"))), color="grey40") + 
    scale_y_continuous(
        breaks = seq(0, 2e6, by = 5e4),  # positions of ticks
        labels = scales::scientific(seq(0, 2e6,by=5e4))   # labels to display
    ) +
    scale_fill_manual(values=c("grey90","skyblue"))+
    labs(title = "Nuclei per sample", x = "", y = "Cells", fill="QC") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
    )  # Rotate x-axis labels for better readability
ggsave(filename=file.path(qcplot_dir, "Offringa_nuclei_per_sample.png"),
       width=5, height=4)  # Save the plot to the specified directory


# Normalize data using SCTransform
xenium_filtered <- SCTransform(xenium_filtered, verbose = TRUE)
saveRDS(xenium_filtered, file = file.path(work_dir, "Offringa_scTransformed_seurat_nuclear.rds"))


xenium_filtered<-readRDS(file.path(work_dir, "Offringa_scTransformed_seurat_nuclear.rds"))

# Run PCA on the SCTransformed data (use 100 components)
xenium_filtered <- RunPCA(xenium_filtered, features = VariableFeatures(xenium_filtered), npcs = 100)

# Plot elbow plot after PCA (first 100 components)
ElbowPlot(xenium_filtered, ndims = 100)  # To visualize the elbow and decide on the number of components
ggsave(file.path(qcplot_dir, "elbow_plot_after_PCA_nuclear.png"))

# Run clustering using the first 50 PCs (you can adjust this based on elbow plot results)
xenium_filtered <- FindNeighbors(xenium_filtered, dims = 1:50, reduction="pca")
xenium_filtered <- FindClusters(xenium_filtered, resolution = 1.2, 
                                cluster.name = "unintegrated_clusters")
# Run UMAP for visualization
xenium_filtered <- RunUMAP(xenium_filtered, dims = 1:50,
                           reduction = "pca",
                           reduction.name = "umap.unintegrated")


DimPlot(xenium_filtered, group.by="sample", shuffle = T, alpha=0.25)
FeaturePlot(xenium_filtered, features=c("KRT19", "CD8A", "CD3", "MUC5AC", "IGKC", "CHGA"))

saveRDS(xenium_filtered, file = file.path(work_dir, "Offringa_nobatchcorrection_seurat_nuclear.rds"))

# read in if interrupted
xenium_filtered<-readRDS(file.path(work_dir, "Offringa_nobatchcorrection_seurat_nuclear.rds"))

# Repeat with RPCA
xenium_filtered <- IntegrateLayers(object = xenium_filtered, 
                                   orig.reduction = "pca", new.reduction = "integrated.rpca",
                                   method = RPCAIntegration, normalization.method = "SCT", verbose = T)
saveRDS(xenium_filtered, file = file.path(work_dir, "Offringa_clusters_seurat_nuclear.rds"))


xenium_filtered<-readRDS(file=file.path(work_dir, "Offringa_clusters_seurat_nuclear.rds"))
xenium_filtered <- FindNeighbors(xenium_filtered,
                                 reduction = "integrated.rpca", dims = 1:50)
saveRDS(xenium_filtered, file = file.path(work_dir, "Offringa_neighbors_seurat_nuclear.rds"))

xenium_filtered <- FindClusters(xenium_filtered, resolution = 0.6, 
                                cluster.name="integrated.rpca_clusters")

saveRDS(xenium_filtered, file = file.path(work_dir, "Offringa_clusters_seurat_nuclear.rds"))

xenium_filtered <- RunUMAP(xenium_filtered, dims = 1:50,
                           reduction = "integrated.rpca",
                           reduction.name = "umap.integrated.rpca")

# Save the combined Seurat object (both integrated and unintegrated data)
saveRDS(xenium_filtered, file = file.path(work_dir, 
    "Offringa_clustered_seurat_nuclear.rds"))


# read in if interrupted
combined_seurat<-readRDS(file.path(work_dir, "Offringa_clustered_seurat_nuclear.rds"))
source("Offringa_color_scheme.R")

combined_seurat

#load scType signatures and format
sctype_sigs.dt <- fread("/hpc/group/hartmanlab/dts32/Offringa_project/Offringa_sctype_120825.txt")
sctype_sigs2.dt<-fread("~/Offringa_project/scType_signatures.txt")
sctype_sigs2.dt[,unique(V1)]
sctype_sigs2.dt[41:50,]
sctype_sigs2.dt[50:57,]
# drop header-like first row if present (your original did this)
sctype_sigs.dt <- sctype_sigs.dt[-1]

# clean trailing commas (do it for all character columns, not just V2)
char_cols <- names(sctype_sigs.dt)[vapply(sctype_sigs.dt, is.character, logical(1))]
sctype_sigs.dt[, (char_cols) := lapply(.SD, function(x) gsub(",$", "", x)), .SDcols = char_cols]

# helper: split "A,B,C" -> c("A","B","C") with trimming + empties removed
split_genes <- function(x) {
    x <- trimws(x)
    if (is.na(x) || x == "") return(character(0))
    g <- unlist(strsplit(x, ",", fixed = TRUE))
    g <- trimws(g)
    g <- g[g != ""]
    unique(g)
}

# Build gs and gs2 as two separate named lists
cell_types <- sctype_sigs.dt$V1

gs  <- setNames(lapply(sctype_sigs.dt$V2, split_genes), cell_types)
gs2 <- setNames(lapply(sctype_sigs.dt$V3, split_genes), cell_types)  # assumes V3 = negatives

# sanity
stopifnot(identical(names(gs), names(gs2)))
lengths(gs)[1:5]
lengths(gs2)[1:5]



#run scRype
exprMat <- as.matrix(GetAssayData(combined_seurat, slot = "scale.data"))

data.table(
    celltype = names(gs),
    n_pos = lengths(gs),
    n_neg = lengths(gs2)
)[order(n_pos)]

data.table(
    celltype = names(gs),
    ov_pos = sapply(gs,  function(v) sum(v %in% rownames(exprMat))),
    ov_neg = sapply(gs2, function(v) sum(v %in% rownames(exprMat)))
)[order(ov_pos)]



res <- sctype_score(
    scRNAseqData = exprMat,
    scaled = TRUE,
    gs = gs,
    gs2 = gs2,
    gene_names_to_uppercase = FALSE # your genes look uppercase already
)
rownames(res)
res
type_scores.dt <- as.data.table(as.matrix(res), keep.rownames = "cell_type")
celltype_allscores.dt<-t(type_scores.dt)
column_names<-celltype_allscores.dt[1,]
celltype_allscores.dt<-celltype_allscores.dt[-1,]
colnames(celltype_allscores.dt)<-column_names
celltype_allscores.dt<-as.data.table(celltype_allscores.dt,
    keep.rownames = "cell")
write.table(celltype_allscores.dt, sep="\t", row.names = F, col.names = T,
    quote=FALSE,
    file = file.path(res_dir, "Offringa_scType_scores_nuclear.txt"))
#celltype_allscores.dt<-fread(file.path(res_dir, "Offringa_scType_scores_nuclear.txt"))
celltype_allscores.dt

# split into signatures and cell types after scoring all cells
colnames(celltype_allscores.dt)[colnames(celltype_allscores.dt)%like%"ignature"]
colnames(celltype_allscores.dt)<-gsub("signature","Signature",colnames(celltype_allscores.dt))
sigs<-colnames(celltype_allscores.dt)%like%"Signature"
sigs[1]<-TRUE
sigs.dt<-celltype_allscores.dt[,sigs,with=FALSE]
celltypeonly_scores.dt<-celltype_allscores.dt[,!sigs,with=FALSE]

# mat: cell types only, mat2: all signatures for correlation analysis
mat<-as.matrix(celltypeonly_scores.dt[, 2:48])  # just the cell type  score columns
mat2 <- as.matrix(celltype_allscores.dt[, 2:52])  # just the score columns inc signatures
storage.mode(mat) <- "numeric"   # fast way to coerce all entries to numeric
storage.mode(mat2) <- "numeric"   # fast way to coerce all entries to numeric



res <- t(apply(mat, 1, function(x) {
    ord <- order(x, decreasing = TRUE)[1:2]
    c(top1_type  = colnames(mat)[ord[1]],
      top1_score = x[ord[1]],
      top2_type  = colnames(mat)[ord[2]],
      top2_score = x[ord[2]])
}))
res <- as.data.table(res)
colnames(res)<-c("top.type","top.score", "second.type", "second.score")
res$cell<-celltype_allscores.dt$cell
res[,top.score:=as.numeric(top.score)]
res[,second.score:=as.numeric(second.score)]
res[,dist.closest:=top.score-second.score]
cell_assignment1.dt<-res


score_cor<-cor(mat2, method="pearson")
cor_dt <- as.data.table(as.table(score_cor))
setnames(cor_dt, c("Var1", "Var2", "correlation"))
cor_dt <- cor_dt[Var1 < Var2]  
ggplot(cor_dt, aes(x=correlation))+geom_histogram(bins=30)

nonunique<-cor_dt[correlation>=0.75,Var1]
nonunique2<-cor_dt[correlation>=0.75,Var2]
correlated_types<-unique(nonunique, nonunique2)
correlated_types<-unique(correlated_types)
dim(score_cor)[1]-length(correlated_types)
ggplot(cor_dt, aes(x = correlation)) +
    geom_histogram(bins = 30, color = "black", fill = "steelblue") +
    labs(title = "Distribution of cell type correlations",
         x = "Pearson correlation", y = "Count")+
    geom_vline(xintercept = 0.75)
ggsave(file = file.path(res_dir, 
    "Offringa_scType_score_correlation_histogram_nuclear.png"),
     width=6, height = 4)


dist_cor <- as.dist(1 - score_cor)   # correlation distance
dist.dt<-data.table(dist_cor, keep.rownames = T)
hc <- hclust(dist_cor, method = "average")
celltype_clusters <- cutree(hc, k = 37)
celltype_clusters.dt<-data.table(data.frame(celltype_clusters), 
    keep.rownames = "cell.type")
celltype_clusters.dt<-celltype_clusters.dt[order(celltype_clusters)]
celltype_clusters.dt
identity_clusts<-celltype_clusters.dt[,.N, by=celltype_clusters][N==1, 
    celltype_clusters]
celltype_clusters.dt[celltype_clusters%in%identity_clusts, 
    cell.class:=cell.type]
clusters<-celltype_clusters.dt[duplicated(celltype_clusters),unique(celltype_clusters)]
celltype_clusters.dt[celltype_clusters%in%clusters,]
celltype_clusters.dt[celltype_clusters==1,  cell.class:="B cell Lineage"]
celltype_clusters.dt[celltype_clusters==4,  cell.class:="Naive T cells"]
celltype_clusters.dt[celltype_clusters==5,  
                     cell.class:="Memory/Regulatory T cells"]
celltype_clusters.dt[celltype_clusters==6,  
    cell.class:="NKT-like and Effector T cells"]
celltype_clusters.dt[celltype_clusters==10,  
    cell.class:="Basophils/Mast Cells"]
celltype_clusters.dt[celltype_clusters==11,  
    cell.class:="Monocytes"]
celltype_clusters.dt[celltype_clusters==16,  
                     cell.class:="Myeloid/Plasmacytoid DCs"]
celltype_clusters.dt[celltype_clusters==34,  
                     cell.class:="Myofibroblasts/Fibroblasts"]
celltype_clusters.dt[is.na(cell.class),]
celltype_clusters.dt


annot_df <- celltype_clusters.dt[
    match(colnames(score_cor), cell.type),
    .(Class   = cell.class)
]
annotation_colors <- list(
    CellClass = cellclass_cols
)
annot_df <- as.data.frame(annot_df)
rownames(annot_df) <- colnames(score_cor)

pheatmap(score_cor, 
         annotation_col = annot_df,
         annotation_row = annot_df,
         annotation_colors = annotation_colors,
         clustering_distance_rows = dist_cor, 
         clustering_distance_cols = dist_cor,
         clustering_method = "average",
       #  annotation_legend = FALSE,
         main = "Cell type correlation heatmap")

pheatmap(score_cor, 
         annotation_col = annot_df,
         annotation_row = annot_df,
         annotation_colors = annotation_colors,
         clustering_distance_rows = dist_cor, 
         clustering_distance_cols = dist_cor,
         clustering_method = "average",
         annotation_legend = TRUE,
         main = "Cell type correlation heatmap",
         file = file.path(res_dir, "Offringa_scType_score_correlation_nuclear.png"),
         width=16,height=16)
dev.off()

#Plot assignment before excluding qualitative signatures
cell_assignment1.dt[,.N, by=top.type][order(N)]
plot.dt <- cell_assignment1.dt[ , .N, by = top.type][order(N)]

ggplot(plot.dt, aes(x = reorder(top.type, N), y = N)) +
    geom_bar(stat = "identity", fill = "steelblue") +
    coord_flip() +  # flip to make labels readable
    labs(
        x = "",
        y = "Number of cells",
        title = "Cell type assignments"
    ) 
ggsave(file = file.path(res_dir, 
    "Offringa_scTypewithqualitative_assignement_barplot_nuclear.png"),
       width=6, height = 8)


    
#Base line metrics for scores
row_median <- apply(mat, 1, median)
row_mean   <- rowMeans(mat)
row_q80 <- apply(mat, 1, quantile, probs = 0.8)
row_q90 <- apply(mat, 1, quantile, probs = 0.9)
stats_dt <- data.table(
    cell = celltype_allscores.dt$cell,
    median_score = row_median,
    mean_score   = row_mean,
    q80_score    = row_q80,
    q90_score    = row_q90
)
stats_dt

# Compute top scorer using only non-qualitative signatures
class_lookup <- setNames(celltype_clusters.dt$cell.class, celltype_clusters.dt$cell.type)
score_cols <- intersect(names(celltype_allscores.dt), names(class_lookup))

# compute results
res <- as.data.table(t(apply(mat, 1, function(scores) {
    # rank scores descending
    ord <- order(scores, decreasing = TRUE)
    types <- names(scores)[ord]
    vals  <- scores[ord]
    
    # top hit
    top1_type  <- types[1]
    top1_score <- vals[1]
    top1_class <- class_lookup[top1_type]
    
    # find next-highest from a different class
    diff_idx <- which(class_lookup[types] != top1_class)[1]
    
    if (is.na(diff_idx)) {
        # single-member class → fallback to 2nd highest overall
        top2_type  <- types[2]
        top2_score <- vals[2]
    } else {
        top2_type  <- types[diff_idx]
        top2_score <- vals[diff_idx]
    }
    
    c(top1_type, top1_score, top2_type, top2_score)
})))
setnames(res, c("top1_type", "top1_score", "top2_diffclass_type", "top2_diffclass_score"))
cell_assignment2.dt<-res

res <- t(apply(mat, 1, function(x) {
    ord <- order(x, decreasing = TRUE)[1:2]
    c(top1_type  = colnames(mat)[ord[1]],
      top1_score = x[ord[1]],
      top2_type  = colnames(mat)[ord[2]],
      top2_score = x[ord[2]])
}))
res<-data.table(res)
setnames(res, c("top1_type", "top1_score", "top2_type", "top2_score"))
cell_assignment3.dt<-res
cell_assignment3.dt<-cell_assignment3.dt[,.(top2_type, top2_score)]
cell_assignment.dt<-cbind(cell_assignment2.dt, cell_assignment3.dt, stats_dt)

cell_assignment.dt



setkey(sigs.dt, cell)
setkey(cell_assignment.dt, cell)
cell_assign.dt<-sigs.dt[cell_assignment.dt]
clonotype_genes<-rownames(combined_seurat)[rownames(combined_seurat)%like%"clonotype"]
raw_counts <- GetAssayData(combined_seurat, slot = "counts", assay = "SCT")[clonotype_genes, ]
clonotypes_counts<-t(raw_counts)
clonotypes.dt <- as.data.table(as.matrix(clonotypes_counts), 
    keep.rownames = "cell_id")
setkey(cell_assign.dt, cell)
setkey(clonotypes.dt, cell_id)
final_assign.dt<-cell_assign.dt[clonotypes.dt]
final_assign.dt[,top1_score:=as.numeric(top1_score)]
write.table(final_assign.dt, sep="\t", row.names = F, col.names = T,
            quote=FALSE,
            file = file.path(res_dir, "Offringa_scType_assignment_nuclear.txt"))


setkey(celltype_clusters.dt, cell.type)
setkey(final_assign.dt, top1_type)
final_classed.dt<-celltype_clusters.dt[final_assign.dt][order(cell)]
write.table(final_classed.dt, sep="\t", row.names = F, col.names = T,
            quote=FALSE,
            file = file.path(res_dir, "Offringa_scTypeandClass_assignment_nuclear.txt"))


final_classed.dt[,quantile(q80_score, 0.90)] # 1.375 minimum 
score_thresh<-final_classed.dt[,quantile(q80_score, 0.90)]
ggplot(final_classed.dt, aes(x=q80_score))+geom_histogram(bins=1000)+
    ylab("Cells")+xlab("80th percentile score across all scores")+
    geom_vline(xintercept = score_thresh, color='red')
ggsave(file = file.path(res_dir, 
    "Offringa_nullscore_histogram_nuclear.png"),
       width=6, height = 5)

ggplot(final_classed.dt, aes(x=top1_score))+
    geom_histogram(bins=1000)+
    ylab("Cells")+xlab("Cell type score")+
    geom_vline(xintercept = score_thresh, color="red")
ggsave(file = file.path(res_dir, 
    "Offringa_celltypescore_histogram_nuclear.png"),
       width=6, height = 5)

final_classed.dt[,cell.type.final:=ifelse(top1_score>score_thresh,cell.type,
    "Unclassified")]
final_classed.dt[,cell.class.final:=ifelse(top1_score>score_thresh,cell.class,
    "Unclassified")]
write.table(final_classed.dt, sep="\t", row.names = F, col.names = T,
    quote=FALSE,
    file = file.path(res_dir, "Offringa_scTypeandClass_assignment_nuclear.txt"))


meta.dt<-data.table(combined_seurat@meta.data, keep.rownames = "cell_id")
setkey(meta.dt, cell_id)
setkey(final_classed.dt, cell)
meta_final.dt<-meta.dt[final_classed.dt]
write.table(meta_final.dt, sep="\t", row.names = F, col.names = T,
            quote=FALSE,
            file = file.path(res_dir, "Offringa_all_meta_nuclear.txt"))


colnames(meta_final.dt)

meta.df<-data.frame(meta_final.dt, row.names = "cell_id")
combined_seurat@meta.data<-meta.df[colnames(combined_seurat),]
saveRDS(combined_seurat, file = file.path(work_dir, 
    "Offringa_scTyped_seurat_nuclear.rds"))

