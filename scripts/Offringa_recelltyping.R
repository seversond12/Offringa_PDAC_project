#----------------------------------------------------------------------------#
# Script: Offringa_recelltyping.R
# Author: David T Severson, MD DPhil
# Date:   2025-09-15
# Description: Refine Unclassified. Explore clusters with poor assignment, do
#             Do this for nuclear and cellular
#----------------------------------------------------------------------------#

library(Seurat)
library(arrow)
library(matrixStats)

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
source("~/Offringa_project/sc-type-master/R/sctype_score_.R")
source("~/Offringa_project/sc-type-master/R/sctype_wrapper.R")
source("~/Offringa_project/sc-type-master/R/auto_detect_tissue_type.R")
source("~/Offringa_project/sc-type-master/R/gene_sets_prepare.R")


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
data_dir<-"/hpc/group/hartmanlab/dts32/Offringa_project"
final_figs<-file.path(data_dir, "final_figures")
qcplot_dir <- file.path(work_dir, "QC_plots")
res_dir <- file.path(work_dir, "initial_results")
options(future.globals.maxSize = 20 * 1024^3)
setwd(work_dir)

# load color scheme
source("~/Offringa_project/Offringa_color_scheme.R")
source("~/Offringa_project/Offringa_cell_types_short_cellular.R")

# load seurat objects
cell_seurat<-readRDS(file = file.path(data_dir, 
    "Offringa_scTyped3_seurat.rds"))
nuc_seurat<-readRDS(file.path(data_dir, 
    "Offringa_scTyped3_seurat_nuclear.rds"))



source("~/Offringa_project/Offringa_color_scheme.R")

combined_seurat<-nuc_seurat

#load scType signatures and format
sctype_sigs.dt <- fread("/hpc/group/hartmanlab/dts32/Offringa_project/Offringa_sctype_120825.txt")
sctype_sigs2.dt<-fread("~/Offringa_project/scType_signatures.txt")
sctype_sigs2.dt[,unique(V1)]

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

#remove megakaryocytes and HSC/MPP cells 
gs$Megakaryocytes<-NULL
gs$`HSC/MPP Cells`<-NULL
gs2$Megakaryocytes<-NULL
gs2$`HSC/MPP Cells`<-NULL
gs$`Pancreatic Progenitor Cells`<-NULL
gs2$`Pancreatic Progenitor Cells`<-NULL
gs$`Pancreatic Mesenchymal Cells`<-NULL
gs2$`Pancreatic Mesenchymal Cells`<-NULL


# sanity
stopifnot(identical(names(gs), names(gs2)))
lengths(gs)[1:5]
lengths(gs2)[1:5]



#run scType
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



### actual assignment
rownames(res)
dim(res)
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
#write.table(celltype_allscores.dt, sep="\t", row.names = F, col.names = T,
#            quote=FALSE,
#            file = file.path(res_dir, "Offringa_scType_scores_nuclear_old.txt"))
#celltype_allscores.dt<-fread(file.path(res_dir, "Offringa_scType_scores_nuclear_old.txt"))
celltype_allscores.dt

# split into signatures and cell types after scoring all cells
colnames(celltype_allscores.dt)[colnames(celltype_allscores.dt)%like%"ignature"]
colnames(celltype_allscores.dt)<-gsub("signature","Signature",colnames(celltype_allscores.dt))
sigs<-colnames(celltype_allscores.dt)%like%"Signature"
sigs[1]<-TRUE
sigs.dt<-celltype_allscores.dt[,sigs,with=FALSE]
celltypeonly_scores.dt<-celltype_allscores.dt[,!sigs,with=FALSE]

# mat: cell types only, mat2: all signatures for correlation analysis
mat<-as.matrix(celltypeonly_scores.dt[, 2:dim(celltypeonly_scores.dt)[2]])  # just the cell type  score columns
mat2 <- as.matrix(celltype_allscores.dt[, 2:dim(celltype_allscores.dt)[2]])  # just the score columns inc signatures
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
ggsave(file = file.path(final_figs, 
    "Offringa_scType_score_correlation_histogram_nuclear.png"),
      width=5, height = 3.5)


dist_cor <- as.dist(1 - score_cor)   # correlation distance
dist.dt<-data.table(dist_cor, keep.rownames = T)
hc <- hclust(dist_cor, method = "average")
celltype_clusters <- cutree(hc, k = 36)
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
celltype_clusters.dt[celltype_clusters==1,  cell.class:="Pre/Pro B Cells"]
celltype_clusters.dt[celltype_clusters==2,  cell.class:="Naive/Memory B Cells"]
celltype_clusters.dt[celltype_clusters==5,  cell.class:="Naive T cells"]
celltype_clusters.dt[celltype_clusters==6,  
                     cell.class:="Memory/Regulatory T Cells"]
celltype_clusters.dt[celltype_clusters==7,  
                     cell.class:="Effector T Cells"]
celltype_clusters.dt[celltype_clusters==8,  
                     cell.class:="NKT-like Cells"]
celltype_clusters.dt[celltype_clusters==14,  
                     cell.class:="Monocytes"]
celltype_clusters.dt[celltype_clusters==18,  
                     cell.class:="Myeloid/Plasmacytoid DCs"]
celltype_clusters.dt[celltype_clusters==33,  
                     cell.class:="Myofibroblasts/Fibroblasts"]
celltype_clusters.dt[is.na(cell.class),]
celltype_clusters.dt

celltype_clusters2 <- cutree(hc, k = 17)
celltype_clusters2.dt<-data.table(data.frame(celltype_clusters2), 
                                 keep.rownames = "cell.type")
celltype_clusters2.dt<-celltype_clusters2.dt[order(celltype_clusters2)]
celltype_clusters2.dt
identity_clusts<-celltype_clusters2.dt[,.N, by=celltype_clusters2][N==1, 
                                                                 celltype_clusters2]
celltype_clusters2.dt[celltype_clusters2%in%identity_clusts, 
                     broad_class:=cell.type]
clusters<-celltype_clusters2.dt[duplicated(celltype_clusters2),unique(celltype_clusters2)]
celltype_clusters2.dt[celltype_clusters2%in%clusters,]
celltype_clusters2.dt[celltype_clusters2==1,  broad_class:="B Cell Lineage"]
celltype_clusters2.dt[celltype_clusters2==2,  broad_class:="NKT-like/T Cell Lineage"]
celltype_clusters2.dt[celltype_clusters2==6,  
                      broad_class:="Basophils/Mast Cells"]
celltype_clusters2.dt[celltype_clusters2==7,  
                      broad_class:="Myeloid Lineage"]

celltype_clusters2.dt[celltype_clusters2==8,  
                     broad_class:="Adipocytes/Endothelial Cells"]
celltype_clusters2.dt[celltype_clusters2==9,  
                     broad_class:="Pancreatic Parenchyma/Cancer"]
celltype_clusters2.dt[celltype_clusters2==10,  
                     broad_class:="Pancreatic Alpha/Beta Cells"]
celltype_clusters2.dt[celltype_clusters2==14,  
                     broad_class:="Mesenchymal Cells"]
celltype_clusters2.dt[is.na(broad_class),]
celltype_clusters2.dt

#celltype_clusters2.dt[,cell.class:=NULL]
colnames(celltype_clusters2.dt)<-c("cell.type", "broad_class_cluster", 
    "broad_class")

colnames(celltype_clusters.dt)
celltype_clusters.dt
celltype_clusters2.dt
setkey(celltype_clusters.dt, "cell.type")
setkey(celltype_clusters2.dt, "cell.type")
celltype_clusters.dt<-celltype_clusters.dt[celltype_clusters2.dt]
celltype_clusters.dt
celltype_clusters.dt[,unique(broad_class)]
celltype_clusters.dt[!broad_class%in%names(nucbroadclass_cols),unique(broad_class)]
annot_df <- celltype_clusters.dt[
    match(colnames(score_cor), cell.type),
    .(Class   = cell.class, `Broad Class`= broad_class)
]

annot_df$Class %in%names(nucclass_cols)
nucbroadclass_cols2<-c(`Basal Pancreatic Signature`= "#7f7f7f", 
                `Non_Reactive T Cell Signature`= "#87CEFF", nucbroadclass_cols)
annot_df$`Broad Class`[!annot_df$`Broad Class`%in%names(nucbroadclass_cols2)]
names(nucbroadclass_cols)
annot_df$Class<-gsub("Naive T cells","Naive T Cells",annot_df$Class)
annotation_colors <- list(
    Class = nucclass_cols,
    `Broad Class` = nucbroadclass_cols2
)
annot_df <- as.data.frame(annot_df)
rownames(annot_df) <- colnames(score_cor)
annot_df$Class[!annot_df$Class%in%names(nucclass_cols)]
dev.off()
pheatmap(score_cor, 
         annotation_col = annot_df,
         annotation_row = annot_df,
         annotation_colors = annotation_colors,
         clustering_distance_rows = dist_cor, 
         clustering_distance_cols = dist_cor,
         clustering_method = "average",
          annotation_legend = FALSE,
         main = "Cell type correlation heatmap")

pheatmap(score_cor, 
         annotation_col = annot_df,
         annotation_row = annot_df,
         annotation_colors = annotation_colors,
         clustering_distance_rows = dist_cor, 
         clustering_distance_cols = dist_cor,
         clustering_method = "average",
           annotation_legend = FALSE,
         main = "Cell type correlation heatmap",
         file = file.path(final_figs, "FigS1_Offringa_scType_score_correlation_nuclear.png"),
         width=11,height=11)
dev.off()

pheatmap(score_cor, 
         annotation_col = annot_df,
         annotation_row = annot_df,
         annotation_colors = annotation_colors,
         clustering_distance_rows = dist_cor, 
         clustering_distance_cols = dist_cor,
         clustering_method = "average",
         annotation_legend = TRUE,
         main = "Cell type correlation heatmap",
         file = file.path(final_figs, "FigS1_Offringa_scType_score_correlation_nuclear_legend.png"),
         width=16,height=30)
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
final_assign.dt
write.table(final_assign.dt, sep="\t", row.names = F, col.names = T,
            quote=FALSE,
            file = file.path(res_dir, "Offringa_scType_assignment_nuclear.txt"))


setkey(celltype_clusters.dt, cell.type)
setkey(final_assign.dt, top1_type)
final_classed.dt<-celltype_clusters.dt[final_assign.dt][order(cell)]
colnames(final_classed.dt)
write.table(final_classed.dt, sep="\t", row.names = F, col.names = T,
            quote=FALSE,
            file = file.path(res_dir, "Offringa_scTypeandClass_assignment_nuclear.txt"))



# Simulate null - set up for job script
exprMat <- as.matrix(GetAssayData(combined_seurat, slot = "scale.data"))

n_perm <- 1000
n_cells <- ncol(exprMat)
n_bins <- 10

exprMat_norm <- as.matrix(GetAssayData(combined_seurat, slot = "data"))

gene_stats <- data.table(
    gene = rownames(exprMat),
    mean_expr = rowMeans(exprMat_norm[rownames(exprMat), , drop = FALSE])
)

n_bins <- 10

gene_stats[, mean_bin := cut(
    mean_expr,
    breaks = unique(quantile(mean_expr, probs = seq(0, 1, length.out = n_bins + 1), na.rm = TRUE)),
    include.lowest = TRUE
)]

print(gene_stats[, .N, by = mean_bin][order(N)])

save(
    exprMat,
    gs,
    gs2,
    sctype_score_fast,
    n_perm,
    n_cells,
    n_bins,
    gene_stats,
    file = "/work/dts32/sctype_perm_inputs.RData"
)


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

#final_classed.dt[,cell.type.final:=ifelse(top1_score>score_thresh,cell.type,
#                                          "Unclassified")]
#final_classed.dt[,cell.class.final:=ifelse(top1_score>score_thresh,cell.class,
#                                           "Unclassified")]
write.table(final_classed.dt, sep="\t", row.names = F, col.names = T,
            quote=FALSE,
            file = file.path(res_dir, "Offringa_scTypeandClass_assignment_nuclear.txt"))


meta.dt<-data.table(combined_seurat@meta.data, keep.rownames = "cell_id")
meta.dt<-meta.dt[,!colnames(meta.dt)%in%colnames(final_classed.dt), with = F]
setkey(meta.dt, cell_id)
setkey(final_classed.dt, cell)
meta_final.dt<-meta.dt[final_classed.dt]
to_remove<-colnames(meta_final.dt)[colnames(meta_final.dt)%like%"\\."&
    !colnames(meta_final.dt)%like%"rpca"&
    !colnames(meta_final.dt)%in%c("cell.type", "cell.class", "cell.class.final",
    "cell.type.final", "orig.ident")]
colnames(meta_final.dt)[!colnames(meta_final.dt)%in%to_remove]
meta_final.dt<-meta_final.dt[,!colnames(meta_final.dt)%in%to_remove, with=FALSE]
setkey(meta_final.dt, cell_id)
class_cols.dt<-data.table(data.frame(nucclass_cols), 
    keep.rownames = "cell.class")
broadclass_cols.dt<-data.table(data.frame(nucbroadclass_cols), 
    keep.rownames = "broad_class")

meta_final.dt[,cell.type.final:=NULL]
meta_final.dt[,cell.class.final:=NULL]
meta_final.dt[,cell.class:=gsub("Naive T cells","Naive T Cells",cell.class)]
meta_final.dt[!cell.class%in%class_cols.dt$cell.class, unique(cell.class)]
class_cols.dt[!cell.class%in%meta_final.dt$cell.class, unique(cell.class)]
class_cols.dt<-class_cols.dt[cell.class%in%meta_final.dt$cell.class, ]

setkey(meta_final.dt, cell.class)
setkey(class_cols.dt, cell.class)
meta_final.dt<-meta_final.dt[class_cols.dt]
meta_final.dt[is.na(cell_id),]
setkey(meta_final.dt, broad_class)
setkey(broadclass_cols.dt, broad_class)
meta_final.dt<-meta_final.dt[broadclass_cols.dt]
meta_final.dt[is.na(cell_id),]

write.table(meta_final.dt, sep="\t", row.names = F, col.names = T,
            quote=FALSE,
            file = file.path(res_dir, "Offringa_all_meta_nuclear.txt"))

colnames(meta_final.dt)

meta.df<-data.frame(meta_final.dt, row.names = "cell_id")
combined_seurat@meta.data<-meta.df[colnames(combined_seurat),]
saveRDS(combined_seurat, file = file.path(work_dir, 
        "Offringa_scTyped_seurat_nuclear_refined.rds"))





### Repeat for cellular
combined_seurat<-cell_seurat

#load scType signatures and format
sctype_sigs.dt <- fread("/hpc/group/hartmanlab/dts32/Offringa_project/Offringa_sctype_120825.txt")
sctype_sigs2.dt<-fread("~/Offringa_project/scType_signatures.txt")
sctype_sigs2.dt[,unique(V1)]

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


#remove megakaryocytes and HSC/MPP cells 
gs$Megakaryocytes<-NULL
gs$`HSC/MPP Cells`<-NULL
gs2$Megakaryocytes<-NULL
gs2$`HSC/MPP Cells`<-NULL
gs$`Pancreatic Progenitor Cells`<-NULL
gs2$`Pancreatic Progenitor Cells`<-NULL
gs$`Pancreatic Mesenchymal Cells`<-NULL
gs2$`Pancreatic Mesenchymal Cells`<-NULL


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

#Permute counts matrix for empiric score nulls
library(parallel)

n_cores <- 8
n_iter <- 1000
cells <- colnames(exprMat)
perm_fun <- function(i) {
    expr_perm <- exprMat
    for (j in seq_len(ncol(expr_perm))) {
        expr_perm[, j] <- sample(expr_perm[, j])
    }
    
    res_perm <- sctype_score(
        scRNAseqData = expr_perm,
        scaled = TRUE,
        gs = gs,
        gs2 = gs2,
        gene_names_to_uppercase = FALSE
    )
    
    matrixStats::colMaxs(as.matrix(res_perm), na.rm = TRUE)
}

max_scores <- mclapply(1:n_iter, perm_fun, mc.cores = n_cores)
max_scores <- do.call(cbind, max_scores)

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
            file = file.path(res_dir, "Offringa_scType_scores_cellular_old.txt"))
#celltype_allscores.dt<-fread(file.path(res_dir, "Offringa_scType_scores_cellular.txt"))
celltype_allscores.dt

# split into signatures and cell types after scoring all cells
colnames(celltype_allscores.dt)[colnames(celltype_allscores.dt)%like%"ignature"]
colnames(celltype_allscores.dt)<-gsub("signature","Signature",colnames(celltype_allscores.dt))
sigs<-colnames(celltype_allscores.dt)%like%"Signature"
sigs[1]<-TRUE
sigs.dt<-celltype_allscores.dt[,sigs,with=FALSE]
celltypeonly_scores.dt<-celltype_allscores.dt[,!sigs,with=FALSE]

# mat: cell types only, mat2: all signatures for correlation analysis
mat<-as.matrix(celltypeonly_scores.dt[, 2:dim(celltypeonly_scores.dt)[2]])  # just the cell type  score columns
mat2 <- as.matrix(celltype_allscores.dt[, 2:dim(celltype_allscores.dt)[2]])  # just the score columns inc signatures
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
                        "Offringa_scType_score_correlation_histogram_cellular.png"),
       width=6, height = 4)


dist_cor <- as.dist(1 - score_cor)   # correlation distance
dist.dt<-data.table(dist_cor, keep.rownames = T)
hc <- hclust(dist_cor, method = "average")
celltype_clusters <- cutree(hc, k = 38)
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
celltype_clusters.dt[celltype_clusters==1,  cell.class:="B Cell Lineage"]
celltype_clusters.dt[celltype_clusters==4,  cell.class:="Naive T Cells"]
celltype_clusters.dt[celltype_clusters==5,  
                     cell.class:="Memory/Regulatory T Cells"]
celltype_clusters.dt[celltype_clusters==6,  
                     cell.class:="Effector T Cells"]
celltype_clusters.dt[celltype_clusters==7,  
                     cell.class:="NKT-like Cells"]
celltype_clusters.dt[celltype_clusters==13,  
                     cell.class:="Monocytes"]
#celltype_clusters.dt[celltype_clusters==17,  
#                     cell.class:="Myeloid/Plasmacytoid DCs"]
celltype_clusters.dt[celltype_clusters==35,  
                     cell.class:="Myofibroblasts/Fibroblasts"]
celltype_clusters.dt[is.na(cell.class),]
celltype_clusters.dt



celltype_clusters2 <- cutree(hc, k = 19)
celltype_clusters2.dt<-data.table(data.frame(celltype_clusters2), 
                                  keep.rownames = "cell.type")
celltype_clusters2.dt<-celltype_clusters2.dt[order(celltype_clusters2)]
celltype_clusters2.dt
identity_clusts<-celltype_clusters2.dt[,.N, by=celltype_clusters2][N==1, 
            celltype_clusters2]
celltype_clusters2.dt[celltype_clusters2%in%identity_clusts, 
                      broad_class:=cell.type]
clusters<-celltype_clusters2.dt[duplicated(celltype_clusters2),unique(celltype_clusters2)]
celltype_clusters2.dt[celltype_clusters2%in%clusters,]
celltype_clusters2.dt[celltype_clusters2==1,  broad_class:="B Cell Lineage"]
celltype_clusters2.dt[celltype_clusters2==2,  broad_class:="T/NKT-like Cell Lineage"]

celltype_clusters2.dt[celltype_clusters2==6,  
                      broad_class:="Basophils/Mast Cells"]
celltype_clusters2.dt[celltype_clusters2==7,  
                      broad_class:="Myeloid Lineage"]
celltype_clusters2.dt[celltype_clusters2==8,  
                      broad_class:="Adipocytes/Endothelial Cells"]
celltype_clusters2.dt[celltype_clusters2==9,  
                      broad_class:="Pancreatic Parenchyma/Cancer"]
celltype_clusters2.dt[celltype_clusters2==10,  
                      broad_class:="Alpha/Beta Cells"]
celltype_clusters2.dt[celltype_clusters2==15,  
                      broad_class:="Mesenchymal Cells"]
celltype_clusters2.dt[is.na(broad_class),]
celltype_clusters2.dt

celltype_clusters2.dt[,cell.class:=NULL]
colnames(celltype_clusters2.dt)<-c("cell.type", "broad_class_cluster", 
                                   "broad_class")

colnames(celltype_clusters.dt)
celltype_clusters.dt
celltype_clusters2.dt
setkey(celltype_clusters.dt, "cell.type")
setkey(celltype_clusters2.dt, "cell.type")
celltype_clusters.dt<-celltype_clusters.dt[celltype_clusters2.dt]


annot_df <- celltype_clusters.dt[
    match(colnames(score_cor), cell.type),
    .(Class   = cell.class,
      `Broad Class` = broad_class)
]
annotation_colors <- list(
    Class = cellclass_cols,
        `Broad Class`= cellbroadclass_cols_all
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
         main = "Cell type correlation heatmap")

pheatmap(score_cor, 
         annotation_col = annot_df,
         annotation_row = annot_df,
         annotation_colors = annotation_colors,
         clustering_distance_rows = dist_cor, 
         clustering_distance_cols = dist_cor,
         clustering_method = "average",
         annotation_legend = FALSE,
         main = "Cell type correlation heatmap",
         file = file.path(res_dir, "Offringa_scType_score_correlation_cellular.png"),
         width=8,height=8)
dev.off()

pheatmap(score_cor, 
         annotation_col = annot_df,
         annotation_row = annot_df,
         annotation_colors = annotation_colors,
         clustering_distance_rows = dist_cor, 
         clustering_distance_cols = dist_cor,
         clustering_method = "average",
         annotation_legend = TRUE,
         main = "Cell type correlation heatmap",
         file = file.path(res_dir, "Offringa_scType_score_correlation_cellular_LEGEND.png"),
         width=16,height=30)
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
                        "Offringa_scTypewithqualitative_assignement_barplot_cellular.png"),
       width=6, height = 8)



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
            file = file.path(res_dir, "Offringa_scType_assignment_cellular.txt"))


setkey(celltype_clusters.dt, cell.type)
setkey(final_assign.dt, top1_type)
final_classed.dt<-celltype_clusters.dt[final_assign.dt][order(cell)]
write.table(final_classed.dt, sep="\t", row.names = F, col.names = T,
            quote=FALSE,
            file = file.path(res_dir, "Offringa_scTypeandClass_assignment_cellular.txt"))


final_classed.dt[,quantile(q80_score, 0.90)] # 1.375 minimum 
score_thresh<-final_classed.dt[,quantile(q80_score, 0.90)]
ggplot(final_classed.dt, aes(x=q80_score))+geom_histogram(bins=1000)+
    ylab("Cells")+xlab("80th percentile score across all scores")+
    geom_vline(xintercept = score_thresh, color='red')
ggsave(file = file.path(res_dir, 
                        "Offringa_nullscore_histogram_cellular.png"),
       width=6, height = 5)

ggplot(final_classed.dt, aes(x=top1_score))+
    geom_histogram(bins=1000)+
    ylab("Cells")+xlab("Cell type score")+
    geom_vline(xintercept = score_thresh, color="red")
ggsave(file = file.path(res_dir, 
                        "Offringa_celltypescore_histogram_cellular.png"),
       width=6, height = 5)

#final_classed.dt[,cell.type.final:=ifelse(top1_score>score_thresh,cell.type,
#                                          "Unclassified")]
#final_classed.dt[,cell.class.final:=ifelse(top1_score>score_thresh,cell.class,
#                                           "Unclassified")]
write.table(final_classed.dt, sep="\t", row.names = F, col.names = T,
            quote=FALSE,
            file = file.path(res_dir, "Offringa_scTypeandClass_assignment_cellular.txt"))


meta.dt<-data.table(combined_seurat@meta.data, keep.rownames = "cell_id")
meta.dt<-meta.dt[,!colnames(meta.dt)%in%colnames(final_classed.dt), with = F]
setkey(meta.dt, cell_id)
setkey(final_classed.dt, cell)
meta_final.dt<-meta.dt[final_classed.dt]
to_remove<-colnames(meta_final.dt)[colnames(meta_final.dt)%like%"\\."&
                                       !colnames(meta_final.dt)%like%"rpca"&
                                       !colnames(meta_final.dt)%in%c("cell.type", "cell.class", "cell.class.final",
                                                                     "cell.type.final", "orig.ident")]
colnames(meta_final.dt)[!colnames(meta_final.dt)%in%to_remove]
meta_final.dt<-meta_final.dt[,!colnames(meta_final.dt)%in%to_remove, with=FALSE]
setkey(meta_final.dt, cell_id)
class_cols.dt<-data.table(data.frame(cellclass_cols), 
                          keep.rownames = "cell.class")

meta_final.dt[,cell.type.final:=NULL]
meta_final.dt[,cell.class.final:=NULL]

meta_final.dt[!cell.class%in%class_cols.dt$cell.class, unique(cell.class)]
class_cols.dt[!cell.class%in%meta_final.dt$cell.class, unique(cell.class)]
class_cols.dt<-class_cols.dt[cell.class%in%meta_final.dt$cell.class, ]

setkey(meta_final.dt, cell.class)
setkey(class_cols.dt, cell.class)
meta_final.dt<-meta_final.dt[class_cols.dt]


meta_final.dt

write.table(meta_final.dt, sep="\t", row.names = F, col.names = T,
            quote=FALSE,
            file = file.path(res_dir, "Offringa_all_meta_cellular.txt"))


colnames(meta_final.dt)

meta.df<-data.frame(meta_final.dt, row.names = "cell_id")
combined_seurat@meta.data<-meta.df[colnames(combined_seurat),]
saveRDS(combined_seurat, file = file.path(work_dir, 
        "Offringa_scTyped_seurat_cellular_refined.rds"))

