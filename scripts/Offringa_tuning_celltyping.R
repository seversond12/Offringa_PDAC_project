#----------------------------------------------------------------------------#
# Script: Offringa_tuning_celltyping.R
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
library(ggrepel)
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
data_dir<-"/hpc/group/hartmanlab/dts32/Offringa_project"
final_figs<-file.path(data_dir, "final_figures")
script_dir <-file.path("~/Offringa_project/")
options(future.globals.maxSize = 20 * 1024^3)
setwd(work_dir)

# load color scheme
source("~/Offringa_project/Offringa_color_scheme.R")
source("~/Offringa_project/Offringa_cell_types_short_cellular.R")

# load seurat objects
cell_seurat<-readRDS(file = file.path(work_dir, 
    "Offringa_scTyped_seurat_cellular_refined.rds"))
nuc_seurat<-readRDS(file.path(work_dir, 
    "Offringa_scTyped_seurat_nuclear_refined.rds"))





# load cell type scores
nuc_scores.dt<-fread(file.path(script_dir, "Offringa_scType_scores_nuclear.txt"))
nuc_assign.dt<-fread(file.path(script_dir, "Offringa_scTypeandClass_assignment_nuclear.txt"))
source("~/Offringa_project/Offringa_score_metric_functions.R")
nuc_assign.dt[,.(median(top2_diffclass_score), mean(top2_diffclass_score), 
                 quantile(top2_diffclass_score, prob=0.75),
                 quantile(top2_diffclass_score,  prob=0.9),
                 quantile(top2_diffclass_score,  prob=0.99))]
nuc_scores.dt
meta.dt <- as.data.table(nuc_seurat@meta.data, keep.rownames = "cell")

thr_grid <- seq(1, 4, by = 0.1)

meta.dt <- as.data.table(meta.dt)

out <- purity_entropy_vs_threshold(
    dt = meta.dt,
    cluster_col = "integrated.rpca_clusters_6.4",
    base_class_col = "cell.class",
    score_col = "top1_score",
    thr_grid = thr_grid,
    unclassified_label = "Unclassified"
)

summary_dt <- out$summary        # one row per threshold
cluster_dt <- out$cluster        # one row per threshold x cluster

summary_dt[]
cluster_dt[]


ggplot(cluster_dt, aes(x=factor(thr),y=purity - entropy/10))+geom_violin()+
           geom_jitter(width = 0.25)+xlab("Unclassified threshold")+
    ylab("Purity - Entropy/10")


cluster_dt[, metric := purity - entropy/10]

mean_dt <- cluster_dt[, .(
    mean_metric = mean(metric, na.rm = TRUE)
), by = thr]

ggplot(cluster_dt,
       aes(x = factor(thr), y = metric)) +
    geom_violin() +
    geom_jitter(width = 0.25, alpha = 0.5) +
    
    geom_crossbar(
        data = mean_dt,
        aes(x = factor(thr),
            y = mean_metric,
            ymin = mean_metric,
            ymax = mean_metric),
        width = 0.6,
        color = "red",
        linewidth = 1
    ) +
    
    xlab("Unclassified threshold") +
    ylab("Purity − Entropy / 10") 

summary_dt

summary_dt[, purity_entropy_metric := purity_mean - entropy_mean / 10]
ggplot(summary_dt,
       aes(x = unclassified_frac,
           y = purity_entropy_metric,
           label = round(thr, 2))) +
    geom_point(size = 2) +
    geom_text_repel(size = 2.25) +xlab("Unclassified fraction")+
    ylab("Purity-entropy metric")
ggsave(file = file.path(final_figs, 
       "FigS2_Offringa_unclassified_threshold_cluster_metrics.png"),
       width=5, height = 3.5)



meta.dt<-data.table(nuc_seurat@meta.data, keep.rownames = "cell")

ggplot(meta.dt, aes(log2(top1_score)))+geom_histogram(bins=1000)+
    geom_vline(xintercept = log2(1.3), color="red")+
    geom_vline(xintercept = log2(2), color="red")+
    geom_vline(xintercept = log2(3), color="red")+
    geom_vline(xintercept = log2(4), color="red")+
    ylab("# nuclei")+xlab("log2(scType score)")
ggsave(file = file.path(res_dir, 
          "Offringa_top_score_distribution_exploration_nuclear.png"),
       width=6, height = 4)

min_pos_score<-meta.dt[top1_score>0,min(top1_score)]
meta.dt[,top1_score2:=top1_score]
meta.dt[top1_score<=0.125,top1_score2:=0.125]
ggplot(meta.dt, aes(log2(top1_score2)))+geom_histogram(bins=1000)+
    geom_vline(xintercept = log2(2), color="red")+
    ylab("# nuclei")+
    xlab(expression(Log[2]("Top scType score")))
ggsave(file = file.path(final_figs, 
    "FigS2_Offringa_top_score_distribution_nuclear.png"),
       width=6, height = 4)    

#Visualize unclassified grouping
make_class_col <- function(dt, thr,
                           base_class_col = "cell.class",
                           score_col = "top1_score",
                           unclassified_label = "Unclassified") {
    out <- dt[[base_class_col]]
    out[is.na(dt[[score_col]]) | dt[[score_col]] < thr] <- unclassified_label
    out
}

make_broadclass_col <- function(dt, thr,
                           base_class_col = "broad_class",
                           score_col = "top1_score",
                           unclassified_label = "Unclassified") {
    out <- dt[[base_class_col]]
    out[is.na(dt[[score_col]]) | dt[[score_col]] < thr] <- unclassified_label
    out
}

thrs <- c(-100,1.3, 2,2.5, 3, 4)

for (t in thrs) {
    new_col <- paste0("cell.class.final_thr", gsub("\\.", "p", t))
    meta.dt[, (new_col) := make_class_col(.SD, thr = t)]
    new_col2 <- paste0("broadclass.final_thr", gsub("\\.", "p", t))
    meta.dt[, (new_col2) := make_broadclass_col(.SD, thr = t)]
}

# sanity check
meta.dt[,.N,`cell.class.final_thr-100`][order(-N)]
meta.dt[,.N,`cell.class.final_thr2`][order(-N)]
meta.dt[,.N,`broadclass.final_`][order(-N)]
meta.dt[,.N,`broadclass.final_thr4`][order(-N)]


meta.df<-data.frame(meta.dt, row.names = "cell")
nuc_seurat@meta.data<-meta.df[colnames(nuc_seurat),]


thr_cols <- c("broadclass.final_thr.100",
              "broadclass.final_thr1p3",
              "broadclass.final_thr2",
              "broadclass.final_thr2p5",
              "broadclass.final_thr3",
              "broadclass.final_thr4")  # change if needed

setdiff(
    unique(unlist(nuc_seurat@meta.data[, thr_cols])),
    names(nucbroadclass_cols_final)
)


plot_list <- list()

for (col in thr_cols) {
    p <- DimPlot(
        nuc_seurat,
        group.by = col,
        
        reduction = "umap.integrated.rpca",
        pt.size = 1,
        cols = nucbroadclass_cols_final
    ) +
        ggtitle(gsub("Threshold \\.100","No threshold",gsub("p","\\.",
            gsub("broadclass.final_thr", "Threshold ", col)))) +
        theme(
            plot.title = element_text(hjust = 0.5, size = 11)
        )+ylab("Dim. 2")+xlab("Dim. 1")
    
    plot_list[[col]] <- p
}

panel_plot <- wrap_plots(plot_list, ncol = 3, guides = "collect") &
    theme(legend.position = "bottom")
panel_plot <- panel_plot &
    theme(
        legend.key.size = unit(0.2, "cm"),
        legend.text = element_text(size = 4)
    )

panel_plot

ggsave(file.path(final_figs, 
    "FigS2_Offringa_nuclearUMAP_Unclassifiedthreshold_panel.png"),
    panel_plot,
    width = 10,
    height = 8,
    dpi = 300
)


# Plot clusters, cell class, and patient
options(ggrepel.max.overlaps = Inf)
g<-DimPlot(nuc_seurat,
    label =TRUE,
    label.box = TRUE,
    label.size=2,
    group.by = "integrated.rpca_clusters_6.4",
    reduction = "umap.integrated.rpca",
    pt.size = 1,
    
) +guides(color="none")+
    ggtitle("") +
    ylab("Dim. 2")+xlab("Dim. 1")
ggsave(file.path(final_figs, 
    "FigS1_Offringa_nuclearUMAP_by_cluster.png"),
    g,
       width = 4,
       height = 4,
       dpi = 300
)
## patient
g<-DimPlot(nuc_seurat,
           label =TRUE,
           label.box = TRUE,
           label.size=5,
           repel = TRUE,
           group.by = "patient",
           reduction = "umap.integrated.rpca",
           pt.size = 1,
           cols = patient_cols
           
) +guides(color="none")+
    ggtitle("") +
    ylab("Dim. 2")+xlab("Dim. 1")
ggsave(file.path(final_figs, 
                 "FigS1_Offringa_nuclearUMAP_by_patient.png"),
       g,
       width = 4,
       height = 4,
       dpi = 300
)

#Cell Class
emb <- as.data.table(
    Embeddings(nuc_seurat, reduction = "umap.integrated.rpca"),
    keep.rownames = "cell"
)
setnames(emb, old = names(emb)[2:3], new = c("Dim1", "Dim2"))
emb[, cell.class := nuc_seurat$cell.class[match(cell, colnames(nuc_seurat))]]
label.dt <- emb[
    ,.(
        Dim1 = median(Dim1, na.rm = TRUE),
        Dim2 = median(Dim2, na.rm = TRUE)),
    by = cell.class]
emb <- as.data.table(
    Embeddings(nuc_seurat, reduction = "umap.integrated.rpca"),
    keep.rownames = "cell"
)
setnames(emb, old = names(emb)[2:3], new = c("Dim1", "Dim2"))
emb[, cell.class := nuc_seurat$cell.class[match(cell, colnames(nuc_seurat))]]
label.dt <- emb[,.(
        Dim1 = median(Dim1, na.rm = TRUE),
        Dim2 = median(Dim2, na.rm = TRUE)),
    by = cell.class]
g <- DimPlot(
    nuc_seurat,
    label = FALSE,
    group.by = "cell.class",
    reduction = "umap.integrated.rpca",
    pt.size = 1.5,
    cols = cellclass_cols
) +
    geom_label_repel(
        data = label.dt,
        aes(
            x = Dim1,
            y = Dim2,
            label = cell.class,
            color = cell.class
        ),
        fill = "white",
        label.size = 0.25,
        size = 1.25,
        inherit.aes = FALSE,
        show.legend = FALSE
    ) +
    scale_color_manual(values = cellclass_cols) +
    guides(color = "none") +
    ggtitle("") +
    ylab("Dim. 2") +
    xlab("Dim. 1")

g
ggsave(file.path(final_figs, 
                 "FigS1_Offringa_nuclearUMAP_by_cellclass.png"),
       g,
       width = 4,
       height = 4,
       dpi = 300
)


## assign threshold of 2
meta.dt[,cell.class.final:=cell.class.final_thr2]
meta.dt[,cell.type.final:=cell.type]
meta.dt[,cell.broadclass.final:=broadclass.final_thr2]
meta.dt[cell.class.final=="Unclassified", cell.type.final:="Unclassified"]

#Define Large Groups for doublet analysis
meta.dt[,.N, by=cell.broadclass.final]
annot.dt <- meta.dt[, .(cell, cell.broadclass.final, cell.class.final, cell.type.final)]

# 1) broad-class maxima per cell ---------------------------------------------
score_cols <- setdiff(names(nuc_scores.dt), "cell")

map2 <- unique(
    data.table(fine = score_cols)[meta.dt, on = .(fine = cell.type.final), nomatch = 0L][
        , .(fine, cell.broadclass.final)
    ]
)
cols_list <- split(map2$fine, map2$cell.broadclass.final)

max_by_broad.dt <- data.table(cell = nuc_scores.dt$cell)

for (bc in names(cols_list)) {
    cols <- cols_list[[bc]]
    # avoid .. scoping warnings; cols are real column names in nuc_scores.dt
    max_by_broad.dt[, (bc) := do.call(pmax, c(nuc_scores.dt[, cols, with = FALSE], na.rm = TRUE))]
}

# 2) within/outside + outside winner broad ----------------------------------
broad_cols <- setdiff(names(max_by_broad.dt), "cell")
M <- as.matrix(max_by_broad.dt[, broad_cols, with = FALSE])

# index of each cell's own broad class column
idx <- match(annot.dt$cell.broadclass.final, broad_cols)

# within = broad-class max for the assigned broad class
within <- rep(NA_real_, nrow(annot.dt))
ok <- !is.na(idx)
within[ok] <- M[cbind(which(ok), idx[ok])]

# outside = row max excluding assigned broad class
outside <- rep(NA_real_, nrow(annot.dt))
outside_winner <- rep(NA_character_, nrow(annot.dt))

if (ncol(M) >= 2) {
    outside_res <- lapply(which(ok), function(i) {
        jj <- idx[i]
        v <- M[i, , drop = TRUE]
        v[jj] <- -Inf  # exclude within-broad column
        k <- which.max(v)
        list(val = if (is.infinite(v[k])) NA_real_ else v[k],
             winner = broad_cols[k])
    })
    outside[ok] <- vapply(outside_res, `[[`, numeric(1), "val")
    outside_winner[ok] <- vapply(outside_res, `[[`, character(1), "winner")
}

annot.dt[, `:=`(
    max_within_broad   = within,
    max_outside_broad  = outside,
    outside_winner_broad = outside_winner,
    delta = within - outside,
    ratio = within / outside
)]

# (optional quick check)
annot.dt[, .N, by = outside_winner_broad][order(-N)]






#----------------------------
# 3) Scatterplot colored by cell.class.final
#----------------------------
# cellclass_cols should be a named vector like:
# cellclass_cols <- c("Naive T Cells"="#...", "B Cells"="#...", ...)
# names(cellclass_cols) must match levels in annot.dt$cell.class.final
broad_cols
p <- ggplot(
    annot.dt[!is.na(max_within_broad) & !is.na(max_outside_broad)],
    aes(x = max_outside_broad, y = max_within_broad, color = cell.broadclass.final)
) +
    geom_point(size = 0.6, alpha = 0.7) +
    geom_abline(slope = 1, intercept = 0, linetype = 2) +
    geom_abline(slope = 2, intercept = 0, linetype = 1) +
    geom_hline(yintercept = 2)+
    geom_vline(xintercept = 10)+
    scale_color_manual(values = nucbroadclass_cols_final, na.value = "grey99") +
    labs(
        x = "Max score outside broad class",
        y = "Max score within broad class",
        color = "Cell class"
    ) +
    theme_classic()

p
ggsave(file.path(final_figs, 
    "FigS3_Offringa_nuclearUMAP_ambiguousthreshold.png"),
    p,
    width = 6,
    height = 5,
    dpi = 300
)


annot.dt[max_outside_broad<=0,.N]
ggplot(annot.dt[max_outside_broad>0], aes(x=log2(ratio)))+geom_histogram(bins=1000)+
    geom_vline(xintercept = log2(2), color="red")+ylab("# nuclei")+
    xlab("log2(assigned-outgroup type score) ")

ggplot(annot.dt, aes(x=log2(delta)))+geom_histogram(bins=1000)+
    geom_vline(xintercept = log2(2), color="red")+ylab("# nuclei")+
    xlab(expression(Log[2]("assigned/outgroup max scType score")))
ggsave(
    "FigS3_Offringa_nuclearUMAP_ratiothreshold_histogram.png",
    width = 6,
    height = 4,
    dpi = 300
)

ggplot(annot.dt, aes(x=log2(max_outside_broad)))+geom_histogram(bins=1000)+
    geom_vline(xintercept = log2(2), color="red")+ylab("# nuclei")+
    xlab(expression(Log[2]("outgroup max scType score")))
ggsave(
    "FigS3_Offringa_nuclearUMAP_absmaxoutsidethreshold_histogram.png",
    width = 6,
    height = 4,
    dpi = 300
)


annot.dt[ratio<=2 | max_outside_broad>=10, .N]

annot.dt[,final_annotation_detailed:=cell.class.final]
annot.dt[cell.class.final!="Unclassified" & (ratio<=2 | max_outside_broad>=10), 
         final_annotation_detailed:=paste(cell.class.final, "-", 
         outside_winner_broad," ","ambiguous", sep="")]

ggplot(annot.dt[,.N, by=final_annotation_detailed][order(-N)], 
       aes(x=final_annotation_detailed, y=log10(N)))+
    geom_bar(stat = "identity")+coord_flip()

annot.dt[,final_annotation:=final_annotation_detailed]
annot.dt[final_annotation_detailed%like%"ambiguous",final_annotation:="Ambiguous"]

annot.dt[,.N, by=final_annotation]

annot.dt[,final_broadclass_annotation:=cell.broadclass.final]
annot.dt[final_annotation=="Ambiguous",final_broadclass_annotation:="Ambiguous"]
annot.dt[,.N, by=final_broadclass_annotation][order(-N)]

# add to seurat object
annot.df<-data.frame(annot.dt, row.names = "cell")
nuc_seurat@meta.data$final_annotation_detailed<-annot.df[colnames(nuc_seurat),]$final_annotation_detailed
nuc_seurat@meta.data$final_annotation<-annot.df[colnames(nuc_seurat),]$final_annotation
nuc_seurat@meta.data$final_broadclass_annotation<-annot.df[colnames(nuc_seurat),]$final_broadclass_annotation

DimPlot(nuc_seurat, group.by = "final_broadclass_annotation", 
        cols = nucbroadclass_cols_final,
        size=0.5,
        reduction = "umap.integrated.rpca"
    )+xlab("Dim 1")+ ylab("Dim 2")+ggtitle("Broad class annotation")
ggsave(
    "FigS1_Offringa_nuclearUMAP_final_class_annotation.png",
    width = 6,
    height = 4,
    dpi = 300
)
colnames(nuc_seurat@meta.data)


DimPlot(nuc_seurat, group.by = "final_annotation", cols = nucclass_cols,
        reduction = "umap.integrated.rpca"
)+ylab("Dim. 1")+xlab("Dim. 2")+ggtitle("Annotated doublets")


nuc_seurat2 <- subset(
    nuc_seurat,
    subset = final_annotation != "Unclassified" 
)
DimPlot(nuc_seurat2, group.by = "final_annotation", cols = nucclass_cols,
        reduction = "umap.integrated.rpca"
)+ylab("Dim. 1")+xlab("Dim. 2")+ggtitle("Annotated doublets - no unclassified")



nuc_seurat3 <- subset(
    nuc_seurat2,
    subset = final_annotation != "Ambiguous" 
)
DimPlot(nuc_seurat3, group.by = "final_broadclass_annotation", cols = nucbroadclass_cols_final,
        reduction = "umap.integrated.rpca"
)+ylab("Dim. 1")+xlab("Dim. 2")+ggtitle("Filtered broad classification")
ggsave(
    "FigS1_Offringa_nuclearUMAP_final_class_annotation_filtered.png",
    width = 6,
    height = 4,
    dpi = 300
)


group_col <- "final_annotation_detailed"   # <-- change if needed

# counts
cnt.dt <- annot.dt[
    , .N, by = final_annotation_detailed
][
    order(-N)
]
order<-rev(cnt.dt$final_annotation_detailed)

# plot
p1 <- ggplot(cnt.dt[N>2000,], aes(x = factor(final_annotation_detailed, 
        levels = order), y = N)) +
    geom_col() +
    coord_flip() +
    scale_y_continuous(labels = comma) +
    labs(x = NULL, y = "# nuclei", title = paste0("Nuclei assigned to broad classes")) +
    theme_classic()

p1
ggsave(
    "FigS3_Offringa_ambiguous_combinations_count_barplot.png",
    width = 7,
    height = 5.5,
    dpi = 300
)


unique(nuc_seurat$final_annotation)



plot.dt <- melt(
    annot.dt,
    id.vars = c("cell", "final_broadclass_annotation"),
    measure.vars = c("max_within_broad", "max_outside_broad"),
    variable.name = "which",
    value.name = "max_score"
)[!is.na(max_score)]

plot.dt[, which := fifelse(which == "max_within_broad", "Within broad class", "Outside broad class")]


ggplot(plot.dt, aes(x = log2(max_score))) +
    geom_histogram(aes(fill=final_broadclass_annotation), bins = 60) +
    facet_grid(which ~ final_broadclass_annotation, scales = "free") +
    scale_fill_manual(values =  nucbroadclass_cols_final)+
    theme_classic() +geom_vline(xintercept = log2(3))+
    theme_classic() +geom_vline(xintercept = log2(2))+
    xlab(expression(Log[2]("max scType score")))+ 
    ylab("Nuclei")
ggsave(
    "FigS3_Offringa_score_distr_bygroup_histogram.png",
    width = 12,
    height = 6,
    dpi = 300
)




# exploring clonotype numbers
meta2.dt<-copy(meta.dt)
colnames(meta2.dt)
meta2.dt[,unique(final_annotation)]
clonotypes <- c(
    "TIPC249.clonotype1",
    "TIPC249.clonotype2",
    "TIPC249.clonotype3",
    "TIPC249.clonotype6",
    "TIPC249.clonotype7",
    "TIPC249.clonotype9",
    "TIPC309.clonotype1",
    "TIPC309.clonotype3",
    "TIPC309.clonotype4",
    "TIPC309.clonotype5",
    "TIPC309.clonotype6",
    "TIPC309.clonotype7"
)



# 0) sanity checks
stopifnot(length(clonotypes) > 0L)
stopifnot(all(clonotypes %in% names(meta2.dt)))

# 1) coerce clonotype columns to numeric (safe if already numeric)
meta2.dt[, (clonotypes) := lapply(.SD, \(x) as.numeric(as.character(x))), .SDcols = clonotypes]

# 2) compute keep vector using an explicit matrix
keep <- rowSums(as.matrix(meta2.dt[, ..clonotypes]), na.rm = TRUE) > 0

# sum quick metrics
#nuclear
sum(rowSums(meta2.dt[, ..clonotypes]))
sum(rowSums(meta2.dt[, ..clonotypes])>0)
sum(rowSums(meta2.dt[, ..clonotypes])>1)
sum(rowSums(meta2.dt[, ..clonotypes])>2)
meta_filt.dt <- meta2.dt[keep]


#cellular
cell_meta.dt<-data.table(cell_seurat@meta.data, keep.rownames = "cell")
stopifnot(all(clonotypes %in% names(cell_meta.dt)))
cell_meta.dt[, (clonotypes) := lapply(.SD, \(x) as.numeric(as.character(x))), .SDcols = clonotypes]
sum(rowSums(cell_meta.dt[, ..clonotypes]))
sum(rowSums(cell_meta.dt[, ..clonotypes])>0)
sum(rowSums(cell_meta.dt[, ..clonotypes])>1)
sum(rowSums(cell_meta.dt[, ..clonotypes])>2)


# 3) subset
meta_filt.dt <- meta2.dt[keep]


# (More explicit equivalent if you prefer clarity:)
# keep <- meta2.dt[, rowSums(.SD, na.rm = TRUE) > 0, .SDcols = clonotypes]
# meta_filt.dt <- meta2.dt[keep]

# 2) long for plotting (use only clonotype columns)
long.dt <- melt(
    meta_filt.dt,
    measure.vars = clonotypes,
    variable.name = "clonotype",
    value.name = "count",
    na.rm = TRUE
)




clono_annot <- data.table(
    clonotype = c(
        "TIPC309.clonotype4",
        "TIPC309.clonotype6",
        "TIPC309.clonotype7",
        "TIPC309.clonotype1",
        "TIPC309.clonotype3",
        "TIPC309.clonotype5",
        "TIPC249.clonotype1",
        "TIPC249.clonotype6",
        "TIPC249.clonotype9",
        "TIPC249.clonotype2",
        "TIPC249.clonotype3",
        "TIPC249.clonotype7"
    ),
    patient = c(
        rep("309", 6),
        rep("249", 6)
    ),
    reactivity = c(
        "Reactive", "Reactive", "Reactive",
        "Non-reactive", "Non-reactive", "Non-reactive",
        "Reactive", "Reactive", "Reactive",
        "Non-reactive", "Non-reactive", "Non-reactive"
    )
)

long.dt <- clono_annot[long.dt, on = "clonotype"]


# choose whether to drop zeros in the histogram
long_nonzero.dt <- long.dt[count > 0]

# 3) faceted hist
ggplot(long_nonzero.dt, aes(x = count)) +
    geom_histogram(aes(fill=reactivity), bins = 30, color = "grey30") +
    facet_wrap(~ clonotype, scales = "free", nrow=2, ncol=6) +
    xlab("Clonotype count per cell") +
    scale_x_continuous(
        breaks = function(x) seq(0, ceiling(max(x)), by = 1)
    ) +
    scale_y_continuous(trans = scales::pseudo_log_trans(base = 10)) +
    ylab("Number of cells")+
    theme(strip.text = element_text(size=8),
          strip.background = element_blank(),
          axis.text = element_text(size=8))

ggplot(long_nonzero.dt[i.patient=="249",], aes(x = count)) +
    geom_histogram(aes(fill=reactivity), bins = 30, color = "grey30") +
    facet_wrap(~ clonotype, scales = "free", nrow=2, ncol=6) +
    xlab("Clonotype count per cell") +
    scale_x_continuous(
        breaks = function(x) seq(0, ceiling(max(x)), by = 1)
    ) +
    scale_y_continuous(trans = scales::pseudo_log_trans(base = 10)) +
    ylab("Number of cells")+
    theme(strip.text = element_text(size=8),
          strip.background = element_blank(),
          axis.text = element_text(size=8))

ggplot(long_nonzero.dt[i.patient=="309",], aes(x = count)) +
    geom_histogram(aes(fill=reactivity), bins = 30, color = "grey30") +
    facet_wrap(~ clonotype, scales = "free", nrow=2, ncol=6) +
    xlab("Clonotype count per cell") +
    scale_x_continuous(
        breaks = function(x) seq(0, ceiling(max(x)), by = 1)
    ) +
    scale_y_continuous(trans = scales::pseudo_log_trans(base = 10)) +
    ylab("Number of cells")+
    theme(strip.text = element_text(size=8),
          strip.background = element_blank(),
          axis.text = element_text(size=8))
colnames(long_nonzero.dt)


dt <- copy(long_nonzero.dt)

# define the split
dt[, count_bin := fifelse(count == 1, "1", ">1")]
dt[, count_bin := factor(count_bin, levels = c("1", ">1"))]

ggplot(dt, aes(x = clonotype, y = as.numeric(Tumor.Reactive.T.Cell.Signature), fill = count_bin)) +
    geom_boxplot(outlier.size = 0.4, width = 0.7, position = position_dodge(width = 0.8)) +
    facet_wrap(~reactivity, scales = "free")+
    theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "top"
    ) +
    xlab("") +
    ylab("Tumor Reactive T Cell signature score")

ggplot(dt[i.patient=="249"], aes(x = clonotype, y = as.numeric(Tumor.Reactive.T.Cell.Signature), fill = count_bin)) +
    geom_boxplot(outlier.size = 0.4, width = 0.7, position = position_dodge(width = 0.8)) +
    facet_wrap(~reactivity, scales = "free")+
    theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "top"
    ) +
    xlab("") +
    ylab("Tumor Reactive T Cell signature score")

ggplot(dt[i.patient=="309"], aes(x = clonotype, y = as.numeric(Tumor.Reactive.T.Cell.Signature), fill = count_bin)) +
    geom_boxplot(outlier.size = 0.4, width = 0.7, position = position_dodge(width = 0.8)) +
    facet_wrap(~reactivity, scales = "free")+
    theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "top"
    ) +
    xlab("") +
    ylab("Tumor Reactive T Cell signature score")

dt_counts.dt<-dt[,.N, by=.(count_bin, clonotype, 
    final_broadclass_annotation, reactivity)][order(-N)]
ggplot(dt_counts.dt, aes(x=count_bin, y=N))+
    facet_wrap(~clonotype, nrow=2,scales = "free")+
    geom_bar(aes(fill=final_broadclass_annotation, color=reactivity),
    stat="identity", linewidth = 0.25)+
    scale_fill_manual(values = nucbroadclass_cols_final)+
    xlab("Clonotype observations")+
    ylab("# nucleii")+theme(legend.text = element_text(size=6),
    strip.background = element_blank(), strip.text = element_text(size=8))
    
robust.clonotypes.dt<-dt[count>1&final_broadclass_annotation=="NKT-like/T Cell Lineage",]
robust.clonotypes.dt[,.N, by=c("final_annotation" , "reactivity", "patient")]
rclonotypes.dt<-robust.clonotypes.dt[,.(cell, clonotype, reactivity, count, 
        count_bin)]



setkey(meta2.dt, cell)
setkey(rclonotypes.dt, cell)
meta3.dt<-rclonotypes.dt[meta2.dt]




## Write out metadata with final annotations. 
meta2.dt<-data.table(nuc_seurat@meta.data, keep.rownames = "cell")
meta2.dt[,unique(orig.ident)]

meta2.dt[final_broadclass_annotation=="Unclassified", ]
meta2.dt[,final_nucclass_cols:=nucclass_cols]
meta2.dt[,final_nucbroadclass_cols:=nucbroadclass_cols]
meta2.dt[final_broadclass_annotation=="Unclassified", 
         final_nucclass_cols:="#F2F2F2"]
meta2.dt[final_broadclass_annotation=="Unclassified", 
         final_nucbroadclass_cols:="#F2F2F2"]
meta2.dt[final_broadclass_annotation=="Ambiguous", 
         final_nucclass_cols:="#000000" ]
meta2.dt[final_broadclass_annotation=="Ambiguous", 
         final_nucbroadclass_cols:="#000000" ]


setkey(meta2.dt, cell)
setkey(rclonotypes.dt, cell)
meta3.dt<-rclonotypes.dt[meta2.dt]
meta3.dt[,final_with_clonotype:=final_broadclass_annotation]
meta3.dt[!is.na(clonotype), 
    final_with_clonotype:=paste(final_annotation, "expressing",clonotype, 
    sep=" ")]
meta3.dt[,clonotype_colors:=final_nucbroadclass_cols]
meta3.dt[!(is.na(clonotype)), clonotype_colors:="#87CEFF"]


out_dir <- "meta_by_origid"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

ids <- meta2.dt[, unique(orig.ident)]

#Write out preliminary data for Ryan
#Class detailed
for (id in ids) {
    dt <- meta2.dt[orig.ident == id,.(cell, final_annotation_detailed, 
        nucclass_cols)]
    dt[,cell:=gsub("sample.*_","",cell)]
    print(head(dt))
    # make a filesystem-safe filename
    safe_id <- gsub("[^A-Za-z0-9._-]+", "_", id)
    fn <- file.path(out_dir, paste0("meta2_detailedclass", safe_id, ".csv"))
    
    fwrite(dt, fn, sep = ",")
}

#Class succinct
for (id in ids) {
    dt <- meta2.dt[orig.ident == id,.(cell, final_annotation, 
        final_nucclass_cols)]
    dt[,cell:=gsub("sample.*_","",cell)]
    print(head(dt))
    head(dt)
    # make a filesystem-safe filename
    safe_id <- gsub("[^A-Za-z0-9._-]+", "_", id)
    fn <- file.path(out_dir, paste0("meta2_succinctclass", safe_id, ".csv"))
    
    fwrite(dt, fn, sep = ",")
}


#Broad class succinct
for (id in ids) {
    dt <- meta2.dt[orig.ident == id,.(cell, final_broadclass_annotation, 
        final_nucbroadclass_cols)]
    dt[,cell:=gsub("sample.*_","",cell)]
    print(head(dt))
    head(dt)
    # make a filesystem-safe filename
    safe_id <- gsub("[^A-Za-z0-9._-]+", "_", id)
    fn <- file.path(out_dir, paste0("meta2_broadclass", safe_id, ".csv"))
    
    fwrite(dt, fn, sep = ",")
}


#With clonotypes
for (id in ids) {
    dt <- meta3.dt[orig.ident == id,.(cell, final_with_clonotype, 
                                      clonotype_colors)]
    dt[,cell:=gsub("sample.*_","",cell)]
    print(head(dt))
    head(dt)
    # make a filesystem-safe filename
    safe_id <- gsub("[^A-Za-z0-9._-]+", "_", id)
    fn <- file.path(out_dir, paste0("meta2_broadclass_withclonotype", safe_id, ".csv"))
    
    fwrite(dt, fn, sep = ",")
}






# If you *don't* have a cell column / key, use this instead:
# meta_filt.dt <- meta2.dt[rowSums(.SD, na.rm = TRUE) > 0, .SDcols = clonotypes]

# 2) long format for plotting
long.dt <- melt(
    meta_filt.dt,
    measure.vars = clonotypes,
    variable.name = "clonotype",
    value.name = "count",
    na.rm = TRUE
)

# optional: drop zeros so the hist shows only >0 counts per clonotype
long.dt <- long.dt[count > 0]

# 3) faceted histogram
p <- ggplot(long.dt, aes(x = count)) +
    geom_histogram(bins = 30, color = "grey30") +
    facet_wrap(~ clonotype, scales = "free_y") +
    theme_bw() +
    xlab("Clonotype count per cell") +
    ylab("Number of cells")

p



#### understand how clusters distribute broad classes
colnames(nuc_seurat@meta.data)

# Pull relevant metadata
plot.dt <- as.data.table(nuc_seurat@meta.data)[
    ,
    .(
        cluster = integrated.rpca_clusters_6.4,
        broad_class = final_broadclass_annotation
    )
]
dim(plot.dt)

# Optional: remove missing values
plot.dt <- plot.dt[!is.na(cluster) & !is.na(broad_class)]
dim(plot.dt)

# Make cluster an ordered factor if you want numeric ordering
plot.dt[, cluster := factor(cluster, levels = sort(unique(as.numeric(as.character(cluster)))))]
# If cluster names are not purely numeric, use this instead:
# plot.dt[, cluster := factor(cluster, levels = unique(cluster))]

# Count nuclei per cluster x broad class
count.dt <- plot.dt[, .N, by = .(cluster, broad_class)]

# Composition within cluster
count.dt[, frac := N / sum(N), by = cluster]


# Compute overall abundance
bc_order <- count.dt[
    , .(total = sum(N)), by = broad_class
][order(-total)]$broad_class

# Apply as factor levels
count.dt[, broad_class := factor(broad_class, levels = bc_order)]

# Absolute counts plot
p_counts <- ggplot(count.dt, aes(x = cluster, y = N, fill = broad_class)) +
    geom_bar(stat = "identity", width = 0.85) +
    xlab("Cluster") +
    scale_fill_manual(values=nucbroadclass_cols_final)+
    ylab("Number of nuclei") +
    labs(fill = "Broad class") +
    theme_bw() +
    theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank()
    )

# Composition plot
p_comp <- ggplot(count.dt, aes(x = cluster, y = frac, fill = broad_class)) +
    geom_bar(stat = "identity", width = 0.85) +
    scale_y_continuous(labels = percent_format(accuracy = 1)) +
    xlab("Cluster") +
    scale_fill_manual(values=nucbroadclass_cols_final)+
    ylab("Composition") +
    labs(fill = "Broad class") +
    theme_bw() +
    theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank()
    )

p_counts
p_comp


## remove ambiguous and u
plot.dt <- as.data.table(nuc_seurat@meta.data)[
    ,
    .(
        cluster = integrated.rpca_clusters_6.4,
        broad_class = final_broadclass_annotation
    )
]

# Remove NA + unwanted labels
plot.dt <- plot.dt[
    !is.na(cluster) & 
        !is.na(broad_class) &
        !broad_class %in% c("Ambiguous", "Unclassified")
]


count.dt <- plot.dt[, .N, by = .(cluster, broad_class)]
count.dt[, frac := N / sum(N), by = cluster]

# Start from full metadata (no filtering yet)
full.dt <- as.data.table(nuc_seurat@meta.data)[
    ,
    .(
        cluster = integrated.rpca_clusters_6.4,
        broad_class = final_broadclass_annotation
    )
]

# Clean labels (important)
full.dt[, broad_class := trimws(broad_class)]

# Excluded nuclei per cluster
total.dt <- full.dt[, .(N_total = .N), by = cluster]

excluded.dt <- full.dt[
    broad_class %in% c("Ambiguous", "Unclassified"),
    .(N_excluded = .N),
    by = cluster
]
excluded.summary <- merge(total.dt, excluded.dt, by = "cluster", all.x = TRUE)
excluded.summary[is.na(N_excluded), N_excluded := 0]
excluded.summary[, frac_excluded := N_excluded / N_total]

excluded.summary

p_comp <- ggplot(count.dt, aes(x = cluster, y = frac, fill = broad_class)) +
    geom_bar(stat = "identity", width = 0.85) +
    scale_y_continuous(labels = percent_format(accuracy = 1)) +
    scale_fill_manual(values = nucbroadclass_cols_final) +
    xlab("Cluster") +
    ylab("Composition (assigned nuclei)") +
    labs(fill = "Broad class") +
    theme_bw() +
    theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank()
    ) +
    geom_text(
        data = excluded.summary,
        aes(
            x = cluster,
            y = 1.02,
            label = percent(frac_excluded, accuracy = 0.1)
        ),
        inherit.aes = FALSE,
        size = 1
    ) +
    coord_cartesian(ylim = c(0, 1.1))

p_comp


bc_order <- count.dt[
    , .(total = sum(N)), by = broad_class
][order(-total)]$broad_class

count.dt[, broad_class := factor(broad_class, levels = bc_order)]


# Find dominant class per cluster
cluster_order <- count.dt[
    , .SD[which.max(frac)], by = cluster
][order(broad_class, -frac)]$cluster

# Apply ordering
count.dt[, cluster := factor(cluster, levels = cluster_order)]

p_comp <- ggplot(count.dt, aes(x = cluster, y = frac, fill = broad_class)) +
    geom_bar(stat = "identity", width = 0.85) +
    scale_y_continuous(labels = percent_format(accuracy = 1)) +
    scale_fill_manual(values = nucbroadclass_cols_final) +
    xlab("Cluster") +
    ylab("Composition") +
    labs(fill = "Broad class") +
    theme_bw() +
    theme(
        axis.text.x = element_text(angle = 90, hjust = 1, size = 6),
        panel.grid = element_blank()
    )

p_counts <- ggplot(count.dt, aes(x = cluster, y = N, fill = broad_class)) +
    geom_bar(stat = "identity", width = 0.85) +
    scale_fill_manual(values = nucbroadclass_cols_final) +
    xlab("Cluster") +
    ylab("Number of nuclei") +
    labs(fill = "Broad class") +
    theme_bw() +
    theme(
        axis.text.x = element_text(angle = 90, hjust = 1, size = 6),
        panel.grid = element_blank()
    )
p_comp
p_counts



################## calculate dominant type ############

nucbroadclass_cols_final

library(data.table)
library(ggplot2)
library(scales)

#----------------------------
# 1. Pull metadata
#----------------------------
dt <- as.data.table(nuc_seurat@meta.data)[
    ,
    .(
        cluster = as.character(integrated.rpca_clusters_6.4),
        broad_class = as.character(final_broadclass_annotation)
    )
]

# Remove missing / unwanted labels
dt[, broad_class := trimws(broad_class)]
dt <- dt[
    !is.na(cluster) &
        !is.na(broad_class) &
        !broad_class %in% c("Ambiguous", "Unclassified")
]

#----------------------------
# 2. Count nuclei by cluster x broad class
#----------------------------
count.dt <- dt[, .(N = .N), by = .(cluster, broad_class)]

# Total nuclei per cluster
cluster_size.dt <- count.dt[, .(cluster_size = sum(N)), by = cluster]

#----------------------------
# 3. Assign dominant broad class to each cluster
#----------------------------
dominant.dt <- count.dt[
    order(cluster, -N, broad_class),
    .SD[1],
    by = cluster
]
setnames(dominant.dt, c("broad_class", "N"), c("dominant_broad_class", "dominant_n"))

# Add total cluster size
dominant.dt <- merge(dominant.dt, cluster_size.dt, by = "cluster")

# Discordant nuclei = everything outside dominant broad class
dominant.dt[, discordant_n := cluster_size - dominant_n]
dominant.dt[, discordant_frac := discordant_n / cluster_size]

#----------------------------
# 4. Total discordant across dataset
#----------------------------
total_nuclei <- dominant.dt[, sum(cluster_size)]
total_discordant <- dominant.dt[, sum(discordant_n)]
overall_discordant_frac <- total_discordant / total_nuclei

cat("Total nuclei:", total_nuclei, "\n")
cat("Total discordant nuclei:", total_discordant, "\n")
cat("Overall discordant fraction:", round(overall_discordant_frac, 4), "\n")

#----------------------------
# 5. Add dominant class ordering / colors
#----------------------------
# Order dominant classes by total abundance if desired
dom_order <- dominant.dt[
    , .(total_cells = sum(cluster_size)),
    by = dominant_broad_class
][order(-total_cells)]$dominant_broad_class

dominant.dt[, dominant_broad_class := factor(dominant_broad_class, levels = dom_order)]

#----------------------------
# 6. Boxplot: discordant nuclei by dominant class
#----------------------------
p_box_n <- ggplot(
    dominant.dt,
    aes(x = dominant_broad_class, y = discordant_n, fill = dominant_broad_class)
) +
    geom_boxplot(outlier.shape = NA, width = 0.7) +
    geom_jitter(width = 0.2, size = 1.5, alpha = 0.7) +
    scale_fill_manual(values = nucbroadclass_cols_final, drop = FALSE) +
    xlab("Dominant broad class") +
    ylab("Discordant nuclei per cluster") +
    labs(fill = "Dominant broad class") +
    theme_bw() +
    theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank()
    )

p_box_n




p_box_frac <- ggplot(
    dominant.dt,
    aes(x = dominant_broad_class, y = discordant_frac, fill = dominant_broad_class)
) +
    geom_boxplot(outlier.shape = NA, width = 0.7) +
    geom_jitter(width = 0.2, size = 1.5, alpha = 0.7) +
    scale_y_continuous(labels = percent_format(accuracy = 1)) +
    scale_fill_manual(values = nucbroadclass_cols_final, drop = FALSE) +
    xlab("Dominant broad class") +
    ylab("Discordant fraction per cluster") +
    labs(fill = "Dominant broad class") +
    theme_bw() +
    theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank()
    )

p_box_frac



p_cor <- ggplot(
    dominant.dt,
    aes(
        x = cluster_size,
        y = discordant_frac,
        color = dominant_broad_class
    )
) +
    geom_point(size = 2, alpha = 0.85) +
    geom_smooth(method = "lm", se = FALSE, linewidth = 0.8, color = "black") +
    scale_color_manual(values = nucbroadclass_cols_final, drop = FALSE) +
    scale_y_continuous(labels = percent_format(accuracy = 1)) +
    xlab("Total cluster size") +
    ylab("Discordant fraction") +
    labs(color = "Dominant broad class") +
    theme_bw() +
    theme(
        panel.grid = element_blank()
    )

p_cor

ct <- cor.test(dominant.dt$cluster_size, dominant.dt$discordant_frac, method = "spearman")

lab <- paste0(
    "Spearman rho = ", round(ct$estimate, 2),
    "\nP = ", format(ct$p.value, digits = 2, scientific = TRUE)
)

p_cor +
    annotate(
        "text",
        x = Inf, y = Inf,
        label = lab,
        hjust = 1.1, vjust = 1.1,
        size = 4
    )


cluster_discordance.dt <- dominant.dt[
    ,
    .(
        cluster,
        dominant_broad_class,
        cluster_size,
        dominant_n,
        discordant_n,
        discordant_frac
    )
]

cluster_discordance.dt

cluster_discordance.dt

clono_cols <- grep("^TIPC", colnames(nuc_seurat@meta.data), value = TRUE)

dt <- as.data.table(nuc_seurat@meta.data)[
    ,
    .(
        cluster = integrated.rpca_clusters_6.4,
        broad_class = final_broadclass_annotation,
        patient,
        .SD
    ),
    .SDcols = clono_cols
]

dt[, `:=`(
    broad_class = trimws(as.character(broad_class)),
    cluster = as.character(cluster),
    patient = as.character(patient)
)]


# clonotype columns
clono_cols <- grep("^TIPC", colnames(nuc_seurat@meta.data), value = TRUE)

# build working table
dt <- as.data.table(nuc_seurat@meta.data)[
    ,
    .(
        cluster = integrated.rpca_clusters_6.4,
        broad_class = final_broadclass_annotation,
        patient,
        .SD
    ),
    .SDcols = clono_cols
]

dt[, `:=`(
    broad_class = trimws(as.character(broad_class)),
    cluster = as.character(cluster),
    patient = as.character(patient)
)]

library(data.table)

clono_cols <- grep("^TIPC", colnames(nuc_seurat@meta.data), value = TRUE)

dt <- as.data.table(nuc_seurat@meta.data)[
    ,
    c(list(
        cluster = as.character(integrated.rpca_clusters_6.4),
        broad_class = trimws(as.character(final_broadclass_annotation)),
        patient = as.character(patient)
    ),
    .SD),
    .SDcols = clono_cols
]

dt_t <- dt[broad_class == "NKT-like/T Cell Lineage"]

colnames(dt_t)
intersect(clono_cols, colnames(dt_t))
setdiff(clono_cols, colnames(dt_t))

clono_mat <- as.matrix(dt_t[, ..clono_cols])
mode(clono_mat) <- "numeric"
clono_pos <- clono_mat > 0


meta.dt <- as.data.table(nuc_seurat@meta.data)

meta.dt[, `:=`(
    cluster = as.character(integrated.rpca_clusters_6.4),
    broad_class = trimws(as.character(final_broadclass_annotation)),
    patient = as.character(patient)
)]

dt_t <- meta.dt[broad_class == "NKT-like/T Cell Lineage"]

clono_cols <- grep("^TIPC", colnames(dt_t), value = TRUE)

clono_mat <- as.matrix(dt_t[, ..clono_cols])
mode(clono_mat) <- "numeric"
clono_pos <- clono_mat > 0


dim(dt_t)
head(colnames(dt_t), 20)
tail(colnames(dt_t), 20)


n_clonotypes <- rowSums(clono_pos, na.rm = TRUE)
has_clonotype <- n_clonotypes > 0

first_idx <- max.col(clono_pos, ties.method = "first")

clonotype <- rep(NA_character_, nrow(dt_t))
clonotype[has_clonotype] <- clono_cols[first_idx[has_clonotype]]

dt_t[, `:=`(
    n_clonotypes = n_clonotypes,
    has_clonotype = has_clonotype,
    clonotype = clonotype,
    multi_clonotype = n_clonotypes > 1
)]

dt_clono <- dt_t[has_clonotype == TRUE]

table(dt_t$has_clonotype)
table(dt_t$multi_clonotype)
dt_clono[, .N, by = clonotype][order(-N)]


library(data.table)

# 1. Patient concordance
dt_clono[, clonotype_patient := sub("^TIPC([0-9]+)\\..*$", "\\1", clonotype)]
dt_clono[, patient_match := patient == clonotype_patient]

# 2. Clonotype seen in at least 2 nuclei
clono_size.dt <- dt_clono[, .(clonotype_n = .N), by = clonotype]
dt_clono <- merge(dt_clono, clono_size.dt, by = "clonotype", all.x = TRUE)
dt_clono[, clonotype_ge2 := clonotype_n >= 2]

# 3. Dominant broad class for each cluster across the full dataset
cluster_bc.dt <- as.data.table(nuc_seurat@meta.data)[
    ,
    .(
        cluster = as.character(integrated.rpca_clusters_6.4),
        broad_class = trimws(as.character(final_broadclass_annotation))
    )
]

cluster_bc.dt <- cluster_bc.dt[
    !is.na(cluster) &
        !is.na(broad_class) &
        !broad_class %in% c("Ambiguous", "Unclassified")
]

cluster_count.dt <- cluster_bc.dt[, .(N = .N), by = .(cluster, broad_class)]

dominant_cluster.dt <- cluster_count.dt[
    order(cluster, -N, broad_class),
    .SD[1],
    by = cluster
]

setnames(dominant_cluster.dt, "broad_class", "dominant_broad_class")

dt_clono <- merge(
    dt_clono,
    dominant_cluster.dt[, .(cluster, dominant_broad_class)],
    by = "cluster",
    all.x = TRUE
)

dt_clono[, in_T_cluster := dominant_broad_class == "NKT-like/T Cell Lineage"]


summary.dt <- dt_clono[
    ,
    .(
        clonotype_pos_nuclei = .N,
        patient_concordant_n = sum(patient_match, na.rm = TRUE),
        patient_concordant_frac = mean(patient_match, na.rm = TRUE),
        clonotype_ge2_n = sum(clonotype_ge2, na.rm = TRUE),
        clonotype_ge2_frac = mean(clonotype_ge2, na.rm = TRUE),
        in_T_cluster_n = sum(in_T_cluster, na.rm = TRUE),
        in_T_cluster_frac = mean(in_T_cluster, na.rm = TRUE)
    )
]

summary.dt






library(data.table)
library(ggplot2)
library(scales)

meta.dt <- as.data.table(nuc_seurat@meta.data, keep.rownames = "nuclei")

clono_cols <- grep("^TIPC", colnames(meta.dt), value = TRUE)

dt_all <- meta.dt[
    ,
    c(list(
        nuclei = nuclei, 
        
        cluster = as.character(integrated.rpca_clusters_6.4),
        broad_class = trimws(as.character(final_broadclass_annotation)),
        patient = as.character(patient)
    ), .SD),
    .SDcols = clono_cols
]

# clonotype matrix across all nuclei
clono_mat <- as.matrix(dt_all[, clono_cols, with = FALSE])
mode(clono_mat) <- "numeric"
clono_pos <- clono_mat > 0

n_clonotypes <- rowSums(clono_pos, na.rm = TRUE)
has_clonotype <- n_clonotypes > 0
first_idx <- max.col(clono_pos, ties.method = "first")

clonotype <- rep(NA_character_, nrow(dt_all))
clonotype[has_clonotype] <- clono_cols[first_idx[has_clonotype]]

dt_all[, `:=`(
    n_clonotypes = n_clonotypes,
    has_clonotype = has_clonotype,
    clonotype = clonotype,
    multi_clonotype = n_clonotypes > 1
)]

dt_clono_all <- dt_all[has_clonotype == TRUE]
dt_clono_all[,.N, by=multi_clonotype]
dt_clono_all<-dt_clono_all[multi_clonotype==FALSE,]


# patient concordance
dt_clono_all[, clonotype_patient := sub("^TIPC([0-9]+)\\..*$", "\\1", clonotype)]
dt_clono_all[, patient_match := patient == clonotype_patient]

# clonotype seen in >=2 nuclei
clono_size.dt <- dt_clono_all[, .(clonotype_n = .N), by = .(nuclei) ]
clono_cols <- grep("^TIPC", colnames(dt_clono_all), value = TRUE)

mat <- as.matrix(dt_clono_all[, clono_cols, with = FALSE])
mode(mat) <- "numeric"

col_idx <- match(dt_clono_all$clonotype, clono_cols)

dt_clono_all[, clonotype_n := mat[cbind(seq_len(.N), col_idx)]]


dt_clono_all[, clonotype_ge2 := clonotype_n >= 2]

# dominant broad class per cluster across full dataset
cluster_count.dt <- dt_all[
    !is.na(cluster) &
        !is.na(broad_class) &
        !broad_class %in% c("Ambiguous", "Unclassified"),
    .(N = .N),
    by = .(cluster, broad_class)
]

dominant_cluster.dt <- cluster_count.dt[
    order(cluster, -N, broad_class),
    .SD[1],
    by = cluster
]
setnames(dominant_cluster.dt, "broad_class", "dominant_broad_class")

dt_clono_all <- merge(
    dt_clono_all,
    dominant_cluster.dt[, .(cluster, dominant_broad_class)],
    by = "cluster",
    all.x = TRUE
)

dt_clono_all[, in_T_broadclass := broad_class == "NKT-like/T Cell Lineage"]
dt_clono_all[, concordant_Tcell := dominant_broad_class == "NKT-like/T Cell Lineage" & broad_class=="NKT-like/T Cell Lineage"]
dt_clono_all[, discordant_Tcell := dominant_broad_class == "NKT-like/T Cell Lineage" & broad_class!="NKT-like/T Cell Lineage"]


summary_all <- dt_clono_all[
    ,
    .(
        clonotype_pos_nuclei = .N,
        in_T_broadclass_n = sum(in_T_broadclass, na.rm = TRUE),
        in_T_broadclass_frac = mean(in_T_broadclass, na.rm = TRUE),
        patient_concordant_n = sum(patient_match, na.rm = TRUE),
        patient_concordant_frac = mean(patient_match, na.rm = TRUE),
        clonotype_ge2_n = sum(clonotype_ge2, na.rm = TRUE),
        clonotype_ge2_frac = mean(clonotype_ge2, na.rm = TRUE),
        in_T_dominant_cluster_n = sum(in_T_dominant_cluster, na.rm = TRUE),
        in_T_dominant_cluster_frac = mean(in_T_dominant_cluster, na.rm = TRUE)
    )
]

summary_all

clonotypes.dt<-dt_clono_all[,.N, by=.(clonotype, patient_match, clonotype_ge2, 
            in_T_broadclass, in_T_dominant_cluster) ]


library(data.table)
library(ggplot2)

plot.dt <- dt_clono_all[
    ,
    .(
        n_in_T_broad = sum(broad_class == "NKT-like/T Cell Lineage", na.rm = TRUE),
        n_outside_T_broad = sum(broad_class != "NKT-like/T Cell Lineage", na.rm = TRUE),
        n_discordantT = sum(discordant_Tcell, na.rm = TRUE),
        n_concordantT = sum(concordant_Tcell, na.rm = TRUE)
    ),
    by = .(patient, clonotype, clonotype_ge2)
]

plot.long <- melt(
    plot.dt,
    id.vars = c("patient", "clonotype", "clonotype_ge2"),
    variable.name = "metric",
    value.name = "n_nuclei"
)

plot.long[, metric := factor(
    metric,
    levels = c("n_in_T_broad", "n_outside_T_broad", "n_discordantT", "n_concordantT"),
    labels = c("In T broad class", "Outside T broad class", "Discordant T-cell","Concordant T-dominant cluster")
)]

plot.long[, clonotype_ge2 := factor(
    clonotype_ge2,
    levels = c(FALSE, TRUE),
    labels = c("<2 in nucleus", ">=2 in nucleus")
)]

ggplot(plot.long, aes(x = clonotype_ge2, y = n_nuclei, fill = metric)) +
    geom_col(position = "dodge", width = 0.75) +
    facet_grid(patient ~ clonotype, scales = "free_y") +
    xlab("Relevant clonotype count in nucleus") +
    ylab("Number of nuclei") +
    labs(fill = NULL) +
    theme_bw() +
    theme(
        panel.grid = element_blank(),
        strip.text.x = element_text(angle = 90, hjust = 0, size=6),
        axis.text.x = element_text(angle = 90, hjust = 1, size=6)
    )

