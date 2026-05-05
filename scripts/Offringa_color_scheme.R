# Offringa_color_scheme.R
# Author: David Severson
# Purpose: Define standardized color schemes for cell types and classes
# Date: 2025-10-04


patient_cols<-c(`309`="green4", `249`="purple3")


clonotypes <- c(
    "P309 T Clonotype 3",
    "P249 T Clonotype 2",
    "P309 T Clonotype 5",
    "P309 T Clonotype 6",
    "P249 T Clonotype 3",
    "P309 T Clonotype 4",
    "P249 T Clonotype 9",
    "P309 T Clonotype 7",
    "P249 T Clonotype 7",
    "P249 T Clonotype 6",
    "P309 T Clonotype 1",
    "P249 T Clonotype 1"
)


source("~/Offringa_project/Offringa_cell_types_short.R")
# ======================================================================
# 1. Define hard-coded colors for all 51 cell types and signatures
# ======================================================================

celltype_cols <- c(
    # B lineage (blues)
    "Pro-B Cells"       = "#c6dbef",
    "Pre-B Cells"       = "#9ecae1",
    "Naive B Cells"     = "#6baed6",
    "Memory B Cells"    = "#3182bd",
    "Plasma B Cells"    = "#08519c",
    "Plasmablast"       = "#08306b",
    
    # T lineage (reds)
    "Naive CD8 T Cells"     = "#fcbba1",
    "Naive CD4 T Cells"     = "#fcae91",
    "Memory CD8 T Cells"    = "#fb6a4a",
    "Memory CD4 T Cells"    = "#ef3b2c",
    "Effector CD8 T Cells"  = "#cb181d",
    "Effector CD4 T Cells"  = "#a50f15",
    "Regulatory T Cells"    = "#67000d",
    
    # NK / NKT (purples)
    "CD8 NKT-like Cells" = "#9e9ac8",
    "CD4 NKT-like Cells" = "#756bb1",
    "NK Cells"           = "#54278f",
    
    # Granulocytes / allergy lineage (yellow/olive)
    "Eosinophils"   = "#fddc6c",
    "Basophils"     = "#e6ab02",
    "Mast Cells"    = "#b35806",
    "Neutrophils"   = "#bdbd22",
    "Granulocytes"  = "#8c8c00",
    
    # Monocytes / macrophages (oranges)
    "Classical Monocytes"      = "#fdae6b",
    "Intermediate Monocytes"   = "#fd8d3c",
    "Non-classical Monocytes"  = "#e6550d",
    "Macrophages"              = "#a63603",
    
    # DCs (teals)
    "Myeloid DCs"       = "#99d8c9",
    "Plasmacytoid DCs"  = "#2ca25f",
    
    # Hematopoietic progenitors / platelet lineage (grays)
    "HSC/MPP Cells"     = "#bdbdbd",
    
    # Stromal / vascular / other non-immune (greens)
    "Endothelial Cells" = "#74c476",
    "Pericytes"         = "#41ab5d",
    "Fibroblasts"       = "#a1d99b",
    "Myofibroblasts"    = "#238b45",
    "Adipocytes"        = "#31a354",
    
    # General epithelial (neutral)
    "Epithelial Cells"  = "#9e9e9e",
    
    # Pancreas endocrine (pinks/magentas)
    "Pancreatic Alpha Cells"       = "#f768a1",
    "Pancreatic Beta Cells"        = "#dd3497",
    "Pancreatic Delta Cells"       = "#ae017e",
    "Pancreatic Epsilon Cells"     = "#7a0177",
    "Pancreatic Gamma (PP) Cells"  = "#49006a",
    
    # Pancreas exocrine / ductal / progenitors (browns/tans)
    "Pancreatic Acinar Cells"      = "#d9a66b",
    "Pancreatic Ductal Cells"      = "#c27c2c",
    "Pancreatic Exocrine Cells"    = "#b96b2c",
    "Pancreatic Progenitor Cells"  = "#e0c08a",
    "Pancreatic Stellate Cells"    = "#8c6d31",
    "Pancreatic Mesenchymal Cells" = "#a67c52",

    
    # Signatures (dark neutrals)
    "Pancreatic Malignant Cell Signature" = "#1a1a1a",
    "Classical Pancreatic Signature"      = "#4d4d4d",
    "Basal Pancreatic Signature"          = "#7f7f7f",
    "Tumor Reactive T Cell Signature"     = "#99000d",  # deep T-like accent
    
    "Unclassified"="grey95"
)

unique_types<-names(celltype_cols)

# ======================================================================
# 2. Define colors for cell classes
#     - If class == cell type, use same color as above
#     - Otherwise, assign unique palette color
# ======================================================================




# reuse colors where names match
cellclass_cols <- c(
    # B lineage (blues)
    "B Cell Lineage"       = "#9ecae1",
    "Plasma B Cells"    = "#08519c",
    "Plasmablast"       = "#08306b",
    
    # T lineage (reds)
    "Naive T Cells"     = "#fcbba1",

    "Memory/Regulatory T Cells"    = "#67000d",
    "Effector T Cells"  = "#cb181d",
    "NKT-like Cells"    = "#fb6a4a",
    
    # NK / NKT (purples)
    "NK Cells"           = "#54278f",
    
    # Granulocytes / allergy lineage (yellow/olive)
    "Eosinophils"   = "#fddc6c",
    "Mast Cells"     = "#CD919E",
    "Basophils"     = "#b35806",
    "Neutrophils"   = "#bdbd22",
    "Granulocytes"  = "#8c8c50",
    
    # Monocytes / macrophages (oranges)
    "Monocytes"      = "#fdae6b",
    "Macrophages"              = "#a63603",
    
    # DCs (teals)
    "Myeloid DCs"       = "#99d8c9",
    "Plasmacytoid DCs"  = "#2ca25f",
    
    
    # Stromal / vascular / other non-immune (greens)
    "Endothelial Cells" = "#74c430",
    "Pericytes"         = "#41ab5f",
    "Myofibroblasts/Fibroblasts"       ="#FFF8DC",
    "Adipocytes"        = "#31a334",
    
    # General epithelial (neutral)
    "Epithelial Cells"  = "#B3B3B3",
    
    # Pancreas endocrine (pinks/magentas)
    "Pancreatic Alpha Cells"       = "#f768a1",
    "Pancreatic Beta Cells"        = "#dd3497",
    "Pancreatic Delta Cells"       = "#ae017e",
    "Pancreatic Epsilon Cells"     = "#7a0177",
    "Pancreatic Gamma (PP) Cells"  = "#49006a",
    
    # Pancreas exocrine / ductal / progenitors (browns/tans)
    "Pancreatic Acinar Cells"      = "#d9a66b",
    "Pancreatic Ductal Cells"      = "#c27c2c",
    "Pancreatic Exocrine Cells"    = "#b96b2c",
    "Pancreatic Progenitor Cells"  = "#e0c08a",
    "Pancreatic Stellate Cells"    = "#8c6d31",
    "Pancreatic Mesenchymal Cells" = "#a67c52",
    
    # Signatures (dark neutrals)
    "Pancreatic Malignant Cell Signature" = "#1a1a1a",
    "Classical Pancreatic Signature"      = "#4d4d4d",
    "Basal Pancreatic Signature"          = "#7f7f7f",
    "Tumor Reactive T Cell Signature"     = "#99000d",  # deep T-like accent
    "Non_Reactive T Cell Signature"     = "#87CEFF",  # deep T-like accent
    
    "Unclassified"= "#F2F2F2",
    "Doublets"="#000000"
)


unique_classes<-names(cellclass_cols)
    
unique_classes


cell_dominant_class_order <- c(
    "Pre/Pro B Cells",
    "Plasma B Cells",
    "Plasmablast",
    
    "Naive T Cells",
    "Memory/Regulatory T Cells",
    "Effector T Cells",
    "NKT-like Cells",
    "NK Cells",
    
    "Eosinophils",
    "Basophils/Mast Cells",
    "Neutrophils",
    "Granulocytes",
    
    "Monocytes",
    "Macrophages",
    "Myeloid/Plasmacytoid DCs",
    
    "HSC/MPP Cells",
    "Megakaryocytes",
    
    "Endothelial Cells",
    "Pericytes",
    "Myofibroblasts/Fibroblasts",
    "Adipocytes",
    "Epithelial Cells",
    
    "Pancreatic Alpha Cells",
    "Pancreatic Beta Cells",
    "Pancreatic Delta Cells",
    "Pancreatic Epsilon Cells",
    "Pancreatic Gamma (PP) Cells",
    
    "Pancreatic Acinar Cells",
    "Pancreatic Ductal Cells",
    "Pancreatic Exocrine Cells",
    "Pancreatic Progenitor Cells",
    "Pancreatic Stellate Cells",
    "Pancreatic Mesenchymal Cells",
    "Pancreatic Immune Cells",
    
    "Pancreatic Malignant Cell Signature",
    "Classical Pancreatic Signature",
    "Basal Pancreatic Signature",
    "Tumor Reactive T Cell Signature",
    
    "Unclassified")


cellbroadclass_cols <- c(
    # B lineage (blues)
    "B Cell Lineage" = "#000080",
    
    # T lineage (reds)
    "T/NKT-like Cell Lineage"  = "#cb181d",
    
    
    # NK / NKT (purples)
    "NK Cells"           = "#54278f",
    
    # Granulocytes / allergy lineage (yellow/olive)
    "Eosinophils"   = "#fddc6c",
    "Basophils/Mast Cells"  = "#CD919E",
    "Neutrophils"   = "#bdbd22",
    
    
    # Stromal / vascular / other non-immune (greens)
    "Adipocytes/Endothelial Cells" = "#74c430",
    
    
    # Monocytes / macrophages (oranges)
    "Myeloid Lineage"      = "#fdae6b",
    
    
    
    # General epithelial (neutral)
    "Epithelial Cells"  = "#B3B3B3",
    
    # Pancreas endocrine (pinks/magentas)
    "Alpha/Beta Cells"       = "#f768a1",
    "Pancreatic Progenitor Cells"  = "#BF3EFF",
    "Pancreatic Delta Cells"       = "#ae017e",
    "Pancreatic Epsilon Cells"     = "#7a0177",
    "Pancreatic Gamma (PP) Cells"  = "#49006a",
    
    # Pancreas exocrine / ductal / progenitors (browns/tans)
    "Pancreatic Parenchyma/Cancer"      = "#8B1A1A",
    "Pancreatic Exocrine Cells"    =  "#e0c08a",
    "Mesenchymal Cells" =  "#FFF8DC"
)


#Signatures
# Signatures (dark neutrals)
signature_cols<-c("Pancreatic Malignant Cell Signature" = "#1a1a1a",
    "Classical Pancreatic Signature"      = "#4d4d4d",
    "Basal Pancreatic Signature"          = "#7f7f7f",
    "Tumor Reactive T Cell Signature"     = "#99000d",  # deep T-like accent
    "Non_Reactive T Cell Signature"     = "#87CEFF")  # deep T-like accent

cellbroadclass_cols_all<-c(cellbroadclass_cols, signature_cols)


#QC cell types
QC_cols<-c("Unclassified"="#F2F2F2",
    "Ambiguous"="#000000")


# reuse colors where names match
nucclass_cols <- c(
    # B lineage (blues)
    "Pre/Pro B Cells"       = "#9ecae1",
    "Naive/Memory B Cells" = "#000080",
    "Plasma B Cells"    = "#08519c",
    "Plasmablast"       = "#08306b",
    
    # T lineage (reds)
    "Naive T Cells"     = "#fcbba1",
    "Memory/Regulatory T Cells"    = "#67000d",
    "Effector T Cells"  = "#cb181d",
    "NKT-like Cells"  = "#FF3030",
    
    
    # NK / NKT (purples)
    "NK Cells"           = "#54278f",
    
    # Granulocytes / allergy lineage (yellow/olive)
    "Eosinophils"   = "#fddc6c",
    "Basophils"     = "#b35806",
    "Mast Cells"     = "#CD919E",
    "Neutrophils"   = "#bdbd22",
    "Granulocytes"  = "#8c8c50",
    
    # Monocytes / macrophages (oranges)
    "Monocytes"      = "#fdae6b",
    "Macrophages"              = "#a63603",
    
    # DCs (teals)
    "Myeloid/Plasmacytoid DCs"       = "#99d8c9",
    
    # Stromal / vascular / other non-immune (greens)
    "Endothelial Cells" = "#74c430",
    "Pericytes"         = "#41ab5f",
    "Myofibroblasts/Fibroblasts"       = "#FFF8DC",
    "Adipocytes"        = "#31a334",
    
    # General epithelial (neutral)
    "Epithelial Cells"  = "#B3B3B3",
    
    # Pancreas endocrine (pinks/magentas)
    "Pancreatic Alpha Cells"       = "#f768a1",
    "Pancreatic Beta Cells"        = "#dd3497",
    "Pancreatic Delta Cells"       = "#ae017e",
    "Pancreatic Epsilon Cells"     = "#7a0177",
    "Pancreatic Gamma (PP) Cells"  = "#49006a",
    
    # Pancreas exocrine / ductal / progenitors (browns/tans)
    "Pancreatic Acinar Cells"      = "#d9a66b",
    "Pancreatic Ductal Cells"      = "#c27c2c",
    "Pancreatic Exocrine Cells"    = "#b96b2c",
    "Pancreatic Stellate Cells"    = "#8c6d31",
    
    # Signatures (dark neutrals)
    "Pancreatic Malignant Cell Signature" = "#1a1a1a",
    "Classical Pancreatic Signature"      = "#4d4d4d",
    "Basal Pancreatic Signature"          = "#7f7f7f",
    "Tumor Reactive T Cell Signature"     = "#99000d",  # deep T-like accent
    "Non_Reactive T Cell Signature"     = "#87CEFF",  # deep T-like accent
    
    "Unclassified"="#F2F2F2",
    "Ambiguous"= "#000000"
)


unique_classes<-names(nucclass_cols)

unique_classes

nuc_dominant_class_order <- c(
    "Pre/Pro B Cells",
    "Plasma B Cells",
    "Plasmablast",
    
    "Naive T Cells",
    "Memory/Regulatory T Cells",
    "Effector T Cells",
    "NKT-like Cells",
    "NK Cells",
    
    "Eosinophils",
    "Basophils/Mast Cells",
    "Neutrophils",
    "Granulocytes",
    
    "Monocytes",
    "Macrophages",
    "Myeloid/Plasmacytoid DCs",
    
    "HSC/MPP Cells",
    "Megakaryocytes",
    
    "Endothelial Cells",
    "Pericytes",
    "Myofibroblasts/Fibroblasts",
    "Adipocytes",
    "Epithelial Cells",
    
    "Pancreatic Alpha Cells",
    "Pancreatic Beta Cells",
    "Pancreatic Delta Cells",
    "Pancreatic Epsilon Cells",
    "Pancreatic Gamma (PP) Cells",
    
    "Pancreatic Acinar Cells",
    "Pancreatic Ductal Cells",
    "Pancreatic Exocrine Cells",
    "Pancreatic Progenitor Cells",
    "Pancreatic Stellate Cells",
    
    "Pancreatic Malignant Cell Signature",
    "Classical Pancreatic Signature",
    "Basal Pancreatic Signature",
    "Tumor Reactive T Cell Signature",
    
    "Unclassified")

nucbroadclass_cols <- c(
    # B lineage (blues)
    "B Cell Lineage" = "#000080",

    # T lineage (reds)
    "NKT-like/T Cell Lineage"  = "#cb181d",

    
    # NK / NKT (purples)
    "NK Cells"           = "#54278f",
    
    # Granulocytes / allergy lineage (yellow/olive)
    "Eosinophils"   = "#fddc6c",
    "Basophils/Mast Cells"  = "#CD919E",
    "Neutrophils"   = "#bdbd22",

    
    # Stromal / vascular / other non-immune (greens)
    "Adipocytes/Endothelial Cells" = "#74c430",
    
    
    # Monocytes / macrophages (oranges)
    "Myeloid Lineage"      = "#fdae6b",
   
    
    # Pancreas endocrine (pinks/magentas)
    "Pancreatic Alpha/Beta Cells"       = "#f768a1",
    "Pancreatic Delta Cells"       = "#ae017e",
    "Pancreatic Epsilon Cells"     = "#7a0177",
    "Pancreatic Gamma (PP) Cells"  = "#49006a",
    
    # Pancreas exocrine / ductal / progenitors (browns/tans)
    "Pancreatic Parenchyma/Cancer"      = "#8B1A1A",
    "Pancreatic Exocrine Cells"    =  "#e0c08a",
    "Mesenchymal Cells" = "#FFF8DC"

)


nucbroadclass_cols_final<-c(nucbroadclass_cols, QC_cols)



sctype_score_fast <- function(scRNAseqData, scaled = TRUE, gs, gs2 = NULL,
                              gene_names_to_uppercase = FALSE) {
    stopifnot(is.matrix(scRNAseqData))
    
    if (gene_names_to_uppercase) {
        rownames(scRNAseqData) <- toupper(rownames(scRNAseqData))
    }
    
    if (is.null(gs2)) {
        gs2 <- setNames(vector("list", length(gs)), names(gs))
    }
    
    # marker sensitivity
    marker_stat <- sort(table(unlist(gs)), decreasing = TRUE)
    
    marker_sensitivity <- data.frame(
        score_marker_sensitivity = scales::rescale(
            as.numeric(marker_stat),
            to = c(0, 1),
            from = c(length(gs), 1)
        ),
        gene_ = names(marker_stat),
        stringsAsFactors = FALSE
    )
    
    # keep only genes present
    gs <- lapply(gs, function(x) intersect(as.character(x), rownames(scRNAseqData)))
    gs2 <- lapply(gs2, function(x) intersect(as.character(x), rownames(scRNAseqData)))
    
    if (!scaled) {
        Z <- t(scale(t(scRNAseqData)))
    } else {
        Z <- scRNAseqData
    }
    
    # apply marker sensitivity
    sens <- setNames(marker_sensitivity$score_marker_sensitivity,
                     marker_sensitivity$gene_)
    
    sens_genes <- intersect(names(sens), rownames(Z))
    Z[sens_genes, ] <- Z[sens_genes, , drop = FALSE] * sens[sens_genes]
    
    sig_names <- names(gs)
    
    es <- matrix(
        0,
        nrow = length(sig_names),
        ncol = ncol(Z),
        dimnames = list(sig_names, colnames(Z))
    )
    
    for (k in seq_along(sig_names)) {
        nm <- sig_names[k]
        
        g1 <- gs[[nm]]
        g2 <- gs2[[nm]]
        
        if (length(g1) > 0) {
            es[k, ] <- es[k, ] + colSums(Z[g1, , drop = FALSE]) / sqrt(length(g1))
        }
        
        if (length(g2) > 0) {
            es[k, ] <- es[k, ] - colSums(Z[g2, , drop = FALSE]) / sqrt(length(g2))
        }
    }
    
    es[!apply(is.na(es) | es == "", 1, all), , drop = FALSE]
}
