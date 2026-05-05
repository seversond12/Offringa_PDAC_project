# Offringa_celltypes_long.R
# Author: David Severson
# Purpose: Vectors for cell types
# Date: 2025-10-04


# Immune & stromal cell type signatures
#MKI67 just at beginning not a B cell marker
B_cells <- c("MKI67","CD19","CD37")

Memory_B_cells <- c("CD27")

Plasmablasts <- c("CD38","IRF4")

Plasma_cells <- c("MZB1")

Naive_B_cells <- c("BTLA", "MS4A1")

T_cells <- c("CD3D","CD3E","CD2", "LAG3")

CD4_T_cells <- c("CD4", "CCR4","ICOS")

CD8_T_cells <- c("CD8A","GZMA","GZMB","FASLG", "KLRB1","KLRD1")

Naive_T_cells <- c("CCR7","SELL","LEF1")   # or TCF7

Memory_T_cells<-c("CXCR5", "CD28", "IL7R", "CXCR3")

Gamma_delta_T_cells <- c("CTSW","DUSP2")

MAIT_T_cells <- c("KLRB1","CXCR6","GZMK")

Endothelial_cells <- c("PECAM1","TCF4","VWF")

Eosinophils <-  c("EPOR")

Basophils <- c("GATA2","KRT86")

Fibroblasts <- c("FN1","POSTN", "DCN")

Granulocytes <- c("CCR1")

Mast_cells <- c("KIT","MS4A2","CPA3")

Macrophages <-  c("MARCO","SPP1", "FCGR3A","FCGR2B", "C1QB","FCGR2A")
    
Monocytes_classical <- c("CD14","CD163")
    
Monocytes_nonclassical <- c("CD47","LY6E")

Myeloid_DC <- c("CD1c","CD1a","CLEC10A")

Plasmacytoid_DCs <- c("TCF4")

Neutrophils <- c("CEACAM8")

NK_cells <- c("EOMES","GNLY","NCAM1")

Tregs <- c("FOXP3","IL2RA","CTLA4","CCR8")

# Pancreatic & tumor-related

Pancreatic_acinar_cells <- c("ANPEP","AGR2","MUC1")

Pancreatic_alpha_cells <- c("CHGA", "ARX")

Pancreatic_beta_cells <- c("CHGA","RBP4")

Pancreatic_delta_cells <- c("ERBB4")

Pancreatic_ductal_cells <- c("CFTR","KRT19","CEACAM6","MUC1")

Pancreatic_endocrine_cells <- c("KLRB1")

Pancreatic_epsilon_cells <- c("GHRL")

Pancreatic_pp_cells <- c("PPY")

Pancreatic_exocrine_cells <- c("AMY2A","GPX2")

Pancreatic_stellate_cells <- c("TIMP1")

PDAC_tumor_cells <- c("GATA6", "KRAS","TP63","KRT5")

# Patient-specific clonotypes
P309_T_Clonotype_1 <- c("TIPC309-clonotype1")
P309_T_Clonotype_3 <- c("TIPC309-clonotype3")
P309_T_Clonotype_4 <- c("TIPC309-clonotype4")
P309_T_Clonotype_5 <- c("TIPC309-clonotype5")
P309_T_Clonotype_6 <- c("TIPC309-clonotype6")
P309_T_Clonotype_7 <- c("TIPC309-clonotype7")
P249_T_Clonotype_1 <- c("TIPC249-clonotype1")
P249_T_Clonotype_2 <- c("TIPC249-clonotype2")
P249_T_Clonotype_3 <- c("TIPC249-clonotype3")
P249_T_Clonotype_6 <- c("TIPC249-clonotype6")
P249_T_Clonotype_7 <- c("TIPC249-clonotype7")
P249_T_Clonotype_9 <- c("TIPC249-clonotype9")

Tumor_reactive_T_cells <- c("CXCL13")

Adipocytes <- c("VWF")

Classical_pancreatic_signature <- c("AGR2","CLDN18","CTSE","GPX2","TFF1","TSPAN8","GATA6")

Basal_pancreatic_signature <- c("KRT5")


library(data.table)

# put all your vectors into a named list
cell_signatures <- list(
    B_cells = B_cells,
    Memory_B_cells = Memory_B_cells,
    Plasmablasts = Plasmablasts,
    Plasma_cells = Plasma_cells,
    Naive_B_cells = Naive_B_cells,
    

    

    T_cells = T_cells,
    Gamma_delta_T_cells = Gamma_delta_T_cells,
    CD4_T_cells = CD4_T_cells,
    Tregs = Tregs,
    Naive_T_cells = Naive_T_cells,
    Memory_T_cells = Memory_T_cells,


    CD8_T_cells = CD8_T_cells,
   
    Tumor_reactive_T_cells = Tumor_reactive_T_cells,
    P309_T_Clonotype_1 = P309_T_Clonotype_1,
    P309_T_Clonotype_3 = P309_T_Clonotype_3,
    P309_T_Clonotype_4 = P309_T_Clonotype_4,
    P309_T_Clonotype_5 = P309_T_Clonotype_5,
    P309_T_Clonotype_6 = P309_T_Clonotype_6,
    P309_T_Clonotype_7 = P309_T_Clonotype_7,
    P249_T_Clonotype_1 = P249_T_Clonotype_1,
    P249_T_Clonotype_2 = P249_T_Clonotype_2,
    P249_T_Clonotype_3 = P249_T_Clonotype_3,
    P249_T_Clonotype_6 = P249_T_Clonotype_6,
    P249_T_Clonotype_7 = P249_T_Clonotype_7,
    P249_T_Clonotype_9 = P249_T_Clonotype_9,
    
    NK_cells = NK_cells,
    
    Basophils = Basophils,
    Mast_cells = Mast_cells,
#    Neutrophils = Neutrophils,
#    Eosinophils = Eosinophils,
#    Granulocytes = Granulocytes,
    
    Macrophages = Macrophages,
    Monocytes_classical = Monocytes_classical,
    Monocytes_nonclassical = Monocytes_nonclassical,
    Myeloid_DC = Myeloid_DC,
    Plasmacytoid_DCs = Plasmacytoid_DCs,
    
    Endothelial_cells = Endothelial_cells,
    Adipocytes = Adipocytes,
    
    Fibroblasts = Fibroblasts,



    Pancreatic_endocrine_cells = Pancreatic_endocrine_cells,
    Pancreatic_alpha_cells = Pancreatic_alpha_cells,
    Pancreatic_beta_cells = Pancreatic_beta_cells,
#    Pancreatic_delta_cells = Pancreatic_delta_cells,
    Pancreatic_pp_cells = Pancreatic_pp_cells,   
    Pancreatic_epsilon_cells = Pancreatic_epsilon_cells,

    
    Pancreatic_acinar_cells = Pancreatic_acinar_cells,
    Pancreatic_ductal_cells = Pancreatic_ductal_cells,
    PDAC_tumor_cells = PDAC_tumor_cells,
    Classical_pancreatic_signature = Classical_pancreatic_signature,
    Basal_pancreatic_signature = Basal_pancreatic_signature,

    Pancreatic_exocrine_cells = Pancreatic_exocrine_cells,    

    Pancreatic_stellate_cells = Pancreatic_stellate_cells
)



# convert list into long-form data.table
marker_genes.dt <- rbindlist(
    lapply(names(cell_signatures), function(sig) {
        data.table(cell.signature = sig, gene = cell_signatures[[sig]])
    })
)

rm(
    B_cells,
    Basophils,
    CD4_T_cells,
    CD8_T_cells,
    Endothelial_cells,
    Eosinophils,
    Fibroblasts,
    Gamma_delta_T_cells,
    Granulocytes,
    Macrophages,
    MAIT_T_cells,
    Mast_cells,
    Memory_B_cells,
    Memory_T_cells,
    Monocytes_classical,
    Monocytes_nonclassical,
    Myeloid_DC,
    Naive_B_cells,
    Naive_T_cells,
    Neutrophils,
    NK_cells,
    Plasmablasts,
    Plasma_cells,
    Plasmacytoid_DCs,
    Tregs,
    T_cells,
    Pancreatic_acinar_cells,
    Pancreatic_alpha_cells,
    Pancreatic_beta_cells,
    Pancreatic_delta_cells,
    Pancreatic_ductal_cells,
    Pancreatic_endocrine_cells,
    Pancreatic_epsilon_cells,
    Pancreatic_pp_cells,
    Pancreatic_exocrine_cells,
    Pancreatic_stellate_cells,
    PDAC_tumor_cells,
    P309_T_Clonotype_1,
    P309_T_Clonotype_3,
    P309_T_Clonotype_4,
    P309_T_Clonotype_5,
    P309_T_Clonotype_6,
    P309_T_Clonotype_7,
    P249_T_Clonotype_1,
    P249_T_Clonotype_2,
    P249_T_Clonotype_3,
    P249_T_Clonotype_6,
    P249_T_Clonotype_7,
    P249_T_Clonotype_9,
    Tumor_reactive_T_cells,
    Adipocytes,
    Classical_pancreatic_signature,
    Basal_pancreatic_signature
)

