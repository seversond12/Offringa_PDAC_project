# Consolidated cell type gene signatures for Offringa PDAC project
# Author: David Severson
# Purpose: Single source of truth for all gene signatures with multiple levels
# Date: 2025-12-05

library(data.table)

# Long signatures (comprehensive, 30+ genes per type)
create_long_signatures <- function() {
  # Immune & stromal cell type signatures
  B_cells <- c("ACTB","ADAM28","ARPC3","BANK","CCR6","CCR7","CD19","CD27","CD37","CD38","CD40","CD74","CD79A","CD79B","CD80","CD86","CXCR4","FCMR","FCRL3","GPR183","ICOSLG","IGKC","IGHM","IGHG1","IGHG2","IGHG3","IGHG4","IGLC3","IL15","IL23A","IRF4","JCHAIN","LTB","MS4A1","MZB1")

  Basophils <- c("CCR3","CD274","CD47","CDK12","CDKN2C","CDKN2D","CORO1A","COTL1","CPA3","CSF1","CTSB","CTSD","CXCR4","DCN","EPOR","FCER1A","FCGR2B","GATA2","GLIPR2","GPR183","GPR34","HGPDS","IDO1","IL13","IL15","IL2RA","IL4","IQGAP2","ISG15","ITGAM","ITGAX","JAK2","KIT","LUM","MS4A2","KRT86","NLRP3")

  CD4_T_cells <- c("CCR4","CCR7","CD2","CD3D","CD3E","CD4","CD40LG","CENPV","IL23A","IL2RG","IL7R","IQGAP2","JAK3","JUN","KLRB1","LAG3","LCK","LTB","ICOS")

  CD8_T_cells <- c("CCR7","CD2","CD3D","CD3E","CD8A","CENPV","GZMA","GZMB","IL23A","IL2RG","IL7R","IQGAP2","JAK3","JUN","KLRB1","KLRD1","LAG3","LCK","LTB","CD96","ICOS")

  Endothelial_cells <- c("CCL14","CCL21","CD74","CD79B","CDK1","CDK2","CTSB","CXCL12","CXCL3","ENTPD1","FADD","FGF2","FLT1","ICAM1","ID1","IFIT2","IFIT3","IFITM3","IFNGR1","IL1R1","IL4R","IRF3","ITGA1","JAK1","JAK2","LAMP1","MET","MGP","ESM1","IL33","PECAM1","TCF4","VWF")

  Eosinophils <- c("CCL11","CCR3","CCR5","CD47","CDK12","CDKN1B","CDKN2C","CDKN2D","CEACAM1","CLEC12A","CORO1A","COTL1","CSF1","CTSD","CXCR4","ENTPD1","EPOR","FGR","GLIPR2","GPR34","HIF1A","ID2","IDO1","IFIT3","IFNGR1","IGFBP7","ISG15","ITGAM","ITGAX","JAK2","KIT","NLRP3")

  Fibroblasts <- c("AIRE","ARID1A","C1QBP","C1S","CCL11","CCL13","CCL19","CCL26","CD276","CDK12","CDK2","CDK4","CDKN2B","CDX1","CENPF","CENPV","CMKLR1","CXCL10","CXCL12","CXCL14","CXCL9","DCN","DERL3","EGFR","EGR3","FADD","FAS","FEZ1","FGF2","FN1","IFITM3","IGFBP7","IL13RA2","IL6","IRF3","ITGA1","ITGAE","JAK2","LAMP1","LUM","MKI67","COL10A1","COL11A1","FAP","GEM","MMP11","POSTN","THBS1","TIMP1")

  Gamma_delta_T_cells <- c("CD2","CD247","CD3D","CD3E","CD40LG","CDK4","CST7","CTSW","CX3CR1","DUSP2","EOMES","ERBB2","FASLG","FEZ1","FGR","FLT3LG","GNLY","GZMA","GZMH","GZMK","CCR5","IL10RA","IL12RB2","IL15RA","IL23A","IL2RB","IL2RG","IL7R","IQGAP2","JAK3","JUN","KLRB1","KLRC1","KLRD1","LAG3","LCK","LTB","CD160","ICOS")

  Granulocytes <- c("CCR1","CCR3","CD47","CDK12","CDKN2C","CDKN2D","CORO1A","COTL1","CSF1","CTSD","CXCR4","ENTPD1","EPOR","GLIPR2","HIF1A","IDO1","IFIT2","IFIT3","IL18","IFG1","ITGAM","LYST","NLRP3","SLC2A3")

  Macrophages <- c("AIF","APOE","C1QB","CCL2","CCL20","CCL3","CCL3L1","CCL4","CCL7","CCR1","CCR2","CCR5","CD163","CD37","CXCL5","CXCR2","CXCR5","FABP3","FCER2","FCGR1A","FCGR2A","FCGR2B","FCGR3A","FGR","FOS","GLIPR2","GPR183","GPR34","HAVCR2","IFNGR1","IL10","IL10RA","IL1A","IL1B","IL7R","IRF8","ITGAE","ITGAX","LILRA5","LILRB2","LILRB4","MARCO","MCEMP1","MMP12","MPEG1","NCEH1","HMOX1","NLRP3","RETN","SPP1","TIMP1")

  MAIT_T_cells <- c("CCR6","CD2","CD247","CD28","CD3D","CD40LG","CD8A","CDK4","CDKN1B","CXCR6","DGKA","EOMES","FEZ1","FKBP11","FLT3LG","GPR171","GZMA","GZMK","CCR5","IL15RA","IL23A","IL2RG","IL7R","IQGAP2","ITGAE","JAK3","JUN","KIT","KLRB1","LAG3","LCK","LTB","ICOS")

  Mast_cells <- c("ACTB","ANXA1","AREG","CD274","CD37","CPA3","CSF1","CST7","CXCL16","EPOR","FCER1A","FOS","GATA2","HPGDS","IL18","IL4R","IRF5","JUNB","KIT","LIF","MS4A2","SLC2A3")

  Memory_B_cells <- c("CCR6","CD19","CD1a","CD1c","CD27","CD38","CD40","CD74","CD79A","CD79B","CD80","CD83","CD86","CDK4","CDKN2D","CEACAM6","CXCR4","CXCR5","FCGR2B","FCMR","FCRL3","GPR183","ICOSLG","IGHG1","IGHG3","IGHG4","IGHM","IGKC","IGLC3","IL15","IL23A","IL4R","IL6","IRF4","JCHAIN","LTB","MS4A1","ACP5")

  Memory_CD4_T_cells <- c("CD2","CD247","CD27","CD28","CD3D","CD3E","CD4","CD40LG","CD47","CDKN1B","CENPV","CXCR3","CXCR5","DGKA","FHIT","FLT3LG","GATA3","GPR183","IL10RA","IL15RA","IL2","IL23A","IL2RG","IL7R","IQGAP2","ITGAE","JAK3","JUN","KLRB1","LAG3","LCK","LTB","CCR8","ICOS")

  Memory_CD8_T_cells <- c("CD2","CD247","CD27","CD28","CD3D","CD3E","CD47","CD8A","CD8B","CDKN1B","CDKN2A","CENPV","CST7","CTSW","CXCR3","DGKA","DUSP2","EOMES","FLT3LG","GNLY","GZMA","GZMB","GZMH","GZMK","CCR5","IL10RA","IL15RA","IL23A","IL2RG","IL7R","IQGAP2","ITGAE","JAK3","JUN","KLRB1","KLRD1","LAG3","LCK","LTB","ICOS")

  Monocytes_classical <- c("CCL19","CD14","CD163","CD1a","CD1c","CD4","CD44","CD68","CD74","CD83","CD86","CDKN1A","CDKN2B","CDKN2D","CLEC10A","CLEC12A","CORO1A","COTL1","CTNNB1","CTSB","CTSD","CXCL1","CXCL10","CXCL16","CXCL2","CXCL3","DUSP2","ENTPD1","EPOR","FCGR1A","FCGR2A","FGR","FOS","G0S2","GLIPR2","HAVCR2","ICAM1","ID1","ID2","IFNGR1","BATF3","IL10","IL10RA","IL15","IL15RA","IL18","IL1B","IRF5","ITGAM","ITGAX","JAK2","JUN","LILRA5","LILRB2","MIS18BP1","MPEG1","NCEH1","HMOX1","NLRP3","RETN","TIMP1")

  Monocytes_nonclassical <- c("CCL19","CD4","CD44","CD47","CD68","CD74","CD79B","CD83","CD86","CDKN1A","CDKN1C","CDKN2B","CDKN2D","CEACAM1","CLEC12A","CORO1A","COTL1","CSF1R","CTNNB1","CTSB","CTSD","CTSL","CX3CR1","CXCL10","CXCL16","EPOR","FCGR2A","FCGR3A","FGR","HAVCR2","ICAM1","IFITM3","IFNGR1","BATF3","IL10","IL10RA","IL15","IL18","IRF5","ITGAX","JAK2","LILRA5","LILRB2","LY6E","MIS18BP1","MPEG1","NCEH1","HMOX1","NLRP3","RETN","TIMP1")

  Myeloid_DC <- c("CD163","CD1a","CD1c","CD4","CD47","CD68","CD74","CD83","CD86","CDKN1A","CLEC10A","CORO1A","COTL1","CTNNB1","CTSB","FCGR2B","GPR183","HAVCR2","ICAM1","ID1","IFNGR1","IGFBP7","BATF3","IL10","IL18","IRF4","IRF5","ITGAX","JAK2","MPEG1","NCEH1","CLEC9A","IDO2","LAYN","LMNA")

  Naive_B_cells <- c("CCR6","CCR7","CD19","CD1a","CD1c","CD27","CD38","CD40","CD74","CD79A","CD79B","CD83","CDK4","CDK6","CDKN1A","CDKN2A","CEACAM6","CEACAM8","CXCR4","CXCR5","DERL3","ENTPD1","FCER2","FCGR2B","FCMR","FCRL3","ICOSLG","IGHM","IGKC","IGLC3","IL15","IL23A","IL4R","IL6","IRF8","JCHAIN","LTB","MS4A1","MZB1","BTLA")

  Naive_CD4_T_cells <- c("CCR7","CD247","CD274","CD28","CD3D","CD3E","CD4","CD40LG","CD44","CDK12","CDK2","CDK4","CDK6","CENPV","CSF1","CXCR3","CXCR4","DGKA","DUSP2","FASLG","FLT3LG","GATA3","IL2","IL23A","IL2RG","IL7R","IQGAP2","JAK3","JUN","KLRB1","LAG3","LCK","LIF","LTB","BTLA","ICOS")

  Naive_CD8_T_cells <- c("CCR7","CD247","CD27","CD274","CD3D","CD3E","CD44","CD8A","CD8B","CDK12","CDK4","CENPV","CSF1","CXCr3","CXCR4","DGKA","DUSP2","EOMES","FHIT","FLT3LG","GNLY","GZMA","GZMB","GZMH","IL23A","IL2RG","IL7R","IQGAP2","JAK3","JUN","KLRB1","KLRD1","LAG3","LCK","LIF","LTB","ICOS")

  Neutrophils <- c("CD274","CD47","CDK12","CDKN1B","CDKN2D","CEACAM1","CEACAM6","CEACAM8","CORO1A","COTL1","CSF1","CTSD","CXCL1","CXCL16","CXCL6","CXCR1","CXCR2","CXCR4","DCN","EGR3","ENTPD1","EPOR","FADD","FAS","FCGR1A","FCGR2A","FGR","FOS","G0S2","GLIPR2","HIF1A","ICAM1","IDO1","IFIT2","IFIT3","IFITM3","IFNGR1","IL18","IL1B","IL1RAP","IL2RG","IL4R","ISG15","ITGAM","ITGAX","JAK1","LAMP2","LILRA5","MMP9","CSF3R","CXCL8","LYST","SLC2A3")

  NK_cells <- c("AREG","BCL2","CCL28","CCL3","CCL4","CCL5","CCR7","CD2","CD247","CD38","CD3E","CD47","CDK1","CDK12","CDKN2C","CDKN2D","CMKLR1","CST7","CTNNB1","CTSD","CTSW","CX3CR1","CXCR1","CXCR2","CXCR3","EOMES","ERBB2","FADD","FCGR3A","FEZ1","GNLY","GZMA","GZMB","GZMH","GZMK","HAVCR2","ID2","IFNL1","IGFBP7","IL12RB2","IL1R1","IL2RB","IL2RG","ITGAM","JAK1","JAK3","JUNB","KLRB1","KLRC1","KLRD1","LCK","NCAM1","CD160","KIR2DL4","KLRC2")

  Plasmablasts <- c("CD19","CD27","CD38","CD79A","CDK1","CDK2","CDK4","CDK6","CDKN2A","CENPF","CENPV","DERL3","DUSP2","ENTPD1","FKBP11","IGHG1","IGHG2","IGHG3","IGHG4","IGHM","IGLC3","IRF4","JCHAIN","MKI67","MS4A1","MZB1")

  Plasma_cells <- c("ADAM28","BCL2","CD27","CD38","CD79A","CHIT1","DERL3","FKBP11","IGHG1","IGHG2","IGHG3","IGHG4","IGLC3","IRF4","JCHAIN","MS4A1","MZB1")

  Plasmacytoid_DCs <- c("CD4","CD68","CD74","CDK2","CDK4","CDKN2C","CDKN2D","CMKLR1","CTSB","CXCR3","DERL3","FCGR2B","GPR183","GZMB","IRF4","IRF8","LILRA4","LILRB4","MPEG1","MZB1","IGFLR1","KRT5","TCF4")

  Tregs <- c("CCR4","CCR6","CD2","CD247","CD27","CD28","CD3D","CD3E","CD4","CD44","CD47","CD80","CDK1","CDKN1B","CDKN2A","CDKN2C","CEACAM1","CENPF","CTLA4","FAS","FOXP3","GATA3","IL10RA","IL12RB2","IL23A","IL2RA","IL2RB","IL2RG","IL7R","IQGAP2","IRF3","ITGAE","JAK3","JUN","KLRB1","LAG3","LCK","LTB","CCR8","ICOS","LAYN","LMNA")

  T_cells <- c("ACTB","AKT1","ANXA1","ARG1","ARPC5","BCL2","BRAF","CCL4","CCL5","CCR1","CCR4","CCR5","CCR7","CD2","CD247","CD27","CD28","CD3D","CD3E","CD4","CD8A","CD8B","CENPV","DGKA","IL23A","IL2RG","IL7R","IQGAP2","JAK3","JUN","KLRB1","LAG3","LCK","LTB","ICOS")

  # Pancreatic & tumor-related
  Pancreatic_acinar_cells <- c("ANPEP","ARID1A","CCL28","CD276","CD44","CDX2","CENPV","CTSB","CTSD","CXCL11","CXCL12","CXCL6","CXCR2","EGF","EPCAM","EPO","EPOR","ERBB2","ERBB3","ID4","IFIT3","IL12RB2","IL1R1","IL22RA1","IRF3","JAK1","LAMP1","LAMP3","MET","NCEH1","AGR2","DUSP4","MUC1")

  Pancreatic_alpha_cells <- c("ARID1A","CD276","CD44","CDKN2A","CFC1","CTSB","CTSD","CTSL","ENTPD1","EPCAM","EPOR","ERBB4","FADD","GLIPR2","HIF1A","ID4","LAMP1","MIS18BP1","NCAM1","ARX","CHGA","CLDN18","FAP")

  Pancreatic_beta_cells <- c("ARG1","ARID1A","C1QBP","CCND1","CD14","CDK4","CDKN1B","CDKN1C","CDKN2A","CFC1","CTSL","CXCL11","EPCAM","EPOR","ESR1","FADD","HIF1A","ID4","IFNGR1","ITGAE","LAMP1","LAMP2","MIS18BP1","CHGA","DUSP4","MAFA","NECTIN2","RBP4")

  Pancreatic_delta_cells <- c("ARID1A","CDKN1C","CFC1","CTSB","CTSL","EPCAM","EPOR","ERBB4","FADD","HIF1A","ID4","LAMP1","NCEH1","CHGA","MAFA","RBP4")

  Pancreatic_ductal_cells <- c("ARID1A","C1QBP","C1R","C1S","CCL15","CCL2","CCL20","CCL28","CCL7","CCND1","CD2","CD276","CD37","CD44","CD47","CD74","CDK2","CDK4","CDKN1B","CDKN1C","CDKN2B","CDX2","CEACAM6","CENPV","CSF1","CXCL1","CXCL10","CXCL11","CXCL2","CXCL3","CXCL6","EGFR","EPCAM","ERBB2","ERBB3","ERBB4","FADD","FHIT","FOS","HIF1A","ICAM1","ID1","ID4","IFIT2","IFIT3","IFITM3","IGFBP7","IL18","IL1R1","IL1RAP","IL4R","IL6","IQGAP2","IRF3","ITGAE","JAK1","JUNB","LAMP1","LAMP2","LIF","LY6E","MET","NCAM1","NCEH1","AGR2","ANXA2","CEACAM7","CFTR","CTSE","GATA6","GEM","GPX2","KRT19","LCN2","NECTIN2","SPP1","TSPAN8","VCAM1")

  Pancreatic_endocrine_cells <- c("C1QBP","CCL21","CCL5","CD2","CD247","CD27","CD37","CD3D","CD3E","CD47","CFC1","CPA3","CTNNB1","CXCR3","ESR1","FASLG","GNLY","GZMA","GZMB","IL6","KLRB1","KLRD1","LAG3","MS4A2","ARX","CHGA","PPY","RBP4")

  Pancreatic_epsilon_cells <- c("GHRL")

  Pancreatic_pp_cells <- c("PPY")

  Pancreatic_exocrine_cells <- c("ARID1A","ATM","BRAF","CCL15","CCL2","CCL21","CD2","CD3E","CD44","CD47","CDKN1B","CDKN2B","CDX1","CENPV","CSF1","CXCL10","CXCL2","CXCL3","CXCL9","DERL3","DGKA","DMBT1","EGF","EGFR","EGR3","EPO","EPOR","ERBB2","ERBB3","FADD","FHIT","FKBP11","FOS","GATA2","HIF1A","ICAM1","ID1","ID4","IFITM3","IGFBP7","IL18","IL1R1","IL1RAP","IL22RA1","IL4R","IL6","IQGAP2","IRF3","ITGAE","JAK1","JUNB","LAMP1","LAMP2","LTB","MET","MMP12","NCEH1","AGR2","AMY2A","GPX2","KRT19","MUC1")

  Pancreatic_stellate_cells <- c("ACTA2","APOE","ARID1A","C1R","C1S","CCL11","CCL13","CCL2","CCL26","CD44","CDK4","CDK1C","CDKN2B","CDX1","CSF1","CTSL","CXCL10","CXCL12","CXCL13","CXCL14","DCN","EGFR","FAS","FHIT","FN1","G0S2","GLIPR2","ICAM1","ID4","IFITM3","IGFBP7","IL1R1","ITGA1","JAK1","JUNB","LUM","LY6E","MGP","COL10A1","GEM","IL33","MUC1","TIMP1")

  PDAC_tumor_cells <- c("KRAS","G12D","TP63","KRT5","GATA6")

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

  Tumor_reactive_T_cells <- c("AC234829.4","CXCL13")

  Adipocytes <- c("ADIPOQ","VWF")

  Classical_pancreatic_signature <- c("AGR2","CLDN18","CTSE","GPX2","TFF1","TSPAN8","GATA6")

  Basal_pancreatic_signature <- c("KRT5","TP53")

  # Return as named list
  list(
    B_cells = B_cells,
    Basophils = Basophils,
    CD4_T_cells = CD4_T_cells,
    CD8_T_cells = CD8_T_cells,
    Endothelial_cells = Endothelial_cells,
    Eosinophils = Eosinophils,
    Fibroblasts = Fibroblasts,
    Gamma_delta_T_cells = Gamma_delta_T_cells,
    Granulocytes = Granulocytes,
    Macrophages = Macrophages,
    MAIT_T_cells = MAIT_T_cells,
    Mast_cells = Mast_cells,
    Memory_B_cells = Memory_B_cells,
    Memory_CD4_T_cells = Memory_CD4_T_cells,
    Memory_CD8_T_cells = Memory_CD8_T_cells,
    Monocytes_classical = Monocytes_classical,
    Monocytes_nonclassical = Monocytes_nonclassical,
    Myeloid_DC = Myeloid_DC,
    Naive_B_cells = Naive_B_cells,
    Naive_CD4_T_cells = Naive_CD4_T_cells,
    Naive_CD8_T_cells = Naive_CD8_T_cells,
    Neutrophils = Neutrophils,
    NK_cells = NK_cells,
    Plasmablasts = Plasmablasts,
    Plasma_cells = Plasma_cells,
    Plasmacytoid_DCs = Plasmacytoid_DCs,
    Tregs = Tregs,
    T_cells = T_cells,
    Pancreatic_acinar_cells = Pancreatic_acinar_cells,
    Pancreatic_alpha_cells = Pancreatic_alpha_cells,
    Pancreatic_beta_cells = Pancreatic_beta_cells,
    Pancreatic_delta_cells = Pancreatic_delta_cells,
    Pancreatic_ductal_cells = Pancreatic_ductal_cells,
    Pancreatic_endocrine_cells = Pancreatic_endocrine_cells,
    Pancreatic_epsilon_cells = Pancreatic_epsilon_cells,
    Pancreatic_pp_cells = Pancreatic_pp_cells,
    Pancreatic_exocrine_cells = Pancreatic_exocrine_cells,
    Pancreatic_stellate_cells = Pancreatic_stellate_cells,
    PDAC_tumor_cells = PDAC_tumor_cells,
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
    Tumor_reactive_T_cells = Tumor_reactive_T_cells,
    Adipocytes = Adipocytes,
    Classical_pancreatic_signature = Classical_pancreatic_signature,
    Basal_pancreatic_signature = Basal_pancreatic_signature
  )
}

# Short signatures (medium-length, optimized for general use)
create_short_signatures <- function() {
  # Immune & stromal cell type signatures
  B_cells <- c("CD19","CD37","IGKC")
  Memory_B_cells <- c("CD27")
  Naive_B_cells <- c("IGHM","CD19","MS4A1","BTLA")
  Plasmablasts <- c("CD38","MKI67","IRF4")
  Plasma_cells <- c("MZB1")

  T_cells <- c("CD3D","CD3E","CD2", "LAG3")
  CD4_T_cells <- c("CD4", "CCR4","ICOS")
  CD8_T_cells <- c("CD8A","GZMA","GZMB","KLRB1","KLRD1")
  Naive_T_cells <- c("CCR7","SELL","LEF1")
  Memory_T_cells <- c("CD28", "IL7R", "CXCR3","CXCR5", "IL15RA", "IL2RG")
  Gamma_delta_T_cells <- c("CTSW","DUSP2","EOMES","FASLG")
  MAIT_T_cells <- c("KLRB1","CXCR6","GZMK","EOMES")

  Endothelial_cells <- c("ICAM1","PECAM1","TCF4","VWF")
  Eosinophils <- c("CCR3","EPOR")
  Basophils <- c("GATA2","KRT86")
  Fibroblasts <- c("DCN","FN1","POSTN","THBS1")
  Granulocytes <- c("CCR1","CCR3","EPOR","LYST")
  Mast_cells <- c("KIT","FCER1A","MS4A2","CPA3")

  Macrophages <- c("APOE","C1QB","MARCO","SPP1","FCGR2A","FCGR2B","FCGR3A")
  Monocytes_classical <- c("CD14","CD163","FCGR1A","IL1B")
  Monocytes_nonclassical <- c("CD47","LY6E","IL10","LILRB2")
  Myeloid_DC <- c("CD1c","CD1a","CLEC10A","CLEC9A")
  Plasmacytoid_DCs <- c("LILRA4","TCF4","IRF8")
  Neutrophils <- c("CEACAM8","CSF3R")
  NK_cells <- c("NCAM1","EOMES","GNLY")
  Tregs <- c("FOXP3","IL2RA","CTLA4","CCR8")

  # Pancreatic & tumor-related
  Pancreatic_acinar_cells <- c("ANPEP","AGR2","CTSB","MUC1")
  Pancreatic_alpha_cells <- c("ARX","CHGA","CLDN18","FAP")
  Pancreatic_beta_cells <- c("MAFA","CHGA","RBP4","NECTIN2")
  Pancreatic_delta_cells <- c("ERBB4")
  Pancreatic_ductal_cells <- c("CFTR","KRT19","CEACAM6","MUC1")
  Pancreatic_endocrine_cells <- c("KLRB1")
  Pancreatic_epsilon_cells <- c("GHRL")
  Pancreatic_pp_cells <- c("PPY")
  Pancreatic_exocrine_cells <- c("AMY2A","GPX2")
  Pancreatic_stellate_cells <- c("ACTA2","TIMP1")
  PDAC_tumor_cells <- c("KRAS","TP63","KRT5","GATA6")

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

  # Return as named list
  list(
    B_cells = B_cells,
    Memory_B_cells = Memory_B_cells,
    Naive_B_cells = Naive_B_cells,
    Plasmablasts = Plasmablasts,
    Plasma_cells = Plasma_cells,
    T_cells = T_cells,
    CD4_T_cells = CD4_T_cells,
    CD8_T_cells = CD8_T_cells,
    Naive_T_cells = Naive_T_cells,
    Memory_T_cells = Memory_T_cells,
    Gamma_delta_T_cells = Gamma_delta_T_cells,
    MAIT_T_cells = MAIT_T_cells,
    Endothelial_cells = Endothelial_cells,
    Eosinophils = Eosinophils,
    Basophils = Basophils,
    Fibroblasts = Fibroblasts,
    Granulocytes = Granulocytes,
    Mast_cells = Mast_cells,
    Macrophages = Macrophages,
    Monocytes_classical = Monocytes_classical,
    Monocytes_nonclassical = Monocytes_nonclassical,
    Myeloid_DC = Myeloid_DC,
    Plasmacytoid_DCs = Plasmacytoid_DCs,
    Neutrophils = Neutrophils,
    NK_cells = NK_cells,
    Tregs = Tregs,
    Pancreatic_acinar_cells = Pancreatic_acinar_cells,
    Pancreatic_alpha_cells = Pancreatic_alpha_cells,
    Pancreatic_beta_cells = Pancreatic_beta_cells,
    Pancreatic_delta_cells = Pancreatic_delta_cells,
    Pancreatic_ductal_cells = Pancreatic_ductal_cells,
    Pancreatic_endocrine_cells = Pancreatic_endocrine_cells,
    Pancreatic_epsilon_cells = Pancreatic_epsilon_cells,
    Pancreatic_pp_cells = Pancreatic_pp_cells,
    Pancreatic_exocrine_cells = Pancreatic_exocrine_cells,
    Pancreatic_stellate_cells = Pancreatic_stellate_cells,
    PDAC_tumor_cells = PDAC_tumor_cells,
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
    Tumor_reactive_T_cells = Tumor_reactive_T_cells
  )
}

# Cellular signatures (minimal, optimized for cellular Xenium data)
create_cellular_signatures <- function() {
  # Immune & stromal cell type signatures
  B_cells <- c("MKI67","CD19","CD37")
  Memory_B_cells <- c("CD27")
  Plasmablasts <- c("CD38","IRF4")
  Plasma_cells <- c("MZB1")
  Naive_B_cells <- c("BTLA", "MS4A1")

  T_cells <- c("CD3D","CD3E","CD2", "LAG3")
  CD4_T_cells <- c("CD4", "CCR4","ICOS")
  CD8_T_cells <- c("CD8A","GZMA","GZMB","FASLG", "KLRB1","KLRD1")
  Naive_T_cells <- c("CCR7","SELL","LEF1")
  Memory_T_cells <- c("CXCR5", "CD28", "IL7R", "CXCR3")
  Gamma_delta_T_cells <- c("CTSW","DUSP2")
  MAIT_T_cells <- c("KLRB1","CXCR6","GZMK")

  Endothelial_cells <- c("PECAM1","TCF4","VWF")
  Eosinophils <- c("EPOR")
  Basophils <- c("GATA2","KRT86")
  Fibroblasts <- c("FN1","POSTN", "DCN")
  Granulocytes <- c("CCR1")
  Mast_cells <- c("KIT","MS4A2","CPA3")

  Macrophages <- c("MARCO","SPP1", "FCGR3A","FCGR2B", "C1QB","FCGR2A")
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

  # Return as named list
  list(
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
}

#' Get gene signatures for cell type annotation
#'
#' @param level Character string specifying signature level: "long", "short", or "cellular"
#' @return Named list of gene signatures
#' @export
get_cell_type_signatures <- function(level = c("short", "long", "cellular")) {
  level <- match.arg(level)

  signatures <- switch(level,
    "long" = create_long_signatures(),
    "short" = create_short_signatures(),
    "cellular" = create_cellular_signatures()
  )

  # Convert to long-form data.table for compatibility
  marker_genes.dt <- rbindlist(
    lapply(names(signatures), function(sig) {
      data.table(cell.signature = sig, gene = signatures[[sig]])
    })
  )

  # Return both formats
  list(
    signatures = signatures,
    marker_genes = marker_genes.dt
  )
}

# For backward compatibility, create default marker_genes.dt
default_signatures <- get_cell_type_signatures("short")
marker_genes.dt <- default_signatures$marker_genes