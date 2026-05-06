# Standardized color palettes for Offringa PDAC project
# Author: David Severson
# Purpose: Centralized color schemes for consistent visualization
# Date: 2025-12-05

# Patient colors
patient_cols <- c(
  "309" = "green4",
  "249" = "purple3"
)

# Data type colors (nuclear vs cellular)
data_type_cols <- c(
  "nuclear" = "#1f77b4",    # Blue
  "cellular" = "#ff7f0e"    # Orange
)

# T cell clonotype colors (12 clonotypes)
clonotype_cols <- c(
  "P309 T Clonotype 3" = "#FF6B6B",
  "P249 T Clonotype 2" = "#4ECDC4",
  "P309 T Clonotype 5" = "#45B7D1",
  "P309 T Clonotype 6" = "#96CEB4",
  "P249 T Clonotype 3" = "#FFEAA7",
  "P309 T Clonotype 4" = "#DDA0DD",
  "P249 T Clonotype 9" = "#98D8C8",
  "P309 T Clonotype 7" = "#F7DC6F",
  "P249 T Clonotype 7" = "#BB8FCE",
  "P249 T Clonotype 6" = "#85C1E9",
  "P309 T Clonotype 1" = "#F8C471",
  "P249 T Clonotype 1" = "#82E0AA"
)

# Cell type colors (51 types with hard-coded hex colors)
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
  "Tumor Reactive T Cell Signature"     = "#99000d",
  "Unclassified" = "grey95"
)

# Cell class colors (higher-level groupings)
cellclass_cols <- c(
  # B lineage (blues)
  "B Cell Lineage"       = "#9ecae1",
  "Plasma B Cells"       = "#08519c",
  "Plasmablast"          = "#08306b",

  # T lineage (reds)
  "Naive T Cells"        = "#fcbba1",
  "Memory/Regulatory T Cells" = "#67000d",
  "Effector T Cells"     = "#cb181d",
  "NKT-like Cells"       = "#fb6a4a",

  # NK / NKT (purples)
  "NK Cells"             = "#54278f",

  # Granulocytes / allergy lineage (yellow/olive)
  "Eosinophils"          = "#fddc6c",
  "Mast Cells"           = "#CD919E",
  "Basophils"            = "#b35806",
  "Neutrophils"          = "#bdbd22",
  "Granulocytes"         = "#8c8c50",

  # Monocytes / macrophages (oranges)
  "Monocytes"            = "#fdae6b",
  "Macrophages"          = "#a63603",

  # DCs (teals)
  "Myeloid DCs"          = "#99d8c9",
  "Plasmacytoid DCs"     = "#2ca25f",

  # Stromal / vascular / other non-immune (greens)
  "Endothelial Cells"    = "#74c430",
  "Pericytes"            = "#41ab5f",
  "Myofibroblasts/Fibroblasts" = "#FFF8DC",
  "Adipocytes"           = "#31a334",

  # General epithelial (neutral)
  "Epithelial Cells"     = "#B3B3B3",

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
  "Tumor Reactive T Cell Signature"     = "#99000d",
  "Non_Reactive T Cell Signature"       = "#87CEFF",

  "Unclassified" = "#F2F2F2",
  "Doublets" = "#000000"
)

# Broad lineage classes (most frequently visualized - from original cellbroadclass_cols)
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
  "Mesenchymal Cells" =  "#FFF8DC",

  # Signatures (dark neutrals)
  "Pancreatic Malignant Cell Signature" = "#1a1a1a",
  "Classical Pancreatic Signature"      = "#4d4d4d",
  "Basal Pancreatic Signature"          = "#7f7f7f",
  "Tumor Reactive T Cell Signature"     = "#99000d",
  "Non_Reactive T Cell Signature"       = "#87CEFF"
)

# Nuclear-specific cell classes (preserved from original nucclass_cols)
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
  "Tumor Reactive T Cell Signature"     = "#99000d",
  "Non_Reactive T Cell Signature"       = "#87CEFF",

  "Unclassified"="#F2F2F2",
  "Ambiguous"= "#000000"
)

# Nuclear broad lineage classes (from original nucbroadclass_cols)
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

#' Get color palette for specified category
#'
#' @param category Character string: "patients", "clonotypes", "celltypes", "cellclasses",
#'   "broadclasses", "nucbroadclass_cols", "lineages", "nucclass_cols", "cellular_cellclasses", "data_types"
#' @return Named vector of colors
#' @export
get_color_palette <- function(category = c("patients", "clonotypes", "celltypes", "cellclasses",
                                           "broadclasses", "nucbroadclass_cols", "lineages", "nucclass_cols",
                                           "cellular_cellclasses", "data_types")) {
  category <- match.arg(category)

  switch(category,
    "patients" = patient_cols,
    "clonotypes" = clonotype_cols,
    "celltypes" = celltype_cols,
    "cellclasses" = cellclass_cols,
    "broadclasses" = cellbroadclass_cols,  # Most frequently visualized broad classes
    "nucbroadclass_cols" = nucbroadclass_cols,  # Nuclear broad classes
    "lineages" = lineage_cols,
    "nucclass_cols" = nucclass_cols,
    "cellular_cellclasses" = cellular_cellclass_cols,
    "data_types" = data_type_cols
  )
}

#' Get ordered cell class names for consistent plotting
#'
#' @param level Character string: "detailed", "broad", "nuclear_broad", "nuclear", "cellular", "lineages"
#' @return Character vector of cell class names in display order
#' @export
get_cell_class_order <- function(level = c("detailed", "broad", "nuclear_broad", "nuclear", "cellular", "lineages")) {
  level <- match.arg(level)

  switch(level,
    "detailed" = cell_dominant_class_order,
    "broad" = names(cellbroadclass_cols),
    "nuclear_broad" = names(nucbroadclass_cols),
    "nuclear" = names(nucclass_cols),
    "cellular" = names(cellular_cellclass_cols),
    "lineages" = names(lineage_cols)
  )
}

#' Get appropriate color palette based on data type and annotation level
#'
#' @param data_type Character string: "nuclear", "cellular", or "combined"
#' @param level Character string: "types", "classes", "broad", "nuclear_broad", or "lineages"
#' @return Named vector of colors
#' @export
get_data_type_colors <- function(data_type = c("nuclear", "cellular", "combined"),
                                 level = c("types", "classes", "broad", "nuclear_broad", "lineages")) {
  data_type <- match.arg(data_type)
  level <- match.arg(level)

  if (level == "types") {
    return(celltype_cols)  # Same for all data types
  }

  if (level == "broad") {
    return(cellbroadclass_cols)  # Most frequently visualized broad classes
  }

  if (level == "nuclear_broad") {
    return(nucbroadclass_cols)  # Nuclear-specific broad classes - most frequently visualized
  }

  if (level == "lineages") {
    return(lineage_cols)  # Same for all data types
  }

  # Class level - depends on data type
  switch(data_type,
    "nuclear" = nucclass_cols,
    "cellular" = cellular_cellclass_cols,
    "combined" = cellclass_cols  # General classes for combined data
  )
}