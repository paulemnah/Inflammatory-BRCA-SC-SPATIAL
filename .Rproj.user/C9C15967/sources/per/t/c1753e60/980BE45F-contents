
.libPaths("../data/00_raw/00_Rlibs/")
library(Seurat)
library(tidyverse)

load(file = '../IBC_paper/data/data_objects/raw/SK_ref_IBC_balanced_unlabelled.Rdata')

DimPlot(SKref_IBC_balanced, label = T, group.by = 'SCT_snn_res.0.1')

# check celltypes
cell_color_marker = read.csv(file = "../IBC_paper/data/data_objects/230713_cell_colors_markers.csv")
DotPlot(SKref_IBC_balanced, features = unique(c(cell_color_marker$marker, 'MS4A2')))

table(SKref_IBC_balanced$SCT_snn_res.0.1, SKref_IBC_balanced$patient)
# set cell types properly
SKref_IBC_balanced$cell_type = SKref_IBC_balanced$SCT_snn_res.0.1 %>% as.factor %>%
  dplyr::recode(`0` = 'T/NK cell',
                `1` = 'epithelial/cancer cell',
                `2` = 'myeloid',
                `3` = 'plasmablast',
                `4` = 'fibroblast',
                `5` = 'epithelial/cancer cell',
                `6` = 'B cell',
                `7` = 'endothelial',
                `8` = 'plasmablast',
                `9` = 'mast cell/basophil')

SKref_IBC_balanced$major_lineage = NULL
SKref_IBC_balanced$celltype_major = NULL
SKref_IBC_balanced$celltype_minor = NULL
SKref_IBC_balanced$celltype_subset = NULL
SKref_IBC_balanced$Tcell_cluster = NULL
SKref_IBC_balanced$Tcell_metacluster = NULL
SKref_IBC_balanced$SCT_snn_res.0.5 = NULL

table(SKref_IBC_balanced$cell_type)


Idents(SKref_IBC_balanced)  = SKref_IBC_balanced$cell_type

# there are bugs later on with the heading 1229, so rename
SKref_IBC_balanced$patient[which(SKref_IBC_balanced$patient == '1229')] = 'CTC1229_2DDCDC'

save(SKref_IBC_balanced, file = '../IBC_paper/data/data_objects/raw/SK_ref_IBC_balanced.Rdata')
