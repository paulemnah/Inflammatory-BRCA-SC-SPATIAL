.libPaths("../data/00_raw/00_Rlibs/")
library(Seurat)
library(tidyverse)
library(data.table)
outpath = '../IBC_paper/data/data_objects/'

load("../IBC_paper/data/data_objects/raw/SK_ref_IBC_balanced_annotated.Rdata")
T_NK = subset(SKref_IBC_balanced, subset = cell_type == 'T/NK cell')

# sctransform and recluster with harmony batch correction
T_NK <- SCTransform(T_NK, vst.flavor = "v2", verbose = FALSE) %>%
  RunPCA(npcs = 30, verbose = FALSE) %>%
  harmony::RunHarmony(group.by.vars = 'study') %>%
  RunUMAP(reduction = "harmony", dims = 1:30, verbose = FALSE) %>%
  FindNeighbors(reduction = "harmony", dims = 1:30, verbose = FALSE)

T_NK = FindClusters(T_NK, resolution = 0.5, verbose = T)



# label from reference dataset
load("/omics/odcf/analysis/OE0285_projects/bc_microenvironment/data/05_reference_datasets/Tietscher_etal_NatComm_2023_BC_TCell/TCell_ref_tietscher.Rdata")

# drop 'none' and 'unassigned' levels
tcellref.combined.sct = subset(tcellref.combined.sct, subset  = Tcell_metacluster == 'none', invert = T )
tcellref.combined.sct = subset(tcellref.combined.sct, subset  = Tcell_metacluster == 'unassigned', invert = T )
table(tcellref.combined.sct$Tcell_metacluster)



DefaultAssay(tcellref.combined.sct) = 'integrated'
DefaultAssay(T_NK) = 'SCT'

tcellref.combined.sct = RunPCA(tcellref.combined.sct, npcs = 30, verbose = F)  %>%
  harmony::RunHarmony(group.by.vars = 'sample')


anchors <- FindTransferAnchors(reference = tcellref.combined.sct, query = T_NK,
                               dims = 1:30, reference.reduction = "harmony", features = rownames(tcellref.combined.sct)[rownames(tcellref.combined.sct) %in% rownames(T_NK)]) # use only shared features


# predict
predictions <- TransferData(anchorset = anchors, refdata = tcellref.combined.sct$Tcell_metacluster,
                            dims = 1:30)
T_NK$Tref_predictions <- predictions$predicted.id

table(T_NK$Tref_predictions)


dir.create("../IBC_paper/data/data_objects/4_T_NK")
save(T_NK, file =  "../IBC_paper/data/data_objects/4_T_NK/T_NK_seurat.Rdata")
