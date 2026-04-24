.libPaths("../data/00_raw/00_Rlibs/")
library(Seurat)
library(tidyverse)
library(data.table)
outpath = '../IBC_paper/data/data_objects/'


# load myeloid dataset
load(file =  "../IBC_paper/data/data_objects/3_myeloid/myeloid_seurat.Rdata")

# # load reference dataset
# MNPverse = read_rds("../data/08_pan_analysis/230713_plots_figure_outline_IBC/3_myeloid/reference_datasets/2021_MNP_Verse.RDS")
# table(MNPverse$Clusters)
# 
# # set assays correctly
# DefaultAssay(MNPverse) = 'integrated'
# DefaultAssay(myeloid) = 'RNA'
# 
# anchors <- FindTransferAnchors(reference = MNPverse, query = myeloid,
#                                dims = 1:30, reference.reduction = "pca", features = rownames(MNPverse)[rownames(MNPverse) %in% rownames(myeloid)]) # use only shared features
# predictions <- TransferData(anchorset = anchors, refdata = MNPverse$Clusters,
#                             dims = 1:30)
# myeloid$MNP_predictions <- predictions$predicted.id
# 
# rm(MNPverse)
# gc()


momac_verse = read_rds("../data/08_pan_analysis/230713_plots_figure_outline_IBC/3_myeloid/reference_datasets/2021_MoMac_VERSE.RDS")
table(momac_verse$Clusters)

#subset reference to relevant cells
momac_verse_bc = subset(momac_verse, subset = Status == "Cancer" & Tissue == "Breast")
momac_verse_bc = subset(momac_verse_bc, subset = Clusters %in% c("Tcell doublets -9"), invert = T)

DefaultAssay(momac_verse_bc) = 'integrated'
DefaultAssay(myeloid) = 'RNA'

anchors <- FindTransferAnchors(reference = momac_verse_bc, query = myeloid,
                               dims = 1:30, reference.reduction = "pca", features = rownames(momac_verse_bc)[rownames(momac_verse_bc) %in% rownames(myeloid)]) # use only shared features
predictions <- TransferData(anchorset = anchors, refdata = momac_verse_bc$Clusters,
                            dims = 1:30)
myeloid$momac_predictions <- predictions$predicted.id





save(myeloid, file =  "../IBC_paper/data/data_objects/3_myeloid/myeloid_seurat.Rdata")
