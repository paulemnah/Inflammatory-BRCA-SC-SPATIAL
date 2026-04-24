# create a dataset that is balanced in terms of molecular 
# breast cancer subtypes.

.libPaths("../data/00_raw/00_Rlibs/")
library(Seurat)
library(tidyverse)



###### create a dataset for IBC and NST balanced in terms of cells per molecular subtype

load(file='../IBC_paper/data/data_objects/raw/SK_ref_seurat_unharmonised_all_cells.Rdata')

SKref_harmonised = subset(SKref_harmonised, subset = samplenumber == "tumor02", invert = T)
table(SKref_harmonised$samplenumber, useNA = "ifany")


# do the subsetting
IBC = subset(SKref_harmonised, subset = bc_type == 'IBC')
NST = subset(SKref_harmonised, subset = bc_type == 'NST')
rm(SKref_harmonised)
gc()
Idents(NST) = NST$bc_type # all Idents will be NST, so the downsampling will not be biased 
NST_HR = subset(NST, subset = subtype == 'HR+', downsample = sum(IBC$subtype == 'HR+'))
NST_HER2 = subset(NST, subset = subtype == 'HER2+', downsample = sum(IBC$subtype == 'HER2+'))
NST_TNBC = subset(NST, subset = subtype == 'TNBC', downsample = sum(IBC$subtype == 'TNBC'))

SKref_IBC_balanced = merge(x = IBC, y = c(NST_HR,NST_HER2,NST_TNBC))




# SCtransform data 
SKref_IBC_balanced <- SKref_IBC_balanced %>%
  SCTransform(vst.flavor = "v2", assay = 'RNA') %>%
  RunPCA(npcs = 30, verbose = FALSE)

# harmonise data
SKref_IBC_balanced <- SKref_IBC_balanced %>% 
  harmony::RunHarmony('batch', plot_convergence = TRUE, assay.use = 'SCT')

# run dimensionality reduction and clustering 
SKref_IBC_balanced <- SKref_IBC_balanced %>% RunUMAP(reduction = "harmony", dims = 1:20)
SKref_IBC_balanced <-    FindNeighbors(SKref_IBC_balanced, reduction = "harmony", dims = 1:20)
SKref_IBC_balanced <-  FindClusters(SKref_IBC_balanced, resolution = 0.1) 





save(SKref_IBC_balanced, file = '../IBC_paper/data/data_objects/raw/SK_ref_IBC_balanced_unlabelled.Rdata')


print('Creation of sub-datasets done. Stopping now.')
stop()