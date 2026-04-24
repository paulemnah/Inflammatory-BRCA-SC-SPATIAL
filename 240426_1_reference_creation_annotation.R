.libPaths("../data/00_raw/00_Rlibs/")
library(Seurat)


# 1 load data objects
#    # my data
load(file = '../data/04_integrated/SK_seurat_breast_harmonised_labelled.Rdata')

#keep only IBC

seu_harmony = subset(seu_harmony, subset = bc_type %in% c("IBC","NST") )

#reference data
load(file = '../data/05_reference_datasets/processed/230317_ref_atlas_integrated_downsampled.Rdata')
table(ref.atlas$study)
ref.atlas = subset(ref.atlas, study != "bassez") # those are pre-treated


# 2 remove all integrated assays and such, and keep only raw counts in the RNA assays
# additionally, keep only features present in both datasets
DefaultAssay(ref.atlas) = 'RNA'
ref.atlas 
DefaultAssay(seu_harmony) = 'RNA'


seu_harmony = DietSeurat(seu_harmony, assays = 'RNA')
seu_harmony = DietSeurat(seu_harmony, assays = 'RNA', features = row.names(ref.atlas))
seu_harmony$cell_type = seu_harmony$major_lineage

ref.atlas$major_lineage = ref.atlas$cell_type



ref.atlas = DietSeurat(ref.atlas, assays = 'RNA', features = row.names(seu_harmony))
ref.atlas 

## add some relevant metadata columns to reference dataset
#set breast cancer type to NST for all
ref.atlas$bc_type = 'NST'

#then annotate the metaplastic samples
ref.atlas@meta.data[which(colnames(ref.atlas) %like% 'BIOKEY_7'),]$bc_type = 'mpBC'
ref.atlas@meta.data[which(colnames(ref.atlas) %like% 'CID4513_'),]$bc_type = 'mpBC'
ref.atlas@meta.data[which(colnames(ref.atlas) %like% 'CID4523_'),]$bc_type = 'mpBC'
ref.atlas = subset(ref.atlas, subset = bc_type != "mpBC")


# drop pre-treated samples from both datasets
table(ref.atlas$patient)
subset(ref.atlas, patient %in% c("CID3963", "CID4066", "CID4398", "CID4513", "CID4523", "TBB165", "TBB171"), invert = T)


#sample ID column
ref.atlas$sample = sapply(colnames(ref.atlas), function(x) sub("_[^_]*$", "", x))
ref.atlas$patient = sub("_[^_]*$", "", ref.atlas@meta.data$sample)
ref.atlas$batch = ref.atlas$study 


#  clean up subtype information (BC_type column is redundant, remove. Also sync labelling)
table(ref.atlas$subtype, ref.atlas$study)
ref.atlas@meta.data = ref.atlas@meta.data[ , -which(names(ref.atlas@meta.data) %in% c("BC_type"))]
ref.atlas@meta.data$subtype = gsub('^ER\\+$', 'HR+', ref.atlas@meta.data$subtype)

table(seu_harmony@meta.data$subtype)
seu_harmony@meta.data$subtype = gsub('^HER2$', 'HER2+', seu_harmony@meta.data$subtype)
seu_harmony@meta.data$subtype = gsub('^HR\\+_HER2$', 'HR+', seu_harmony@meta.data$subtype)
table(seu_harmony@meta.data$subtype)

ref.atlas@meta.data[which(ref.atlas$study == 'Tietscher'),]$subtype = 'HR+'
ref.atlas@meta.data[which(ref.atlas$patient == 'TBB165'),]$subtype = 'TNBC'
table(ref.atlas$study, ref.atlas$subtype)

# subset to breast-only (do not include LN and liver mets)
table(seu_harmony$location)
seu_harmony = subset(seu_harmony, location == 'breast')

# don't include 1058 cells either, since that never worked
seu_harmony = subset(seu_harmony, bc_type != 'IBC_NE')



# merge and harmonise
SKref_harmonised = merge(seu_harmony, ref.atlas)
#rm(seu_harmony, ref.atlas)
gc()

SKref_harmonised

setwd("/omics/odcf/analysis/OE0285_projects/bc_microenvironment/IBC_paper/paper_src")
save(SKref_harmonised, file='../data/data_objects/raw/SK_ref_seurat_unharmonised_all_cells.Rdata')

