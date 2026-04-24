
.libPaths("../../data/00_raw/00_Rlibs/")
library(Seurat)
library(tidyverse)
library(data.table)
outpath = '../data/data_objects/'

#load the dataset
load("../data/data_objects/raw/SK_ref_IBC_balanced.Rdata")



# 1 Do some final adjustments to main dataset
Idents(SKref_IBC_balanced) = SKref_IBC_balanced$cell_type
SKref_IBC_balanced$bc_type = SKref_IBC_balanced$bc_type %>% as.factor() %>%
  dplyr::recode_factor(NST = "non-IBC") %>% forcats::fct_relevel("non-IBC", after = 1)


# replace epithelial/cancer major category by malignant/normal subclassification
SKref_IBC_balanced$cell_type = SKref_IBC_balanced$cell_type %>% as.character()
table(SKref_IBC_balanced$cell_type, SKref_IBC_balanced$malignant)
SKref_IBC_balanced$cell_type[SKref_IBC_balanced$cell_type == 'epithelial/cancer cell' & SKref_IBC_balanced$malignant == 'malignant'] <- 'cancer cell'
SKref_IBC_balanced$cell_type[SKref_IBC_balanced$cell_type == 'epithelial/cancer cell' & SKref_IBC_balanced$malignant == 'normal'] <- 'epithelial cell'
table(SKref_IBC_balanced$cell_type, SKref_IBC_balanced$malignant, useNA = "ifany")

SKref_IBC_balanced$cell_type = SKref_IBC_balanced$cell_type %>% 
  factor(levels = cell_color_marker$celltype)
levels(SKref_IBC_balanced$cell_type)
table(SKref_IBC_balanced$cell_type, useNA = "ifany")

save(SKref_IBC_balanced, file = "../data/data_objects/raw/SK_ref_IBC_balanced_annotated.Rdata")



# 2 CAF
CAFs = subset(SKref_IBC_balanced, subset = cell_type == 'fibroblast')

# sctransform and recluster with harmony batch correction
CAFs <- SCTransform(CAFs, vst.flavor = "v2", verbose = FALSE) %>%
  RunPCA(npcs = 30, verbose = FALSE) %>%
  harmony::RunHarmony(group.by.vars = 'study') %>%
  RunUMAP(reduction = "harmony", dims = 1:30, verbose = FALSE) %>%
  FindNeighbors(reduction = "harmony", dims = 1:30, verbose = FALSE)
CAFs = FindClusters(CAFs, resolution = 1, verbose = T)

# load reference dataset and predict cell types
refCAF = readRDS('../data/08_pan_analysis/230713_plots_figure_outline_IBC/2_CAFs/reference_cords_etal_2023/BREAST_fibro_tumour.rds')
anchors <- FindTransferAnchors(reference = refCAF, query = CAFs,
                               dims = 1:30, reference.reduction = "pca", features = rownames(refCAF)[rownames(refCAF) %in% rownames(CAFs)]) # use only shared features
predictions <- TransferData(anchorset = anchors, refdata = refCAF$CAFtype,
                            dims = 1:30)
CAFs$CAFtype.all <- predictions$predicted.id

# check results
p1 = DimPlot(CAFs, group.by = "CAFtype.all", cols = "Paired", label = T) 
p2 = DimPlot(CAFs, group.by = "SCT_snn_res.0.1", cols = "Paired", label = T)
p1 | p2
table(CAFs$SCT_snn_res.0.1, CAFs$CAFtype.all)

# reduce to major CAF populations
#find maximum of predictions per cluster
# Step 1: Calculate frequency table
frequency_table <- table(CAFs$SCT_snn_res.0.1, CAFs$CAFtype.all)

# Step 2: Identify dominant CAFtype for each SCT_snn_res.0.1 group
CAFtype_major <- apply(frequency_table, 1, function(x) {
  CAFtypes <- names(x)
  CAFtypes[which.max(x)]
})

# Step 3: Create a new column with dominant CAFtype for each group
CAFs$CAFtype_major <- CAFtype_major[CAFs$SCT_snn_res.0.1]

# View the updated data frame with the new column
table(CAFs$CAFtype_major)
DimPlot(CAFs, group.by = "CAFtype_major", cols = "Paired", label = T)




#save CAF dataset
dir.create(paste0(outpath,"2_CAFs"))

CAFs$bc_type = CAFs$bc_type %>% as.factor() %>%
  dplyr::recode_factor(NST = "non-IBC") %>% forcats::fct_relevel("non-IBC", after = 1)

save(CAFs, file =  paste0(outpath,"2_CAFs/CAFs_seurat.Rdata"))


# also add naming to full dataset
tmp = data.frame(cells = colnames(SKref_IBC_balanced), cell_type = SKref_IBC_balanced$cell_type)
tmp2 =  data.frame(cells = colnames(CAFs), cell_type = CAFs$CAFtype_major)
tmp = left_join(tmp, tmp2, by = 'cells')


CAF_types_vc = coalesce( tmp$cell_type.y, tmp$cell_type.x)

SKref_IBC_balanced$CAFtype_major = CAF_types_vc

# temp save
#save(SKref_IBC_balanced, file = "../data/data_objects/raw/SK_ref_IBC_balanced_annotated.Rdata")
load("../data/data_objects/raw/SK_ref_IBC_balanced_annotated.Rdata")







# 3 myeloid ####

# create subset with only myeloid cells
myeloid = subset(SKref_IBC_balanced, subset = cell_type == 'myeloid')

# sctransform and recluster with harmony batch correction
myeloid <- SCTransform(myeloid, vst.flavor = "v2", verbose = FALSE) %>%
  RunPCA(npcs = 30, verbose = FALSE) %>%
  harmony::RunHarmony(group.by.vars = 'study') %>%
  RunUMAP(reduction = "harmony", dims = 1:30, verbose = FALSE) %>%
  FindNeighbors(reduction = "harmony", dims = 1:30, verbose = FALSE)

# find clusters
myeloid = FindClusters(myeloid, resolution = 0.5, verbose = T)

dir.create("../data/data_objects/3_myeloid")
save(myeloid, file =  "../data/data_objects/3_myeloid/myeloid_seurat.Rdata")

system('module load R/4.3.0 && bsub -R "rusage[mem=100G]" -q "long" -J "label_myeloid"  -n 8 Rscript /omics/odcf/analysis/OE0285_projects/bc_microenvironment/IBC_paper/paper_src/240502_6.1_myeloid_label_transfer.R')

#.... wait for the script to finish...



# check results
load(file =  "../data/data_objects/3_myeloid/myeloid_seurat.Rdata")

p1 = DimPlot(myeloid, group.by = "MNP_predictions", cols = "Paired", label = T) 
p2 = DimPlot(myeloid, group.by = "bc_type", cols = "Paired", label = T)
p1 | p2
table(myeloid$SCT_snn_res.0.1, myeloid$MNP_predictions)

# reduce to major myeloid populations
#find maximum of predictions per cluster
# Step 1: Calculate frequency table
frequency_table <- table(myeloid$SCT_snn_res.0.1, myeloid$MNP_predictions)

# Step 2: Identify dominant CAFtype for each SCT_snn_res.0.1 group
major_myeloid <- apply(frequency_table, 1, function(x) {
  myeloidtypes <- names(x)
  myeloidtypes[which.max(x)]
})

# Step 3: Create a new column with dominant CAFtype for each group
myeloid$major_myeloid <- major_myeloid[myeloid$SCT_snn_res.0.1]

# View the updated data frame with the new column
table(myeloid$major_myeloid)

# rename slightly
myeloid$major_myeloid = myeloid$major_myeloid %>% gsub(pattern = "\\s-\\d+", replacement = "") %>% as.factor()

DimPlot(myeloid, group.by = "major_myeloid", cols = "Paired", label = T)


#save myeloid dataset
dir.create(paste0(outpath,"3_myeloid"))

myeloid$bc_type = myeloid$bc_type %>% as.factor() %>%
  dplyr::recode_factor(NST = "non-IBC") %>% forcats::fct_relevel("non-IBC", after = 1)

save(myeloid, file =  paste0("../data/data_objects/3_myeloid/myeloid_seurat.Rdata"))


# also add naming to full dataset
tmp = data.frame(cells = colnames(SKref_IBC_balanced), cell_type = SKref_IBC_balanced$cell_type)
tmp2 =  data.frame(cells = colnames(myeloid), cell_type = myeloid$major_myeloid)
tmp = left_join(tmp, tmp2, by = 'cells')


myeloid_types_vc = coalesce( tmp$cell_type.y, tmp$cell_type.x)

SKref_IBC_balanced$major_myeloid = myeloid_types_vc







# 4 T/NK cells ####

# run label transfer from reference on cluster
system('module load R/4.3.0 && bsub -R "rusage[mem=100G]" -q "long" -J "label_tnk"  -n 8 Rscript /omics/odcf/analysis/OE0285_projects/bc_microenvironment/IBC_paper/paper_src/240502_6.2_Tcell_label_transfer.R')

#.... wait for the script to finish...

load(file =  "../data/data_objects/4_T_NK/T_NK_seurat.Rdata")

table(T_NK$Tref_predictions, T_NK$bc_type)

T_NK = FindClusters(T_NK, resolution = 1, verbose = T)
p1 = DimPlot(T_NK, group.by = 'SCT_snn_res.1', cols = 'Paired', label = T)
p2 = DimPlot(T_NK, group.by = 'Tref_predictions', cols = 'Paired', label = T)
p1 | p2




# rename celltypes slightly

T_NK$Tref_predictions = T_NK$Tref_predictions %>% as.factor() %>%  
  dplyr::recode_factor(`early activated T cell` = 'naive', 
                       #`CD4 naive` = 'naive T cell',
                       `cytotoxic` = "CD8 cytotoxic",
                       `CD4_exhausted` = "CD4",
                       `CD8_exhausted` = "CD8 exhausted",
                       `NK_activated` = "NK activated",
                       `proliferating` = "proliferating") %>% droplevels()

T_NK$Tref_predictions = T_NK$Tref_predictions %>% factor(levels = c("naive",
                                                                    "CD4",
                                                                    "CD8 cytotoxic",
                                                                    "CD8 exhausted",
                                                                    "Tregs",
                                                                    "proliferating", 
                                                                    "NK",
                                                                    "NK activated",
                                                                    "NKT"))
table(T_NK$Tref_predictions, useNA = "ifany")




#find maximum of predictions per cluster
# Step 1: Calculate frequency table
frequency_table <- table(T_NK$SCT_snn_res.1, T_NK$Tref_predictions)

# Step 2: Identify dominant TNK type for each SCT_snn_res.1 group
T_NKtypes <- apply(frequency_table, 1, function(x) {
  T_NKtypes <- names(x)
  T_NKtypes[which.max(x)]
})

# Step 3: Create a new column with dominant T/NK type for each group
T_NK$T_NKtypes <- T_NKtypes[T_NK$SCT_snn_res.1]
T_NK$T_NKtypes <- factor(T_NK$T_NKtypes, levels = levels(T_NK$Tref_predictions))

# View the updated data frame with the new column
table(T_NK$T_NKtypes)
table(T_NK$Tref_predictions)
table(T_NK$T_NKtypes, T_NK$Tref_predictions)





DimPlot(T_NK, group.by = "T_NKtypes", cols = "Paired", label = T)


T_NK$bc_type = T_NK$bc_type %>% as.factor() %>%
  dplyr::recode_factor(NST = "non-IBC") %>% forcats::fct_relevel("non-IBC", after = 1)

save(T_NK, file =  paste0("../data/data_objects/4_T_NK/T_NK_seurat.Rdata"))


# also add naming to full dataset
tmp = data.frame(cells = colnames(SKref_IBC_balanced), cell_type = SKref_IBC_balanced$cell_type)
tmp2 =  data.frame(cells = colnames(T_NK), cell_type = T_NK$Tref_predictions)
tmp = left_join(tmp, tmp2, by = 'cells')


tnk_types_vc = coalesce( tmp$cell_type.y, tmp$cell_type.x)

SKref_IBC_balanced$Tref_predictions = tnk_types_vc






# 5 endothelial ####

endothelial = subset(SKref_IBC_balanced, subset = minor_celltype == 'endothelial')

# sctransform and recluster with harmony batch correction
endothelial <- SCTransform(endothelial, vst.flavor = "v2", verbose = FALSE) %>%
  RunPCA(npcs = 30, verbose = FALSE) %>%
  harmony::RunHarmony(group.by.vars = 'study') %>%
  RunUMAP(reduction = "harmony", dims = 1:30, verbose = FALSE) %>%
  FindNeighbors(reduction = "harmony", dims = 1:30, verbose = FALSE)

endothelial = FindClusters(endothelial, resolution = 0.3, verbose = T)

features = c("PECAM1","LYVE1", "RGS5", "CXCL12", "ACKR1")
VlnPlot(endothelial, features = features)

np = SCpubr::do_NebulosaPlot(endothelial, features = c('PECAM1', 'LYVE1'), viridis_color_map = 'C')
ggsave(plot = np, file = '../../thesis/figures/240917_endothelial_lyve1_pecam1_nebulosa.png', dpi = 900, width = 22, height = 10, unit = 'cm')
fp = FeaturePlot(endothelial, features = c('PECAM1', 'LYVE1'), cols = c('darkblue', 'yellow'))
fp
DimPlot(endothelial, group.by = "SCT_snn_res.0.3", label = T)

endothelial$major_endothelial = ifelse(endothelial$SCT_snn_res.0.3 == '5', 'lymphatic endothelial cell', 'vascular endothelial cell')


#save endothelial dataset
dir.create(paste0(outpath,"5_endothelial"))
endothelial$bc_type = endothelial$bc_type %>% as.factor() %>%
  dplyr::recode_factor(NST = "non-IBC") %>% forcats::fct_relevel("non-IBC", after = 1)

save(endothelial, file =  paste0("../data/data_objects/5_endothelial/endothelial_seurat.Rdata"))


# also add naming to full dataset
tmp = data.frame(cells = colnames(SKref_IBC_balanced), cell_type = SKref_IBC_balanced$cell_type)
tmp2 =  data.frame(cells = colnames(endothelial), cell_type = endothelial$major_endothelial)
tmp = left_join(tmp, tmp2, by = 'cells')


endothelial_types_vc = coalesce( tmp$cell_type.y, tmp$cell_type.x)

SKref_IBC_balanced$major_endothelial = endothelial_types_vc





# 6 epithelial
epithelial = subset(SKref_IBC_balanced, subset = cell_type == 'epithelial cell' | cell_type == 'cancer cell')
#subset = colnames(epithelial)[which(is.na(epithelial$malignant))] 
#epithelial = subset(epithelial, cells = subset, invert = T)


# sctransform and recluster with harmony batch correction
epithelial <- SCTransform(epithelial, vst.flavor = "v2", verbose = FALSE) %>%
  RunPCA(npcs = 30, verbose = FALSE) %>%
  harmony::RunHarmony(group.by.vars = 'study') %>%
  RunUMAP(reduction = "harmony", dims = 1:30, verbose = FALSE) %>%
  FindNeighbors(reduction = "harmony", dims = 1:30, verbose = FALSE)
epithelial = FindClusters(epithelial, resolution = 0.1, verbose = T)

# save data object
dir.create(paste0(outpath,"6_epithelial"))
epithelial$bc_type = epithelial$bc_type %>% as.factor() %>%
  dplyr::recode_factor(NST = "non-IBC") %>% forcats::fct_relevel("non-IBC", after = 1)

save(epithelial, file =  paste0("../data/data_objects/6_epithelial/epithelial_seurat.Rdata"))





# create a column with all the minor cell type labels defined previously.

# to do that, first create a dataframe only containing the columns with the labels for the 
# individual subpopulations
df_celltype_minor = SKref_IBC_balanced@meta.data %>% 
  dplyr::select(CAFtype_major, major_myeloid, Tref_predictions, major_endothelial)

# replace all the labels of major lineages with NAs
values_to_replace = c("fibroblast", "myeloid", "T/NK cell", "endothelial")
df_celltype_minor[] <- apply(df_celltype_minor, 2, function(col) {
  col[col %in% values_to_replace] <- NA
  return(col)
})

# create a new, merged column with all minor labels using the coalesce function from dplyr
df_celltype_minor = df_celltype_minor %>%
  mutate(celltype_minor = coalesce(CAFtype_major, major_myeloid, Tref_predictions, major_endothelial))

# check results
table(df_celltype_minor$celltype_minor, useNA = "ifany")

# add to Seurat object of full dataset
if(all(rownames(SKref_IBC_balanced@meta.data) == rownames(df_celltype_minor))){
  print("All cells are matching. Adding the new label column.")
  SKref_IBC_balanced$celltype_minor <- as.factor(df_celltype_minor$celltype_minor)
}



# save in the end
Idents(SKref_IBC_balanced) = SKref_IBC_balanced$cell_type
save(SKref_IBC_balanced, file = "../data/data_objects/raw/SK_ref_IBC_balanced_annotated.Rdata")
