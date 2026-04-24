

.libPaths("../data/00_raw/00_Rlibs/")
library(Seurat)
library(tidyverse)
library(data.table)
library(RColorBrewer)
library(ggplot2)


load(file = '../IBC_paper/data/data_objects/raw/SK_ref_IBC_balanced.Rdata')
# run infercnv


# split object into individual objects by patient
#table(SKref_IBC_balanced$patient)
table(SKref_IBC_balanced$patient, useNA = 'ifany')
IBC_seurats = SplitObject(SKref_IBC_balanced, split.by = 'patient')

# remove seurats with 2 or less cells
for(i in 1:length(IBC_seurats)){
if(ncol(IBC_seurats[[i]]) <= 2) {
  IBC_seurats[[i]] <- NULL
}}

# all cell types must be represented by >= 2 cells, subset accordingly
for(i in 1:length(IBC_seurats)){
  print(i)
  singletons = names(which(table(IBC_seurats[[i]]$cell_type) <= 1))
  print(singletons)
  IBC_seurats[[i]] = subset(IBC_seurats[[i]], subset = cell_type %in% singletons, invert = TRUE)
  rm(singletons)
}

dir.create('../IBC_paper/data/data_objects/raw/infercnv_data/')
#save(IBC_seurats, file = '../IBC_paper/data/data_objects/raw/infercnv_data/')

# check which cell types present
# for(i in 1:length(IBC_seurats)){
#   print(table(IBC_seurats[[i]]$cell_type))
# }



# 1 - prepare input files

gene_annots = read.table(file = '../data/10_metaplastic_analysis/infer_cnv/gencode_v19_gene_pos.txt')


for(i in 1:length(IBC_seurats)){
#for(i in which(names(IBC_seurats) %in% c('CTC1229_2DDCDC'))){
  outpath = paste0('../IBC_paper/data/data_objects/raw/infercnv_data/', names(IBC_seurats)[i],'/')
  dir.create(outpath, recursive = T, showWarnings = F)
  count_df = IBC_seurats[[i]]@assays$RNA@counts
  count_df = count_df[rownames(count_df) %in% gene_annots$V1,]
  data.table::fwrite(count_df %>% as.data.frame(), file = paste0(outpath, "input_matrix.txt"), sep = "\t", quote = T, row.names = T)
  inferCNV_annots = data.frame(colnames(IBC_seurats[[i]]), IBC_seurats[[i]]$cell_type)
  colnames(inferCNV_annots) = c('cell', 'celltype')
  #inferCNV_annots$cell = gsub("-", ".", inferCNV_annots$cell)
  data.table::fwrite(inferCNV_annots, paste0(outpath, "input_annots.txt"), quote = T, col.names = F, row.names = F, sep = "\t")
}



# submit
for(i in 1:length(IBC_seurats)){
#for(i in which(names(IBC_seurats) %in% c('CTC1229_2DDCDC'))){
  outpath = paste0('/omics/odcf/analysis/OE0285_projects/bc_microenvironment/IBC_paper/data/data_objects/raw/infercnv_data/', names(IBC_seurats)[i],'/')
  system(paste0('module load R/4.2.0 && bsub -R "rusage[mem=60G]" -q "long" -J "infercnv"  -n 16 Rscript /omics/odcf/analysis/OE0285_projects/bc_microenvironment/IBC_paper/paper_src/240426_5_infercnv_ibc_submit.R --args ', outpath))
}

# check which ones didn't run through
for(i in 1:length(IBC_seurats)){
  if(!'ibc_inf_cnv_obj_final.Rdata' %in% list.files(paste0('../IBC_paper/data/data_objects/raw/infercnv_data/', names(IBC_seurats)[i]))) {
    print(names(IBC_seurats)[i])
        
  }
}


# the write.table function prepends an X for the column names starting with a numeric value, remove it for 1229
#system("sed -i 's/^X//' /omics/odcf/analysis/OE0285_projects/bc_microenvironment/IBC_paper/data/data_objects/raw/infercnv_data/CTC1229_2DDCDC/input_matrix.txt")

# repeat the failed ones
for(i in 1:length(IBC_seurats)){
  if(!'ibc_inf_cnv_obj_final.Rdata' %in% list.files(paste0('../IBC_paper/data/data_objects/raw/infercnv_data/', names(IBC_seurats)[i]))) {
    print(names(IBC_seurats)[i])
    # outpath = paste0('../IBC_paper/data/data_objects/raw/infercnv_data/', names(IBC_seurats)[i],'/')
    # dir.create(outpath, recursive = T, showWarnings = F)
    # count_df = IBC_seurats[[i]]@assays$RNA@counts
    # count_df = count_df[rownames(count_df) %in% gene_annots$V1,]
    # count_df = as.data.frame(count_df)
    # count_df = cbind('rownames' = rownames(count_df), count_df)
    # write_delim(count_df, paste0(outpath, "input_matrix.txt"), delim = "\t", quote = 'all')
    # inferCNV_annots = data.frame(colnames(IBC_seurats[[i]]), IBC_seurats[[i]]$cell_type)
    # colnames(inferCNV_annots) = c('cell', 'celltype')
    # write.table(inferCNV_annots, paste0(outpath, "input_annots.txt"), col.names = F, row.names = F, sep = "\t")
    outpath = paste0('/omics/odcf/analysis/OE0285_projects/bc_microenvironment/IBC_paper/data/data_objects/raw/infercnv_data/', names(IBC_seurats)[i],'/')
    system(paste0('module load R/4.2.0 && bsub -R "rusage[mem=60G]" -q "verylong" -J "infercnv"  -n 64 Rscript /omics/odcf/analysis/OE0285_projects/bc_microenvironment/IBC_paper/paper_src/240426_5_infercnv_ibc_submit.R --args ', outpath))
    }
}






# annotate seurat objects with results

# drop entries for which inferCNV run failed (due to too little cells)
drops = c()
for(i in 1:length(IBC_seurats)){
  #for(i in c(4,6)){
  outpath = paste0('/omics/odcf/analysis/OE0285_projects/bc_microenvironment/IBC_paper/data/data_objects/raw/infercnv_data/', names(IBC_seurats)[i],'/')
  if(length(list.files(outpath, pattern = 'ibc_inf_cnv_obj_final')) != 1){
    print(names(IBC_seurats)[i])
    print(table(IBC_seurats[[i]]$cell_type))
    drops = c(drops, i)
  }
}
if(length(drops) > 0){
IBC_seurats[drops] = NULL
}

# add inferCNV annotation
IBC_seurats_annot = list()

# need to do this twice, because some cellnames end in -1 and some in .1 (because write.table is a stupid fkin function)
for(i in 1:length(IBC_seurats)){
  tryCatch({
    IBC_seurats_annot[[i]] = RenameCells(IBC_seurats[[i]], new.names =  gsub("\\.", "-", colnames(IBC_seurats[[i]]))) # colnames needed to be adapted previously
    infcnvout = paste0('../IBC_paper/data/data_objects/raw/infercnv_data/', names(IBC_seurats)[i],'/outs/')
  IBC_seurats_annot[[i]] = infercnv::add_to_seurat(seurat_obj =  IBC_seurats_annot[[i]], 
                                              infercnv_output_path = infcnvout, assay_name = 'RNA')
  }, error=function(e){cat("ERROR :",conditionMessage(e), "\n")})
}

for(i in 1:length(IBC_seurats)){
  if(!"has_cnv_chr1" %in% colnames(IBC_seurats_annot[[i]]@meta.data))
  {
  tryCatch({
    IBC_seurats_annot[[i]] = RenameCells(IBC_seurats[[i]], new.names =  gsub("-", ".", colnames(IBC_seurats[[i]]))) # colnames needed to be adapted previously
    infcnvout = paste0('../IBC_paper/data/data_objects/raw/infercnv_data/', names(IBC_seurats)[i],'/outs/')
    IBC_seurats_annot[[i]] = infercnv::add_to_seurat(seurat_obj =  IBC_seurats_annot[[i]], 
                                                     infercnv_output_path = infcnvout, assay_name = 'RNA')
  }, error=function(e){cat("ERROR :",conditionMessage(e), "\n")})
  }
}


# check for which it still hasn't flippin worked
for(i in 1:length(IBC_seurats_annot)){
  if(!"has_cnv_chr1" %in% colnames(IBC_seurats_annot[[i]]@meta.data))
  {
    cat(paste0(i, names(IBC_seurats)[i], " doesn't have inferCNV annotations!\n"));
  }
}



# calculate the CNA signal value (mean of squares) and the correlation to the top malignant cells
# add to IBC_seurats list

for(i in 1:length(IBC_seurats_annot)){
  
    cnv_metadata = IBC_seurats_annot[[i]]@meta.data %>% dplyr::select(contains("proportion_scaled_cnv_chr"))
    
    cna_signal_vec = apply(cnv_metadata, MARGIN = 1, function(x){mean(x^2)})
    
    # define top 5% of cells with highest CNA signal as malignant CNA profile
    toppercentile =  quantile(cna_signal_vec, probs=0.95)
    #top_cnv_cells = cna_signal_vec[which(cna_signal_vec >= toppercentile)]
    malignant_cna_profile = apply(X = cnv_metadata[which(cna_signal_vec >= toppercentile),], MARGIN = 2, FUN = function(x){mean(x)})
    
    cna_corr_vec = apply(cnv_metadata, MARGIN = 1, function(x){cor(x, malignant_cna_profile)})
    
  IBC_seurats[[i]]$CNA_signal = cna_signal_vec
  IBC_seurats[[i]]$CNA_corr = cna_corr_vec
}


SKref_IBC_balanced_infercnv = merge(IBC_seurats[[1]], IBC_seurats[2:length(IBC_seurats)])

summary(SKref_IBC_balanced_infercnv$CNA_signal)
summary(SKref_IBC_balanced_infercnv$CNA_corr)

SKref_IBC_balanced_infercnv$malignant = ifelse(SKref_IBC_balanced_infercnv$CNA_signal > 0.02 & SKref_IBC_balanced_infercnv$CNA_corr > 0.4 & SKref_IBC_balanced_infercnv$cell_type == 'epithelial/cancer cell', "malignant", "normal")

table(SKref_IBC_balanced_infercnv$cell_type, SKref_IBC_balanced_infercnv$malignant, useNA = "ifany")

save(SKref_IBC_balanced_infercnv, file = '../IBC_paper/data/data_objects/raw/SK_ref_IBC_balanced_inferCNV.RData')

write_csv(as.data.frame(cbind(cells = colnames(SKref_IBC_balanced_infercnv), malignant = SKref_IBC_balanced_infercnv$malignant)),
        file = '../IBC_paper/data/data_objects/raw/230828_infercnv_malignancy_df.csv')




# also add annotation to original seurat object and save that
# match cells with their malignancy annotation (a few cells are missing from malignancy df because inferCNV didn't run for samples with too few cells)
malignancy_df = as.data.frame(cbind(cells = colnames(SKref_IBC_balanced_infercnv), malignant = SKref_IBC_balanced_infercnv$malignant))
tmp = data.frame(cells = colnames(SKref_IBC_balanced))
tmp = left_join(tmp, malignancy_df, by = "cells")
table(tmp$malignant)
sum(is.na(tmp$malignant))

# assume the ones that aren't labelled are normal
tmp$malignant[is.na(tmp$malignant)] = 'normal'

# add to metadata of Seurat object
SKref_IBC_balanced$malignant = tmp$malignant

# # rename epithelial/cancer cells to epithelial or cancer cells
# SKref_IBC_balanced$cell_type[which(SKref_IBC_balanced$cell_type == 'epithelial/cancer cell' & SKref_IBC_balanced$malignant == 'malignant')] = 'cancer cell'
# SKref_IBC_balanced$cell_type[which(SKref_IBC_balanced$cell_type == 'epithelial/cancer cell' & SKref_IBC_balanced$malignant == 'normal')] = 'epithelial cell'
# 
# SKref_IBC_balanced$cell_type = SKref_IBC_balanced$cell_type %>% droplevels()
# levels(SKref_IBC_balanced$cell_type)
# table(SKref_IBC_balanced$cell_type)

save(SKref_IBC_balanced, file = '../IBC_paper/data/data_objects/raw/SK_ref_IBC_balanced.Rdata')

