

setwd("/omics/odcf/analysis/OE0285_projects/bc_microenvironment/src")
.libPaths("../data/00_raw/00_Rlibs/")

# run infercnv
cargs <- commandArgs(trailingOnly = TRUE)
outpath = cargs[2]
print(outpath)



# 2 - run the algorithm
library(infercnv)

options(scipen = 100)
# gene_annots = read.table('/omics/odcf/analysis/OE0285_projects/bc_microenvironment/data/10_metaplastic_analysis/infer_cnv/gencode_v19_gene_pos.txt')


infercnv_obj = CreateInfercnvObject(raw_counts_matrix=paste0(outpath, "input_matrix.txt"),
                                    annotations_file=paste0(outpath, "input_annots.txt"),
                                    delim="\t",
                                    gene_order_file= '/omics/odcf/analysis/OE0285_projects/bc_microenvironment/data/10_metaplastic_analysis/infer_cnv/gencode_v19_gene_pos.txt',
                                    ref_group_names=c("myeloid", "T/NK cell")) 

infercnv_obj = infercnv::run(infercnv_obj,
                             cutoff=0.1, # cutoff=1 works well for Smart-seq2, and cutoff=0.1 works well for 10x Genomics
                             out_dir=paste0(outpath, "outs/"), 
                             cluster_by_groups=TRUE, 
                             denoise=TRUE,
                             HMM=T, 
                             num_threads = parallelly::availableCores()
)

save(infercnv_obj, file = paste0(outpath, "ibc_inf_cnv_obj_final.Rdata"))#