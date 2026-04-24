
.libPaths(c("../../data/00_raw/00_Rlibs/03_SCP/"))
library(Seurat)

load("../data/data_objects/raw/SK_ref_IBC_balanced_annotated.Rdata")

DefaultAssay(SKref_IBC_balanced) = "RNA"
small_seurat = DietSeurat(SKref_IBC_balanced, assays = "RNA")

# using scp package
if (!require("devtools", quietly = TRUE)) {
  install.packages("devtools")
}
devtools::install_github("zhanghao-njmu/SCP")

dat <- SCP::srt_to_adata(small_seurat) 
dat$write_h5ad("../../xenium/data/SK_ref_IBC_balanced_from_seurat.h5ad")


# MuDataSeurat::WriteH5AD(small_seurat, "../../xenium/data/SK_ref_IBC_balanced_from_seurat.h5ad")

table(SKref_IBC_balanced$batch)




# manually
# Assuming `seurat_object` is your Seurat object

.libPaths("../../data/00_raw/00_Rlibs/")
library(Seurat)
library(Matrix)
load("../data/data_objects/raw/SK_ref_IBC_balanced_annotated.Rdata")
# Save counts matrix as a CSV file
#write.csv(SKref_IBC_balanced@assays$RNA@counts, file = "../../xenium/data/data_objects/celltype_mapping/00_SK_ref_IBC_balanced_from_seurat_counts.csv")
writeMM(t(SKref_IBC_balanced@assays$RNA@counts), "../../xenium/data/data_objects/celltype_mapping/00_SK_ref_IBC_balanced_from_seurat_counts_t.mtx")
# Save metadata (sample information) as a CSV file
write.csv(SKref_IBC_balanced@meta.data, file = "../../xenium/data/data_objects/celltype_mapping/00_SK_ref_IBC_balanced_from_seurat_metadata.csv")

# Extract cell names (cell barcodes)
cell_names <- colnames(SKref_IBC_balanced)

# Save cell names to a text file
write.table(cell_names, file = "../../xenium/data/data_objects/celltype_mapping/00_SK_ref_IBC_balanced_from_seurat_cell_names.txt", row.names = FALSE, col.names = FALSE)

# Extract gene names
gene_names <- rownames(SKref_IBC_balanced@assays$RNA@counts)

# Save gene names to a text file
write.table(gene_names, file = "../../xenium/data/data_objects/celltype_mapping/00_SK_ref_IBC_balanced_from_seurat_gene_names.txt", row.names = FALSE, col.names = FALSE)