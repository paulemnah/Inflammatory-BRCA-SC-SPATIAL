

# 1 umaps ####
create_umaps = function(lineage_name, seuratobject, subcluster_colname, ccm_lineage_name = NA, custom_color_df = NA){
  
  # cell_color_marker lineage name: if not defined, set it as the lineage name. This is for cases, where the lineage names in the seurat object and the cell_color_marker table don't match
  if(is.na(ccm_lineage_name)){
    ccm_lineage_name = lineage_name
  }
  
  dir.create(paste0(outpath,"/", i, "_", lineage_name), showWarnings = F)
  
  # full umap with only the cluster of interest colored
  
  cols = c(rep("grey", times = which(levels(SKref_IBC_balanced) == ccm_lineage_name)-1),
           cell_color_marker$colour[which(cell_color_marker$celltype == ccm_lineage_name)],
           rep("grey", times = length(levels(SKref_IBC_balanced))-which(levels(SKref_IBC_balanced) == ccm_lineage_name))) # only put the correct colour for the current lineage, keep the rest grey
  p = DimPlot(SKref_IBC_balanced, cols=cols, label = F) +
    theme(text=element_text(size=18)) +
    ggtitle(lineage_name) +
    theme(axis.line=element_blank(),axis.text.x=element_blank(),
          axis.text.y=element_blank(),axis.ticks=element_blank(),
          axis.title.x=element_blank(),
          axis.title.y=element_blank(),legend.position="none",
          panel.background=element_blank(),panel.border=element_blank(),panel.grid.major=element_blank(),
          panel.grid.minor=element_blank(),plot.background=element_blank())+
    ggtitle(element_blank())
  ggsave(plot = p,filename =  paste0(outpath,"/", i, "_", lineage_name, "/A1_", lineage_name, "_coloured_full_umap.pdf"), width = 4, height = 4, dpi = 900)
  print(p)
  
  
  #plot the clustering
  p = DimPlot(seuratobject, group.by = "seurat_clusters", label = T, repel = T) + theme(text=element_text(size=18)) + 
    ggtitle("Unsupervised Clustering") +
    theme(axis.line=element_blank(),axis.text.x=element_blank(),
          axis.text.y=element_blank(),axis.ticks=element_blank(),
          axis.title.x=element_blank(),
          axis.title.y=element_blank(),legend.position="none",
          panel.background=element_blank(),panel.border=element_blank(),panel.grid.major=element_blank(),
          panel.grid.minor=element_blank(),plot.background=element_blank()) +
    ggtitle(element_blank())
  ggsave(plot = p, paste0(outpath,"/", i, "_", lineage_name, "/A2_", lineage_name, "_unsupervised_umap.pdf"), width = 4, height = 4, dpi = 900)
  print(p)
  
  # Breast Cancer Type UMAP
  p = DimPlot(seuratobject, label = F, repel = T, group.by = 'bc_type', pt.size = 0.5) + theme(text=element_text(size=18)) + 
    ggtitle("Breast Cancer Type") + 
    theme(axis.line=element_blank(),axis.text.x=element_blank(),
          axis.text.y=element_blank(),axis.ticks=element_blank(),
          axis.title.x=element_blank(),
          axis.title.y=element_blank(),legend.position="bottom",
          panel.background=element_blank(),panel.border=element_blank(),panel.grid.major=element_blank(),
          panel.grid.minor=element_blank(),plot.background=element_blank()) +
    ggtitle(element_blank())
  ggsave(plot = p, paste0(outpath,"/", i, "_", lineage_name, "/A3_", lineage_name, "_bctype_umap.pdf"), width = 4, height = 4, dpi = 900)
  print(p)
  
  # Study UMAP
  p = DimPlot(seuratobject, label = F, repel = T, group.by = 'study', cols = 'Paired', pt.size = 0.5) + theme(text=element_text(size=18)) +
    ggtitle("Study") + 
    theme(axis.line=element_blank(),axis.text.x=element_blank(),
          axis.text.y=element_blank(),axis.ticks=element_blank(),
          axis.title.x=element_blank(),
          axis.title.y=element_blank(),legend.position="bottom",
          panel.background=element_blank(),panel.border=element_blank(),panel.grid.major=element_blank(),
          panel.grid.minor=element_blank(),plot.background=element_blank()) +
    ggtitle(element_blank())
  ggsave(plot = p, paste0(outpath,"/", i, "_", lineage_name, "/A4_", lineage_name, "_study_umap.pdf"), width = 4, height = 4, dpi = 900)
  print(p)
  
  # subcluster UMAP
  
  #if custom colours have been created, use them, else use the "Paired" palette
  if(length(custom_color_df) == 2){
    cols = custom_color_df$colour} else if(length(custom_color_df) == 1) {
      cols = "Paired"}
  
  p = DimPlot(seuratobject, label = F, repel = T, group.by = subcluster_colname, cols = cols,  pt.size = 0.5) + theme(text=element_text(size=18)) + ggtitle("Minor Cell Type") + 
    theme(axis.line=element_blank(),axis.text.x=element_blank(),
          axis.text.y=element_blank(),axis.ticks=element_blank(),
          axis.title.x=element_blank(),
          axis.title.y=element_blank(),legend.position="bottom",
          panel.background=element_blank(),panel.border=element_blank(),panel.grid.major=element_blank(),
          panel.grid.minor=element_blank(),plot.background=element_blank()) + 
    ggtitle(element_blank())
  ggsave(plot = p, paste0(outpath,"/", i, "_", lineage_name, "/A5_", lineage_name, "_minor_celltype_umap.pdf"), width = 4, height = 4, dpi = 900)
  print(p)
  
}



# 2 cell type proportions ####
ctype_props = function(lineage_name, seuratobject, subcluster_colname, cutoff, altname = NULL, figdims = c(4,4)){
  seuratobject@meta.data[,subcluster_colname] = as.factor(seuratobject[[subcluster_colname]][,1]) %>% droplevels()
  Idents(seuratobject) = seuratobject[[subcluster_colname]][,1]
  
  seuratobject$bc_type_patient = paste(seuratobject$bc_type, seuratobject$patient, sep = '_')
  
  # keep only samples with more than n cells
  n = cutoff
  ids = plyr::count(seuratobject$patient) %>% filter(freq >= n) %>% .$x
  sub = seuratobject$patient %in% ids
  seuratobject$tmp = sub
  seuratobject_red = subset(seuratobject, subset = tmp == T)
  
  proportions <- as.data.table(prop.table(x=table(seuratobject_red$bc_type_patient,seuratobject_red[[subcluster_colname]][,1]), margin=1))
  colnames(proportions) <- c("patient", "cluster", "proportion")
  proportions$bc_type = ifelse(proportions$patient %in% paste0('IBC_',c("ZUV2AW",'RM4MZJ','KQB5A9','JP6945', 'FRGFMA','CTC1229_2DDCDC',"C23KEF","ARXDAG")), "IBC", "non-IBC")
  proportions$cluster <- factor(proportions$cluster, levels = levels(seuratobject_red[[subcluster_colname]][,1]))
  
  proportions$bc_type = factor(proportions$bc_type, levels = c('IBC', 'non-IBC'))
  
  library(ggpubr)
  p <- ggplot(proportions, aes(x = bc_type, y = proportion)) +
    theme(text=element_text(size=18)) +
    geom_boxplot(outlier.alpha = 0) + facet_wrap(~cluster, nrow = 2) +
    geom_jitter(aes(color = bc_type)) +
    scale_y_continuous(labels = scales::percent) +
    #  scale_colour_manual(values = mycolours) +
    stat_compare_means(method = "t.test", label =  "p.signif", label.x = 1.5) + 
    theme(axis.title.x=element_blank(), legend.title = element_blank(), legend.position = "right",
          axis.ticks.x = element_blank(), panel.background = element_blank(), axis.text.x = element_blank())+
    ggtitle(element_blank()) + ylab("Cell type proportion per patient")
  print(p)
  
  if(is.null(altname)){
  ggsave(plot = p, filename = paste0(outpath,"/", i, "_", lineage_name, '/B1_',lineage_name,'_subset_frequency.pdf'),width = figdims[1], height = figdims[2], dpi = 900)
  } else {
    ggsave(plot = p, filename = paste0(outpath,"/", i, "_", lineage_name, '/B1_',altname,'_subset_frequency.pdf'),width = figdims[1], height = figdims[2], dpi = 900)
    
  }
#  # add a bar plot with total number of cells which were taken into account for the statistics
#  pbar = seuratobject@meta.data %>% 
#    count(bc_type = factor(bc_type)) %>% 
#    mutate(pct = prop.table(n)) %>% 
#    ggplot(aes(x = bc_type, fill = bc_type, y = n,label = scales::percent(pct))) +  theme(text=element_text(size=18)) +
#    geom_col() + 
#    geom_text(position = position_dodge(width = .9),    # move to center of bars
#              vjust = -0.5,    # nudge above top of bar
#              size = 3) +
#    theme_pubclean() + 
#    coord_flip() +
#    ylab("cell count") +
#    xlab(element_blank()) + 
#    theme(legend.position = 'none')
#  
 # print(pbar)
 # ggsave(plot = pbar, filename = paste0(outpath,"/", i, "_", lineage_name, '/B2_',lineage_name,'_subset_frequency_totalcols.pdf'), width = 6, height = 3, dpi = 900)
 # 
 # 
 # 
 # parr = ggarrange(plotlist = list(p, pbar), ncol = 1, nrow = 2, heights = c(3,1))
 # 
 # print(parr)
 # 
 # ggsave(plot = parr, filename = paste0(outpath,"/", i, "_", lineage_name, '/B3_',lineage_name,'_subset_frequency_ggarrange.pdf'),width = 8, height = 10, dpi = 900)
 # 
  
  
  
  
  
  
  # also create a plot with only samples from my study
  
  # subset to only my study
  seuratobjectSK = subset(seuratobject, subset = study == "SK")
  
  seuratobjectSK@meta.data[,subcluster_colname] = as.factor(seuratobjectSK[[subcluster_colname]][,1])
  Idents(seuratobjectSK) = seuratobjectSK[[subcluster_colname]][,1]
  
  seuratobjectSK$bc_type_patient = paste(seuratobjectSK$bc_type, seuratobjectSK$patient, sep = '_')
  
  # keep only samples with more than n cells
  n = cutoff
  ids = plyr::count(seuratobjectSK$patient) %>% filter(freq >= n) %>% .$x
  sub = seuratobjectSK$patient %in% ids
  seuratobjectSK$tmp = sub
  seuratobjectSK_red = subset(seuratobjectSK, subset = tmp == T)
  
  proportions <- as.data.table(prop.table(x=table(seuratobjectSK_red$bc_type_patient,seuratobjectSK_red[[subcluster_colname]][,1]), margin=1))
  colnames(proportions) <- c("patient", "cluster", "proportion")
  proportions$bc_type = ifelse(proportions$patient %in% paste0('IBC_',c("ZUV2AW",'RM4MZJ','KQB5A9','JP6945', 'FRGFMA','CTC1229_2DDCDC',"C23KEF","ARXDAG")), "IBC", "non-IBC")
  proportions$cluster <- factor(proportions$cluster, levels = levels(seuratobjectSK_red[[subcluster_colname]][,1]))
  
  proportions$bc_type = factor(proportions$bc_type, levels = c('IBC', 'non-IBC'))
  
  library(ggpubr)
  p <- ggplot(proportions, aes(x = bc_type, y = proportion)) +
    theme(text=element_text(size=18)) +
    geom_boxplot(outlier.alpha = 0) + facet_wrap(~cluster, nrow = 2) +
    geom_jitter(aes(color = bc_type)) +
    scale_y_continuous(labels = scales::percent) +
    #  scale_colour_manual(values = mycolours) +
    stat_compare_means(method = "t.test", label =  "p.signif", label.x = 1.5) + 
    theme(axis.title.x=element_blank(), legend.title = element_blank(), legend.position = "right",
          axis.ticks.x = element_blank(), panel.background = element_blank(), axis.text.x = element_blank())+
    ggtitle(element_blank()) + ylab("Cell type proportion per patient")
  print(p)
  
 # ggsave(plot = p, filename = paste0(outpath,"/", i, "_", lineage_name, '/B4_SKonly_',lineage_name,'_subset_frequency.pdf'),width = figdims[1], height = figdims[2], dpi = 900)
  
}

# 3 pathway activities ####
pathway_activities = function(lineage_name, seuratobject, subcluster_colname){
  
  dir.create(paste0(outpath,"/", i, "_", lineage_name), showWarnings = F)
  
  # Define the sample and assay.
  seuratobject$bct_lin = paste(seuratobject[[subcluster_colname]][,1], seuratobject$bc_type, sep = "_")
  
  Idents(seuratobject) = seuratobject[[subcluster_colname]][,1]
  
  levels(seuratobject)
  
  # retrieve pathway activities
  sample <- seuratobject
  assay <- "SCT"
  
  # Retrieve prior knowledge network.
  network <- decoupleR::get_progeny(organism = "human")
  
  # Run weighted means algorithm.
  # only if activities file doesn't exist
  if(!file.exists(paste0(outpath,"/../data_objects/", i, "_", lineage_name, "/pathway_activities.Rdata"))){
    activities <- decoupleR::run_wmean(mat = as.matrix(sample@assays[[assay]]@data),
                                       network = network,
                                       .source = "source",
                                       .targe = "target",
                                       .mor = "weight",
                                       times = 100,
                                       minsize = 5)
    save(activities, file = paste0(outpath,"/../data_objects/", i, "_", lineage_name, "/pathway_activities.Rdata"))
  } else{
    load(file = paste0(outpath,"/../data_objects/", i, "_", lineage_name, "/pathway_activities.Rdata"))
  }
  # plot pathway activity
  # grouped by cell types
  out <- SCpubr::do_PathwayActivityPlot(sample = sample,
                                        activities = activities, plot_FeaturePlots = T, 
                                        plot_GeyserPlots = T, cluster_cols = T)
  p <- out$heatmaps$average_scores
  pdf(file = paste0(outpath,"/", i, "_", lineage_name, "/C1_pathway_activities_ct.pdf"), width = 6, height = 8)
  print(p)
  dev.off()
  print(p)
  
  # grouped by IBC/nIBC
  out <- SCpubr::do_PathwayActivityPlot(sample = sample,
                                        activities = activities, plot_FeaturePlots = T, 
                                        plot_GeyserPlots = T, group.by = 'bc_type', cluster_cols = T)
  p <- out$heatmaps$average_scores
  pdf(file = paste0(outpath,"/", i, "_", lineage_name, "/C2_pathway_activities_bct.pdf"), width = 6, height = 8)
  print(p)
  dev.off()
  print(p)
  
  
  
  # grouped by celltypes and IBC status
  out <- SCpubr::do_PathwayActivityPlot(sample = sample,
                                        activities = activities, plot_FeaturePlots = T, 
                                        plot_GeyserPlots = T, group.by = 'bct_lin', cluster_cols = F)
  p <- out$heatmaps$average_scores
  pdf(file = paste0(outpath,"/", i, "_", lineage_name, "/C3_pathway_activities_ct_bct.pdf"), width = 6, height = 8)
  print(p)
  dev.off()
  print(p)
  
  
}




# 4 cellchat ####
ccc = function(lineage_name, seuratobject, subcluster_colname){
  
  
  # load the full dataset and set cell type info (otherwise it always somehow transferred the info back)
  load(file = '../data/data_objects/raw/SK_ref_IBC_balanced_annotated.Rdata')
  
  
  fulldataset = SKref_IBC_balanced
  rm(SKref_IBC_balanced)
  
  
  ### Step 1: merge the 'cell_type' column of the full dataset and the sublineage info of the sub-dataset ##
  
  seuratobject[[subcluster_colname]] = seuratobject[[subcluster_colname]][,1] %>% as.factor()
  #### step 1: prepare annotation column with all celltypes, but also the subclusters of the current celltype of interest
  tmpdf = seuratobject@meta.data %>% select(all_of(subcluster_colname)) # get the sublineages of the cell subset of interest
  colnames(tmpdf) = "celltype_and_subcluster" # set a common name to cell type column
  tmpdf$rowname = rownames(tmpdf)
  
  tmpdffull = fulldataset@meta.data %>% select(cell_type) # get a similar dataframe, but with the full dataset's cell type information
  colnames(tmpdffull) = "celltype_and_subcluster" # set a common name to cell type column
  tmpdffull$rowname = rownames(tmpdffull)
  
  setDT(tmpdf)             # convert to data.table without copy
  setDT(tmpdffull)         # convert to data.table without copy
  
  # join the two data tables, merging the cell type information together, replacing the overlap (i.e. major lineage info is replaced by the subsets of interest)
  tmpdffull[tmpdf, on = c("rowname"), celltype_and_subcluster := i.celltype_and_subcluster]
  
  
  # add to seurat object
  if(all(rownames(fulldataset@meta.data) == tmpdffull$rowname)){
    fulldataset$celltype_and_subcluster = tmpdffull$celltype_and_subcluster
    
    
    fulldataset$celltype_and_subcluster = as.factor(fulldataset$celltype_and_subcluster) %>% droplevels()
    
  } else{stop('Mnah, cells are not the same')}
  
  
  
  
  
  
  #### step 2: create cellchat objects, one for IBC, one for non-IBC
  
  
  
  if(!file.exists(paste0(outpath,"/../data_objects/", i, "_", lineage_name, "/cellchat_obj_list.Rdata"))){
    
    message("Cell Chat Object list does not exist. Creating it now.")
    # cellchat
    # set ligand and receptor database
    CellChatDB <- CellChatDB.human # use CellChatDB.mouse if running on mouse data
    showDatabaseCategory(CellChatDB)
    
    
    CellChatDB.use <- CellChatDB # simply use the default CellChatDB
    
    
    
    # create a subset for each bc_type of interest
    IBC = subset(fulldataset, subset = bc_type == "IBC")
    IBC$celltype_and_subcluster = IBC$celltype_and_subcluster %>% droplevels()
    Idents(IBC) = IBC$celltype_and_subcluster
    nonIBC = subset(fulldataset, subset = bc_type == "non-IBC")
    nonIBC$celltype_and_subcluster = nonIBC$celltype_and_subcluster %>% droplevels()
    Idents(nonIBC) = nonIBC$celltype_and_subcluster
    
    
    # create a list of seurat objects, then turn into cellChat objects
    objlst = list(IBC,nonIBC)
    
    
    # make sure cell groups are same in both datasets
    objlst = lapply(objlst, FUN = function(x){subset(x, idents = intersect(Idents(objlst[[1]]), Idents(objlst[[2]])))})
    for(j in 1:length(objlst)){
      objlst[[j]]$celltype_and_subcluster = droplevels(objlst[[j]]$celltype_and_subcluster)
    }
    
    if(length(setdiff(objlst[[1]]$celltype_and_subcluster, objlst[[2]]$celltype_and_subcluster)) != 0 | length(setdiff(levels(objlst[[1]]), levels(objlst[[2]]))) != 0){
      stop("mnah, factor levels are not the same in both datasets")
    } else {message("great, factor levels are the same")}
    
    names(objlst) = c('IBC','non-IBC')
    
    objlst = lapply(objlst, function(x){createCellChat(object = x,  group.by = "celltype_and_subcluster")})
    
    
    
    # set the used database in the object
    for(counter in 1:length(objlst)){
      objlst[[counter]]@DB = CellChatDB.use
    }
    
    
    # preprocess cellchat objects
    # subset the expression data of signaling genes for saving computation cost
    objlst <- lapply(objlst, subsetData) # This step is necessary even if using the whole database
    #future::plan("multiprocess", workers = 4) # do parallel
    
    
    
    objlst <- lapply(objlst, identifyOverExpressedGenes)
    objlst <- lapply(objlst, identifyOverExpressedInteractions)
    
    
    
    # part 2: infer cell-cell-communication network
    objlst <- lapply(objlst, computeCommunProb)
    
    
    
    # Filter out the cell-cell communication if there are only few number of cells in certain cell groups
    objlst <- lapply(objlst, filterCommunication, min.cells = 10 )
    
    
    # Infer the cell-cell communication at a signaling pathway level
    
    objlst <- lapply(objlst, computeCommunProbPathway)
    
    
    # Calculate the aggregated cell-cell communication network
    objlst <- lapply(objlst, aggregateNet)
    
    dir.create(paste0(outpath,"/../data_objects/", i, "_", lineage_name), showWarnings = F)
    save(objlst, file = paste0(outpath,"/../data_objects/", i, "_", lineage_name, "/cellchat_obj_list.Rdata"))
  } else{
    message("Loading existing Cell Chat Object list")
    load(file = paste0(outpath,"/../data_objects/", i, "_", lineage_name, "/cellchat_obj_list.Rdata"))
  }
  
  
  
  
  
  ###### step 3: run cell chat
  
  
  cellchat <- mergeCellChat(objlst[c(1,2)], add.names = names(objlst)[c(1,2)])
  
  
  
  # bar plots
  gg1 <- compareInteractions(cellchat, show.legend = F, group = c(1,2))
  gg2 <- compareInteractions(cellchat, show.legend = F, group = c(1,2), measure = "weight")
  print(gg1 + gg2)
  
  ggsave(paste0(outpath,"/", i, "_", lineage_name, "/D1_cellchat_bars_number_strength.pdf"), width = 7, height = 7)
  
  #Compare the number of interactions and interaction strength among different cell populations
  #To identify the interaction between which cell populations showing significant changes, CellChat compares the number of interactions and interaction strength among different cell populations.
  #
  #Differential number of interactions or interaction strength among different cell populations
  #
  # The differential number of interactions or interaction strength in the cell-cell communication network between two datasets can be visualized using circle plot, where 
  # red (or blue) colored edges represent increased (or decreased)
  # signaling in the second dataset compared to the first one.
  
  
  
  pdf(file = paste0(outpath,"/", i, "_", lineage_name, "/D2_net_diff_interactions.pdf"), width = 7, height = 7)
  par(mfrow = c(1,1), xpd=TRUE)
  # take note that I reverse the colour scheme! IBC up is red!
  netVisual_diffInteraction(cellchat, weight.scale = T,   color.edge = rev(c("#b2182b", "#2166ac"))) 
  netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", color.edge = rev(c("#b2182b", "#2166ac")))
  dev.off()
  
  #also print to output
  netVisual_diffInteraction(cellchat, weight.scale = T,   color.edge = rev(c("#b2182b", "#2166ac"))) 
  netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", color.edge = rev(c("#b2182b", "#2166ac")))
  # differential network analysis
  # Compute the network centrality scores
  
  
  objlst <- lapply(objlst, netAnalysis_computeCentrality, slot.name = "netP")  # the slot 'netP' means the inferred intercellular communication network of signaling pathways
  
  
  
  
  # Compare the major sources and targets in 2D space
  # Comparing the outgoing and incoming interaction strength in 2D space allows ready identification of the cell populations with significant changes in sending or receiving signals between different datasets.
  
  num.link <- sapply(objlst, function(x) {rowSums(x@net$count) + colSums(x@net$count)-diag(x@net$count)})
  weight.MinMax <- c(min(num.link), max(num.link)) # control the dot size in the different datasets
  gg <- list()
  for (counter in 1:length(objlst)) {
    gg[[counter]] <- netAnalysis_signalingRole_scatter(objlst[[counter]], title = names(objlst)[counter], weight.MinMax = weight.MinMax)
    gg[[counter]] <- gg[[counter]] + xlim(0,20) + ylim(0,10)
  }
  #> Signaling role analysis on the aggregated cell-cell communication network from all signaling pathways
  #> Signaling role analysis on the aggregated cell-cell communication network from all signaling pathways
  p = patchwork::wrap_plots(plots = gg)
  
  print(p)
  
  pdf(file = paste0(outpath,"/", i, "_", lineage_name, "/D3_cellchat_2D.pdf"), width = 7, height = 7)
  print(gg)
  dev.off()
  
  
  
  
  
  ## Identify signaling changes associated with one cell group
  cellchat <- mergeCellChat(objlst[c(1,2)], add.names = names(objlst)[c(1,2)])
  
  gglist = list()
  for(ident in levels(seuratobject[[subcluster_colname]][,1])){
    gglist[[ident]] = netAnalysis_signalingChanges_scatter(cellchat, idents.use = ident)
  }
  
  #> Visualizing differential outgoing and incoming signaling changes from NL to LS
  #> The following `from` values were not present in `x`: 0, 2
  #> The following `from` values were not present in `x`: 0, -1
  
  p = patchwork::wrap_plots(plots = gglist)
  
  print(p)
  
  pdf(file = paste0(outpath,"/", i, "_", lineage_name, "/D4_cellchat_pathways_2D.pdf"), width = 7, height = 7)
  par(mfrow=c(2,3))
  print(gglist)
  dev.off()
  
  
  rm(tmpdf, tmpdffull, seuratobject, IBC, nonIBC, cellchat, objlst, SKref_IBC_balanced)
  
  
}





# 6 gsea

runGSEA = function(lineage_name, seuratobject, subcluster_colname, markers = NULL, subfoldername = "gsea", pcutoff = 0.05){
  
  dir.create(paste0(outpath,i,"_",lineage_name, "/", subfoldername), showWarnings = F)
  
  # load markers table if not passed as argument
  if(is.null(markers)){
    markers = read.delim(file = Sys.glob(paste0("../data/12_IBC_manuscript/data_objects/", i,"_",lineage_name, "/*subset_markers_all.tsv")))
  }
  
  
  
  library(msigdbr)
  library(DOSE)
  library(clusterProfiler)
  
  # create function
  create_gsea_colplot <- function(namedLFCvector, t2g, setname, samplename){
    gse_out  <- GSEA(namedLFCvector, TERM2GENE = t2g, pvalueCutoff = pcutoff)
    gsea_nes <- gse_out@result %>% select(ID, NES, p.adjust) %>% arrange(dplyr::desc(NES))
    gsea_nes$group <- samplename
    gsea_bar <- ggplot(gsea_nes, aes(y = ID, x= NES, fill= -log10(p.adjust))) + 
      geom_col() +
      ggplot2::ggtitle(paste(setname, clust, sep = ": ")) +
      viridis::scale_fill_viridis(name = "-log10 adjusted p-value") + 
      #geom_text(aes(label=round(NES, 2) )) +
      theme_bw() + theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
      theme(panel.border = element_blank())+ ylab("") + xlab("NES") +
      scale_y_discrete(limits = rev(gsea_nes$ID))
    
    ggsave(gsea_bar, filename = paste0(outpath,i,"_",lineage_name,"/", subfoldername,'/', clust, "/GSEA_", samplename, "_", setname, ".pdf"), dpi = "retina")
    print(gsea_bar)
  }
  
  
  
  # run for each cluster
  for(clust in levels(seuratobject@meta.data[,subcluster_colname])){
    
    message(paste0('Now running GSEA for cluster ', clust))
    dir.create(paste0(outpath,i,"_",lineage_name,"/", subfoldername,'/', clust), showWarnings = F)
    
    clustermarkers = markers %>%
      dplyr::filter(cluster == clust) 
    
    
    ## Volcano
    
    vol = EnhancedVolcano::EnhancedVolcano(markers, lab = markers$gene, x = 'avg_log2FC', y = 'p_val_adj')
    
    ggsave(plot = vol, paste0(outpath,i,"_",lineage_name,"/", subfoldername,'/', clust, "/volcano.pdf"), width = 6, height = 8)
    
    
    ## gsea
    
    # setup t2g df
    h_t2g <- msigdbr(species = "Homo sapiens", category = "H") %>% 
      dplyr::select(gs_name, gene_symbol)
    h_t2g$gs_name = gsub("HALLMARK_", "", h_t2g$gs_name)
    
    # setup GSEA input (l2fc vector)
    tmp = clustermarkers %>% dplyr::arrange(desc(avg_log2FC)) %>% dplyr::select(avg_log2FC, gene)
    gseaIN = tmp$avg_log2FC
    names(gseaIN) = tmp$gene
    
    # create gsea plot
    create_gsea_colplot(namedLFCvector = gseaIN, t2g = h_t2g, setname = "Hallmark", samplename = clust)
  }
}












# plot the results of a combination of Liana and Nichenet for interaction analysis
run_liana_nichenet = function(aggregated_liana_obj, seuratobject, source_oi, target_oi, geneset_oi_name){
  # filter results to cell types of interest
  
  ibc_results_oi <- aggregated_liana_obj %>%
    subset(source == source_oi & target == target_oi) %>%
    dplyr::rename(ligand=ligand.complex, receptor=receptor.complex)
  
  # filter results to top N interactions
  n <- 50
  top_n_oi <- ibc_results_oi %>%
    arrange(aggregate_rank) %>%
    slice_head(n = n) %>%
    mutate(id = fct_inorder(paste0(ligand, " -> ", receptor)))
  
  # visualize median rank
  top_n_oi %>%
    ggplot(aes(y = aggregate_rank, x = id)) +
    geom_bar(stat = "identity") +
    xlab("Interaction") + ylab("LIANA's aggregate rank") +
    theme_cowplot() +
    theme(axis.text.x = element_text(size = 8, angle = 60, hjust = 1, vjust = 1))
  
  
  
  ## run nichenet using liana's ligands
  # get ligands and filter to those included in NicheNet's ligand-target matrix
  ligands <- unique(ibc_results_oi$ligand)
  ligands <- ligands[ligands %in% colnames(ligand_target_matrix)]
  ligands
  
  
  
  #### define background genes (as expressed in 5% of receiver cells)
  receiver_seurat <- subset(seuratobject, ident = target_oi)
  DefaultAssay(object = receiver_seurat) <- "RNA"
  receiver_seurat = NormalizeData(
    receiver_seurat,
    normalization.method = "LogNormalize"
  )
  
  # Define the threshold percentage (e.g., 5%)
  threshold_percentage <- 5
  
  # Calculate the number of cells for the specified percentage
  min_cells <- ceiling(threshold_percentage / 100 * ncol(receiver_seurat))
  
  # Identify genes based on the expression threshold
  background_genes <- receiver_seurat@assays$RNA@counts[which(apply(receiver_seurat@assays$RNA@counts > 0, 1, sum) >= min_cells),] %>% rownames()
  
  
  library(msigdbr)
  if(geneset_oi_name %like% "HALLMARK"){
    geneset_oi <-msigdbr(species = "human", category = "H") %>% filter(gs_name == geneset_oi_name) %>% .$gene_symbol
  } else if(geneset_oi_name %like% "REACTOME"){
    geneset_oi <-msigdbr(species = "human") %>% filter(gs_name == geneset_oi_name) %>% .$gene_symbol
  }
  
  #read_tsv(url("https://zenodo.org/record/3260758/files/pemt_signature.txt"), col_types = cols(), col_names = "gene") %>% pull(gene) %>% .[. %in% rownames(ligand_target_matrix)] 
  print(length(geneset_oi))
  geneset_oi = geneset_oi[geneset_oi %in% rownames(receiver_seurat)]
  print(length(geneset_oi))
  
  
  nichenet_activities <- predict_ligand_activities(
    geneset = geneset_oi,
    background_expressed_genes = background_genes,
    ligand_target_matrix = ligand_target_matrix, potential_ligands = ligands
  )
  
  
  
  # prepare data for visualization
  vis_liana_nichenet <- top_n_oi %>%
    inner_join(nichenet_activities, by = c("ligand" = "test_ligand")) %>%
    arrange(pearson) %>%
    mutate(ligand = fct_inorder(ligand))
  
  # prepare NicheNet figure
  nichenet_scores_plot <- vis_liana_nichenet %>%
    group_by(ligand) %>%
    summarize(pearson = mean(pearson)) %>%
    ggplot(aes(y = ligand, x = pearson)) +
    geom_bar(stat = "identity") +
    ggtitle(gsub("HALLMARK_|_", " ", geneset_oi_name)) +
    xlab("Pearson's score") +
    theme_cowplot() +
    theme(axis.text.y = element_blank(),
          axis.ticks.y = element_blank(),
          axis.title.y = element_blank(),
          axis.line.y = element_line(color = "white"),
          plot.title = element_text(hjust = 0.5),
          axis.text.x = element_text(angle = 60, hjust = 1, vjust = 1))
  
  # prepare LIANA figure
  liana_receptor_heatmap <- vis_liana_nichenet %>%
    ggplot(aes(y = ligand, x = receptor, fill = aggregate_rank)) +
    geom_tile() +
    theme_cowplot() +
    ggtitle("LIANA") +
    ylab(paste0(source_oi, " ligand")) + xlab(paste0(target_oi, " receptor")) +
    theme(axis.text.x = element_text(angle = 60, hjust = 1, vjust = 1),
          plot.title = element_text(hjust = 0.5),
          panel.grid.major = element_line(colour = "gray", linetype = 2),
          legend.position = "left") +
    viridis::scale_fill_viridis(option = "plasma")
  
  # combine plots
  ggarrange(liana_receptor_heatmap, nichenet_scores_plot,
            align = "h", ncol = 2, nrow = 1, widths = c(0.8,0.2)) + ggtitle(paste0(source_oi," > ", target_oi))
  ggsave(paste0("../data/figures/liana_nichenet/",make.names(source_oi),"_",make.names(target_oi),"_", make.names(geneset_oi_name),".pdf"), width = 9, height = 5)
}
