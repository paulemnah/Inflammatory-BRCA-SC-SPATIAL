

.libPaths("../../data/00_raw/00_Rlibs2")
out = "../data/figures/2_CAFs/interaction/"
dir.create(out)
library(tidyverse, quietly = TRUE)


# MAP ---------------------------------------------------------------------
rna.hits <- fread(paste0("../data/data_objects/2_CAFs/markers_all_celltypes_cafs_by_bctype.csv"))
# Aggregate the data
agg_data <- rna.hits[, .(meanLFC = mean(avg_log2FC), minLFC = min(avg_log2FC), count = .N), by = c("gene", "cell_type", "bc_type")]

# Filter the aggregated data based on the count condition
filtered_data <- agg_data[count >= 5]# ggplot(rna.hits, aes(x=factor(count), y=meanLFC)) + geom_boxplot()
# rna.hits <- rna.hits[order(bc_type, cell_type, count, meanLFC, decreasing=T)]
# rna.hits$x <- 1:nrow(rna.hits)
# rna.hits[,rank := rank(x), by=c("bc_type", "cell_type")]
# rna.hits <- rna.hits[rank < 200]
ggplot(rna.hits, aes(x=bc_type)) + geom_bar() + facet_grid(. ~ cell_type) + theme_bw(16)
ggsave(paste0(out, "Hit_Counts.pdf"), width=12, height=5)
rna.lists <- with(rna.hits, split(gene, factor(paste(bc_type, cell_type))))


#all.lists <- c(rna.lists, immunGenes)
#all.lists <- lapply(all.lists, function(x) unique(x[x %in% synDT.human$gene]))
all.lists <- rna.lists
sort(sapply(rna.lists, length))
all.genes.count <- length(unique(do.call(c, all.lists)))

reli2 = fread("supporting_files/Krausgruber_et_al_receptor_ligands/EXT_CelltypeInteractions/FinalInteractionsUsed.csv")
reli2 <- reli2[intA %in% unique(do.call(c, all.lists)) & intB %in% unique(do.call(c, all.lists))]


i1 <- 47
i2 <- 33
oddsMT <- matrix(NA, nrow=length(all.lists), ncol=length(all.lists))
colnames(oddsMT) <- names(all.lists)
row.names(oddsMT) <- names(all.lists)
p.valMT <- oddsMT
cntMT <- oddsMT
for(i1 in 1:(length(all.lists)-1)){
  for(i2 in (i1+1):length(all.lists)){
    hits <- reli2[intA %in% all.lists[[i1]] & intB %in% all.lists[[i2]]]
    A <- nrow(hits)
    B <- length(all.lists[[i1]]) * length(all.lists[[i2]]) - length(intersect(all.lists[[i1]], all.lists[[i2]]))
    C <- nrow(reli2) - nrow(hits)
    D <- all.genes.count ^ 2 - all.genes.count - A - B - C
    
    cntMT[i1,i2] <- A
    cntMT[i2,i1] <- A
    
    fish <- fisher.test(matrix(c(A,B,C,D), 2,2))
    oddsMT[i1,i2] <- fish$estimate
    oddsMT[i2,i1] <- fish$estimate
    p.valMT[i1,i2] <- fish$p.value
    p.valMT[i2,i1] <- fish$p.value
  }
}



# PLOT ALL RESULTS --------------------------------------------------------
res <- data.table(melt(oddsMT), p.val = melt(p.valMT)$value, cnt = melt(cntMT)$value)
ggplot(res[cnt > 0], aes(x=Var1, y=Var2, color=log2(value), size=-log10(p.val))) + 
  theme_bw(16) + geom_point()  +
  geom_text(aes(label=cnt), color="black", size=4) + scale_color_gradient2()
ggsave(paste0(out, "Graph_AllData.pdf"), height=25, width=25)

res[,organ1 := gsub("(.+?) .+", "\\1", Var1)]
res[,organ2 := gsub("(.+?) .+", "\\1", Var2)]

save(res, file=paste0(out, "Enrichment_results.RData"))
res.sig <- res[p.val < 0.05 & value > 1 & cnt > 1][xor(grepl("Epitheliomics", Var1), grepl("Epitheliomics", Var2)) | organ1 == organ2]

ggplot(res.sig, aes(x=Var1, y=Var2, color=value, size=-log10(p.val))) + 
  theme_bw(16) + geom_point() + 
  geom_text(aes(label=cnt), color="black", size=4) + scale_color_gradient(low="lightgrey", high="red")
ggsave(paste0(out, "Graph_Data.pdf"), height=15, width=15)



# MAKE A SUMMARY GRAPH ------------------------------------------------------------
# Define a min-max normalization function
minMax <- function(x, new_min = 0, new_max = 1) {
  # Check if x is numeric
  if (!is.numeric(x)) {
    stop("Input 'x' must be numeric.")
  }
  
  # Calculate min and max of x
  min_x <- min(x, na.rm = TRUE)
  max_x <- max(x, na.rm = TRUE)
  
  # Apply min-max normalization
  normalized <- (x - min_x) / (max_x - min_x) * (new_max - new_min) + new_min
  
  return(normalized)
}




(load(paste0(out, "Enrichment_results.RData")))
#enr <- res[is.na(organ2)][!is.na(organ1)]
enr = res
enr[!is.na(organ1),ct1 := gsub("^.+? ", "", Var1)]
enr[,qval := p.adjust(p.val, method="BH")]
enr.full <- enr
rna.hits[, Var1 := paste(bc_type, cell_type)]
enr.full <- merge(enr.full, rna.hits[,.N, by="Var1"], by="Var1")
enr <-enr[qval < 0.05][value > 1]
g <- graph.edgelist(as.matrix(enr[,c("Var1", "Var2"),with=F]), directed=F)
E(g)$score <- enr$value
E(g)$scoreNorm <- minMax(E(g)$score)
E(g)$width <- E(g)$scoreNorm*5
# lo <- matrix(NA, nrow=length(V(g)), ncol=2)
# row.names(lo) <- V(g)$name
# lo <- lo[sort(row.names(lo)),]
# lo[which(row.names(lo) %in% pDat$grp), 2] <- seq(-1,1, 2/length(unique(pDat$grp)))[1:length(which(row.names(lo) %in% pDat$grp))]
# lo[which(row.names(lo) %in% immunGenesDT$cell), 2] <- seq(-1,1, 2/length(unique(immunGenesDT$cell)))[1:length(which(row.names(lo) %in% immunGenesDT$cell))]
# lo[which(row.names(lo) %in% pDat$grp), 1] <- -0.5
# lo[which(row.names(lo) %in% immunGenesDT$cell), 1] <- 9.5
V(g)$Cell <- gsub("^.+? ", "", V(g)$name)
V(g)$Cell[!V(g)$name %in% enr$Var1] <- "Other"
g <- add.vertices(g, nv=length(unique(V(g)$Cell)), attr=list(Cell=unique(V(g)$Cell)))
V(g)$name[is.na(V(g)$name)] <- V(g)$Cell[is.na(V(g)$name)]
V(g)$color <- paste0(COLORS.celltypes[V(g)$Cell], "80")
V(g)$label.color <- "#000000ff"
V(g)$label <- V(g)$name
V(g)$label.cex <- 1
#plot(g, layout=lo[V(g)$name,])

quantile(E(g)$score)

wh <- 10
for(i in 2:10){
  gx <- delete.edges(graph=g, which(E(g)$score < i))
  gx <- delete.vertices(graph=gx, which(degree(gx, mode='all')==0 & V(g)$name %in% enr$Var1))
  pdf(paste0(out, "Summary_Graph_",i,".pdf"), width=wh, height=wh); plot.igraph(gx); dev.off()
  gx <- delete.vertices(graph=gx, which(V(gx)$name == V(gx)$Cell))
  pdf(paste0(out, "Summary_Graph_lgl_",i,".pdf"), width=wh, height=wh); plot.igraph(gx, layout=layout_with_lgl); dev.off()
  pdf(paste0(out, "Summary_Graph_gem_",i,".pdf"), width=wh, height=wh); plot.igraph(gx, layout=layout_with_gem); dev.off()
}

save(g, enr.full, file=paste0(out, "Summary_Graph.RData"))







ll <- list()
(load(paste0("RNA_20_01_Cellinteractions/Aggregated/", "Summary_Graph.RData")))
ll[["rna"]] <- g
#(load(paste0("LCMV_15_Cellinteractions/Aggregated/", "Summary_Graph.RData")))
#ll[["lcmv"]] <- g
#wh <- HEIGHT

# Define custom function to map numeric values to colors based on thresholds
mapNumericToColors <- function(x, colors, thresholds = NULL) {
  if (is.null(thresholds)) {
    thresholds <- seq(0, 1, length.out = length(colors) - 1)
  }
  categories <- cut(x, breaks = c(-Inf, thresholds, Inf), labels = FALSE)
  mapped_colors <- colors[categories + 1]
  return(mapped_colors)
}



x.nam <- "rna"
for(x.nam in names(ll)){
  g <- ll[[x.nam]]
  V(g)$label <- V(g)$label
  V(g)$Cell <- V(g)$Cell
  CAF_colors = data.frame(cell_type = unique(V(g)$Cell), colour = RColorBrewer::brewer.pal(n = length(unique(V(g)$Cell)), "Paired"))
  named_list <- as.list(CAF_colors$colour)
  names(named_list) <- CAF_colors$cell_type
  V(g)$color <- named_list[V(g)$Cell]
  V(g)$frame.color <- "white"
  V(g)$label.family <- "Helvetica"
  #   V(g)$size <- 45
  #   V(g)$size2 <- 20
  #   V(g)$shape <- "rectangle"
  E(g)$score[E(g)$score > 10] <- 10
  E(g)$scoreNorm <- E(g)$scoreNorm <- minMax(E(g)$score)
  E(g)$color <- mapNumericToColors(E(g)$scoreNorm, c("black", "white", "#b60908"))
  E(g)$width <- E(g)$scoreNorm*5
  # gx is the graph used for plotting in R
  gx <- delete.edges(graph=g, which(E(g)$score < 5))
  gx <- delete.vertices(graph=gx, which(degree(gx, mode='all')==0 & V(gx)$Cell != V(gx)$label))
  
  pdf(paste0(out, "Summary_Graph_",x.nam,".pdf"), width=wh, height=wh); plot.igraph(gx); dev.off()
  gx <- delete.vertices(graph=gx, which(V(gx)$label == V(gx)$Cell))
  pdf(paste0(out, "Summary_Graph_lgl_",x.nam,".pdf"), width=wh, height=wh); plot.igraph(gx, layout=layout_with_lgl); dev.off()
  pdf(paste0(out, "Summary_Graph_gem_",x.nam,".pdf"), width=wh, height=wh); plot.igraph(gx, layout=layout_with_gem); dev.off()
  
  # g is the graph that's exported
  ex <- data.table(get.edgelist(g))
  ex$weight <- E(g)$score
  ex2 <- ex; colnames(ex2)[1:2] <- colnames(ex)[2:1]
  ex <- rbind(ex, ex2)[!grepl("^Epitheliomics", V2)]
  ex$Cell <- V(g)[match(ex$V1, V(g)$name)]$Cell
  ex$label <- V(g)[match(ex$V1, V(g)$name)]$label
  imm <- unique(ex[!V2 %in% ex$V1]$V2)
  ex <- rbind(ex, data.table(V1=imm, V2=imm, weight=10, Cell=imm, label=imm))
  sourceData <- setNames(ex[,-"V1", with=F][,c("label", "Cell", "V2", "weight")][order(label, Cell, V2)][label != Cell], c("Organ", "Cell type", "Hematopoietic cell type", "Odds ratio"))
  sourceData <- sourceData[order(Organ, get("Cell type"))]
  sourceData[, Organ := cleanOrgansSD(Organ) ]
  write.sd(sourceData, ifelse(x.nam == "rna", "2a", "S9e"))
  write.table(ex, paste0(out, "Summary_Export_",x.nam,".tsv"), sep = "\t")
}

ll <- list(rna=int.enr.rna, lcmv=int.enr.lcmv)
x.nam <- "rna"
for(x.nam in names(ll)){
  enr <- ll[[x.nam]]
  #enr$ct1 <- cleanCelltypes(enr$ct1)
  enr$organ1 <- factor(enr$organ1, levels=rev(unique(sort(enr$organ1))))
  sourceData <- setNames(enr[,c("organ1", "ct1", "Var2", "value", "qval")], c("Organ", "Cell type", "Interacting hematopoietic cell", "Odds ratio", "Adjusted p-value"))
  sourceData <- sourceData[order(Organ, get("Cell type"))]
  sourceData[, Organ := cleanOrgansSD(Organ) ]
  if(x.nam == "rna") write.sd(sourceData, "S4a")
  if(x.nam == "lcmv") write.sd(sourceData, "S9f")
  (p <- ggplot(enr, aes(x=bc_type, y=Var2, fill=log2(value), size=cnt, color=qval < 0.05)) + geom_point(shape=21) +
      #facet_grid(. ~ ct1) + 
      #COLORS.fill.gradient2(name=expression(log[2](OR))) + 
      scale_color_manual(values=c("white", "black")) +
      scale_size_continuous(name = "Interactions") + 
      theme_bw(16)  + xlab("") + ylab("") + theme(panel.grid=element_blank())
  )
  ggsave(paste0(out, "Summary_Enrich_", x.nam,"_guide.pdf"), width=WIDTH*3, height=HEIGHT * 3, plot=p+guides(color=F))
  ggsave(paste0(out, "Summary_Enrich_", x.nam,".pdf"), width=WIDTH * 3, height=HEIGHT * 3, plot = p + guides(fill=F, color=F, shape=F,size=F))
}
