


.libPaths("/Users/paulSK/Documents/03_Bioinformatics/Rlibs/4.3")
Sys.setenv(http_proxy='http://www-int.dkfz-heidelberg.de:80')
Sys.setenv(https_proxy='http://www-int.dkfz-heidelberg.de:80')


library(data.table)
PATHS = list(CellPhoneDB_Interactions = "CellPhoneDB_Interactions.csv",
             CellPhoneDB_Complexes = "CellPhoneDB_Complexes.csv",
             CellPhoneDB_GeneIDs = "CellPhoneDB_GeneIDs.csv",
             PairsLigRec_Ramilowski_NatComm_2015 = "PairsLigRec_Ramilowski_NatComm_2015.txt"
             )

out <- "./EXT_CelltypeInteractions/"
dir.create(out)

# Read interactions
int <- fread(PATHS$CellPhoneDB_Interactions)
int[,simple := grepl("^simple\\:", partner_a) & grepl("^simple\\:", partner_b)]
table(int$simple)
int[simple == FALSE & !(grepl("^complex\\:", partner_a) | grepl("^complex\\:", partner_b))]

# Get list of complex members
complexDT <- fread(PATHS$CellPhoneDB_Complexes)
complexDT <- complexDT[, c("complex_name", colnames(complexDT)[grepl("uniprot_\\d+", colnames(complexDT))]), with=F]
complexList <- list()
for(i in 1:nrow(complexDT)){ complexList[[complexDT[i]$complex_name]] <- unlist(complexDT[i][,2:ncol(complexDT), with=F])}
complexList <- lapply(complexList, function(x) x[x!=""])


# REPLACE COMPLEXES BY INDIVIDUAL INTERACTIONS
int2 <- int

# Add interactions for complex members in a
for(i in 1:nrow(int2)){
  if(grepl("^complex\\:", int2[i]$partner_a)){
    cnam <- gsub("^complex\\:", "", int2[i]$partner_a)
    for(x in complexList[[cnam]]){
      rp <- int2[i]
      rp[,partner_a := x]
      int2 <- rbind(int2, rp)
    }
  }
}

# Add interactions for complex members in b
for(i in 1:nrow(int2)){
  if(grepl("^complex\\:", int2[i]$partner_b)){
    cnam <- gsub("^complex\\:", "", int2[i]$partner_b)
    for(x in complexList[[cnam]]){
      rp <- int2[i]
      rp[,partner_b := x]
      int2 <- rbind(int2, rp)
    }
  }
}

# remove complexes
int3 <- int2[!grepl("^complex\\:", partner_a) & !grepl("^complex\\:", partner_b)]
int3[,partner_a := gsub("^simple\\:", "", partner_a)]
int3[,partner_b := gsub("^simple\\:", "", partner_b)]
int3 <- int3[,c("partner_a", "partner_b"),with=F]
colnames(int3) <- c("uniprot_a", "uniprot_b")

# MAP IDS -----------------------------------------------------------------
ids <- fread(PATHS$CellPhoneDB_GeneIDs)
int3 <- merge(int3, ids, by.x="uniprot_a", by.y="uniprot", all.x=T)
int3 <- merge(int3, ids, by.x="uniprot_b", by.y="uniprot", suffixes=c("_a", "_b"), all.x=T)
int3
cellphone.binary.interactions <- int3
save(cellphone.binary.interactions, file=paste(out, "BinaryInteractions.RData", sep="/"))
write.table(cellphone.binary.interactions, file=paste(out, "BinaryInteractions.tsv", sep = "/"), sep = "\t", quote = F, row.names = F)





# part 2: add ramilowski interactions
# REC - LIG ---------------------------------------------------------------
reli <- fread(PATHS$PairsLigRec_Ramilowski_NatComm_2015)
table(reli$Pair.Evidence)
reli <- reli[Pair.Evidence == "literature supported"]
reli[Ligand.ApprovedSymbol == "CCL3L1", Ligand.ApprovedSymbol := "CCL3L3"]
reli[Ligand.ApprovedSymbol == "AREGB", Ligand.ApprovedSymbol := "AREG"]
reli2.ramilowski <- unique(rbind(data.table(intA=reli$Receptor.ApprovedSymbol, intB=reli$Ligand.ApprovedSymbol), data.table(intA=reli$Ligand.ApprovedSymbol, intB=reli$Receptor.ApprovedSymbol)))

load("EXT_CelltypeInteractions/BinaryInteractions.RData")
(reli2.cellphonedb <- unique(cellphone.binary.interactions[,c("hgnc_symbol_a", "hgnc_symbol_b"),with=F]))
colnames(reli2.cellphonedb) <- c("intA", "intB")
reli2.cellphonedb <- unique(rbind(reli2.cellphonedb, data.table(intB = reli2.cellphonedb$intA, intA = reli2.cellphonedb$intB)))

# look at results

reli2.ramilowski[,edge := paste(intA, intB)]
reli2.cellphonedb[,edge := paste(intA, intB)]

pdf(paste(out, "Overlaps.pdf", sep = "/"))
ll <- gplots::venn(list(ramilowski=unique(reli2.ramilowski$edge), cellphone=unique(reli2.cellphonedb$edge)), intersections=T)
dev.off()
ll <- attr(ll, "intersections")

for(nn in names(ll)){
  file.ol <- paste0(out, "/Overlaps_", make.names(nn), ".txt")
  write(nn, file.ol, append=F)
  write(paste(sort(ll[[nn]]), collapse="\n"), file.ol, append=T)
}


# Combine both interactions
reli2 <- unique(rbind(reli2.cellphonedb, reli2.ramilowski))
library(tidyverse)
reli2 = drop_na(reli2)
write.table(reli2, file=paste0(out, "/FinalInteractionsUsed.tsv"), quote = F, row.names = F)
