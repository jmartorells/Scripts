# ======= Process table of counts ========

# ############ ############ ############ 
#  Process table of counts - NK NAVARRA
# ############ ############ ############ 

library(dplyr)

wdir = "/datasets/joantoni/SRA_data/counts_v41/counts_v41"

counts_paired<-read.table(file=paste0(wdir, "/CountsTable_others.txt"),sep="\t",header=T,dec=".", stringsAsFactors = F)

counts_mahlavu <- read.table(file=paste0(wdir, "/CountsTable_Mahlavu.txt"),sep="\t",header=T,dec=".", stringsAsFactors = F)

# Change the column name into Counts_Cell line

colnames(counts_paired)[7:ncol(counts_paired)] <- paste0("Counts_", 
                                                         sapply(colnames(counts_paired)[7:ncol(counts_paired)], 
                                                                function(x) strsplit(x, "\\.")[[1]][5]))
colnames(counts_mahlavu)[7] <- "Counts_Mahlavu"

# Merge both tables by Geneid

counts <- left_join(counts_paired, 
                    counts_mahlavu[c("Geneid", "Counts_Mahlavu")], 
                    by = "Geneid")


# Separate first columns with annotations
counts.m <- as.matrix(counts[,7:ncol(counts)])
rownames(counts.m)<-counts$Geneid
Annot.RNAseq <- counts[,c(1:6)]
colnames(counts.m) <- colnames(counts)[7:ncol(counts)]

# ####### ##############
# Normalize into TPM
#  #####################

library(DGEobj.utils)

lenght <- Annot.RNAseq$Length

normalized_counts <- tpm.direct(countsMatrix = counts.m, geneLength = lenght)

normalized_counts_df <- data.frame(gene_id = rownames (normalized_counts),
                                   normalized_counts,
                                   row.names = NULL)

colnames(normalized_counts_df) <- gsub("^Counts_", "TPM_", colnames(normalized_counts_df))


# Get rid of the transcript version
normalized_counts_df$gene_id <- sub("\\..*$", "", normalized_counts_df$gene_id)

library(xlsx)
write.csv(normalized_counts_df, file = paste0(wdir, "/logTPM_v41.csv"), row.names = FALSE)
write.csv(normalized_counts_df, file = paste0(wdir, "/logTPM_v41.xlsx"), row.names = FALSE)
