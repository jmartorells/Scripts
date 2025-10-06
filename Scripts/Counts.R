# ======= Process table of counts ========

# ############ ############ ############ 
#  Process table of counts
# ############ ############ ############ 

# Variables
ctype = "COAD"

cell_lines <- c("HCT116", "HT_29", "LoVo", "LS123", "LS411N", "LS1034", "NCI_H508"
                , "RKO", "SK_CO_1", "SNU_C1", "SW48", "SW948", "SW1116", "SW1417", "T84")




#wdir
wdir = paste0("/datasets/joantoni/SRA_data/", ctype)

# Read table of counts
for (c in cell_lines) {
  assign(c, read.table(file=paste0(wdir, "/", c, "/03_Quantification/CountFiles/CountsTable.txt"), sep="\t", header=T, dec=".", stringsAsFactors = F))
}

# Clean column names
for (c in cell_lines) {
  temp_df <- get(c)
  colnames(temp_df)[7] <- paste0("Counts_", c)
  assign(c, temp_df)
}


# Separate first columns with annotations
for (c in cell_lines) {
  temp_df <- get(c)
  temp_matrix <- as.matrix(temp_df[, 7:ncol(temp_df)])
  rownames(temp_matrix) <- temp_df$Geneid
  temp_annot <- temp_df[, c(1:6)]
  colnames(temp_matrix) <- colnames(temp_df)[7:ncol(temp_df)]
  assign(paste0(c, ".m"), temp_matrix)
  assign(paste0("Annot.RNAseq.", c), temp_annot)
}


# ####### ##############
# Normalize into TPM
#  #####################

library(DGEobj.utils)

for (c in cell_lines) {
  # Get the annotation and matrix for this cell line
  temp_annot <- get(paste0("Annot.RNAseq.", c))
  temp_matrix <- get(paste0(c, ".m"))
  
  # Get gene lengths
  length <- temp_annot$Length
  
  # Calculate TPM
  normalized_counts <- tpm.direct(countsMatrix = temp_matrix, geneLength = length)
  
  # Create TPM dataframe
  tpm_df <- data.frame(gene_id = rownames(normalized_counts),
                       TPM = as.numeric(normalized_counts[,1]))
  
  # Rename TPM column
  colnames(tpm_df)[2] <- paste0("TPM_", c)
  
  # Add logTPM column
  tpm_df$logTPM <- log2(tpm_df$TPM + 1)
  colnames(tpm_df)[3] <- paste0("logTPM_", c)
  
  # Remove transcript version from gene_id
  tpm_df$gene_id <- sub("\\..*$", "", tpm_df$gene_id)
  
  # Assign the TPM dataframe back with cell line name
  assign(paste0("tpm_df.", c), tpm_df)
}


library(openxlsx)

for (c in cell_lines) {
  # Get the TPM dataframe for this cell line
  temp_tpm_df <- get(paste0("tpm_df.", c))
  
  # Write CSV file
  write.csv(temp_tpm_df, file = paste0("/datasets/joantoni/SRA_data/", ctype, "/", c, "/03_Quantification/CountFiles/logTPM_", c, ".csv"), row.names = FALSE)
  
  # Write Excel file (note: use write.xlsx for .xlsx files)
  write.xlsx(temp_tpm_df, file = paste0("/datasets/joantoni/SRA_data/", ctype, "/", c, "/03_Quantification/CountFiles/logTPM_", c, ".xlsx"), row.names = FALSE)
}


# Join TPM dataframes
counts_df <- get(paste0("tpm_df.", cell_lines[1]))
for (c in cell_lines[2:length(cell_lines)]) {
  temp_df <- get(paste0("tpm_df.", c))
  counts_df <- merge(counts_df, temp_df, by = "gene_id", all = TRUE)
}

# Check dimensions and column names
dim(counts_df)
colnames(counts_df)

projects_dir = "/projects_eg/projects/TumorSpecificAntigens/"

# Write output files
library(openxlsx)
for (output_type in c("csv", "xlsx")) {
  if (output_type == "csv") {
    # Write CSV files
    write.csv(counts_df, file = paste0(wdir, "/", ctype, "_counts.csv"), row.names = FALSE)
    write.csv(counts_df, file = paste0(projects_dir, "/", ctype, "/", ctype, "_counts.csv"), row.names = FALSE)
  } else {
    # Write Excel files
    write.xlsx(counts_df, file = paste0(wdir, "/", ctype, "_counts.xlsx"), row.names = FALSE)
    write.xlsx(counts_df, file = paste0(projects_dir, "/", ctype, "/", ctype,  "_counts.xlsx"), row.names = FALSE)
  }
}

