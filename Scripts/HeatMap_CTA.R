# ========= Heatmap - CTA HCC ====== #
library(dplyr)

# Variables

wdir = "/projects_eg/projects/TumorSpecificAntigens/CGAs_Testis/" # The .csv with the genes of interest are here

outdir = "/projects_eg/projects/TumorSpecificAntigens/CGAs_Testis/HCC_expression/"

counts <- read.csv("/datasets/joantoni/SRA_data/HCC/HCC_counts.csv")

current_list = "ncCGAs" #change to the current file name

# Filter the counts for the genes on the list 

CGA <- read.csv(paste0(wdir, current_list, ".csv"))

counts_filtered <- counts %>% filter(counts$gene_id %in% CGA$gene_id)


# Add gene names
counts_names <- counts_filtered %>% left_join(CGA %>% select(gene_id, gene_name), by = "gene_id")
data <- counts_names %>% select(gene_id, gene_name, everything())
data <- data %>% select (-starts_with("TPM"))

write.csv(data, file = paste0(outdir, current_list, "_HCC.csv"), row.names = FALSE)

#duplicate to keep the names
counts_duplicated <- counts_names

# Erase the logical values
data <- data[, -c(1,2)]
data <- data %>% select (-starts_with("TPM"))

#convert into matrix
matrix = as.matrix(data)

# Add the gene name
row.names(matrix) <- counts_duplicated$gene_name

# check if they are in the same order
all(row.names(matrix) == counts_duplicated$gene_name)





# ====================================================================================

#                       HEATMAP

#=========================================================================0
library(pheatmap)
library(tibble)

ph = pheatmap::pheatmap(
  matrix,
  cluster_rows = FALSE,  # <-- disables row clustering
  cluster_cols = TRUE,   # or FALSE, depending if you want to cluster columns
  clustering_distance_cols = "correlation",
  clustering_distance_rows = "euclidean",
  clustering_method = "complete",
  treeheight_row = 0,
  treeheight_col = 0,
  annotation_names_row = FALSE,
  #annotation_colors = biotype_colors,
  color = colorRampPalette(c("#FCFBFF", "#9388C0", "#3D1778"))(30),
  fontsize = 9,
  cellwidth = 35,
  cellheight = 12,
  fontsize_row = 9,
  fontsize_col = 10,
  main = paste0(current_list, " expression by HCC cell line")
)

print(ph)

pdf(paste0(outdir, current_list,".pdf"), width = 10, height = 15)
print(ph)
dev.off()



