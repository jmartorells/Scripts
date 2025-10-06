# ========= Heatmap - Cell Lines ====== #
library(dplyr)
library(openxlsx)

# Variables
ctype = "PRAD"

#wdir
wdir = paste0("/datasets/joantoni/SRA_data/", ctype)


# Open Counts
counts <-read.csv(paste0(wdir, "/", ctype, "_counts.csv"))

# Open gene list

genes <- read.csv(paste0(wdir, "/TSA_allDatasets(", ctype, ").csv"), sep = ";")

# Filter genes by 10%n and ok case3
# n=181 <- n > 3

genes_filtered <- genes %>% filter(genes$n > 7 & abundant_case3 == "ok")

write.csv(genes_filtered, file = paste0(wdir,"/TSA_filtered_", ctype, ".csv"), row.names = FALSE)
write.xlsx(genes_filtered, file = paste0(wdir,"/TSA_filtered_", ctype, ".xlsx"), row.names = FALSE)


# Filter the counts by keeping only the genes that appear on filtered

counts_filtered <- counts %>% filter(counts$gene_id %in% genes_filtered$gene_id)

counts_filtered <- counts_filtered[match(genes_filtered$gene_id, counts_filtered$gene_id), ]




# Keep interesting columns
genes_filtered <- genes_filtered %>% select(c(gene_id, gene_name, coding_noncoding))# WITH THE NEW ToCs, this part is not necessary

# #Change name from X to Geneid
# 
# data_frames <- list(Mahlavu = Mahlavu, Li7 = Li7, Li7_LIMORE = Li7_LIMORE, JHH_5_LIMORE = JHH_5_LIMORE, JHH_5 = JHH_5, HepG2 = HepG2,
#                     Huh7 = Huh7, Huh7_LIMORE = Huh7_LIMORE, JHH6_LIMORE = JHH6_LIMORE, JHH6 = JHH6)
# 
# rename_column <- function(df, old_name, new_name) {
#   names(df)[names(df) == old_name] <- new_name
#   return(df)
# }
# 
# data_frames <- lapply(data_frames, rename_column, "X", "gene_id")
# 
# list2env(data_frames, envir = .GlobalEnv)
# 
# #Takee out all that comes after "." on gene id
# data_frames2 <- list(Mahlavu = Mahlavu, Li7 = Li7, Li7_LIMORE = Li7_LIMORE, JHH_5_LIMORE = JHH_5_LIMORE, JHH_5 = JHH_5, HepG2 = HepG2,
#                      Huh7 = Huh7, Huh7_LIMORE = Huh7_LIMORE, JHH6_LIMORE = JHH6_LIMORE, JHH6 = JHH6)
# 
# no_points <- function(df) {
#   df$gene_id <- sub("\\..*$", "", df$gene_id)
#   return(df)
# }
# 
# data_frames2 <- lapply(data_frames2, no_points)
# 
# list2env(data_frames2, envir = .GlobalEnv)


# Get the filtered gene list

# genes <- read.csv(paste0(wdir, "/TSA_BRCA_filtered.csv"))
# 
# # Filter for the genes that are in the gene list
# 
# for (c in Cell_lines) {
#   original_df <- get(c)  
#   filtered_df <- original_df[original_df$gene_id %in% genes$gene_id, ]
#   assign(paste0(c, "_filtered"), filtered_df)  
# }
# 
# for (c in Cell_lines) {
#   filtered_df <- get(paste0(c, "_filtered"))
#   write.csv(filtered_df, 
#             file = paste0(wdir, "/logTPM_", c, "_filtered.csv"), 
#             row.names = FALSE)
# }
# 
# genes <- genes %>% select(c(gene_id, gene_name, coding_noncoding))

# Mahlavu_filtered <- Mahlavu[Mahlavu$gene_id %in% genes$gene_id, ]
# Li7_filtered <- Li7[Li7$gene_id %in% genes$gene_id, ]
# Li7_LIMORE_filtered <- Li7_LIMORE[Li7_LIMORE$gene_id %in% genes$gene_id, ]
# JHH_5_LIMORE_filtered <- JHH_5_LIMORE[JHH_5_LIMORE$gene_id %in% genes$gene_id, ]
# JHH_5_filtered <- JHH_5[JHH_5$gene_id %in% genes$gene_id, ]
# Huh7_filtered <- Huh7[Huh7$gene_id %in% genes$gene_id, ]
# Huh7_LIMORE_filtered <- Huh7_LIMORE[Huh7_LIMORE$gene_id %in% genes$gene_id, ]
# JHH6_LIMORE_filtered <- JHH6_LIMORE[JHH6_LIMORE$gene_id %in% genes$gene_id, ]
# JHH6_filtered <- JHH6[JHH6$gene_id %in% genes$gene_id, ]
# HLF_filtered <- HLF[HLF$gene_id %in% genes$gene_id, ]
# JHH2_filtered <- JHH2[JHH2$gene_id %in% genes$gene_id, ]
# 
# Toc_dir <- paste0(wdir, "/ToC_top_genes/HCC")
# 
# write.csv(Mahlavu_filtered, file = paste0(Toc_dir, "/logTPM_Mahlavu_top_genes_added.csv"), row.names = FALSE)
# write.csv(Li7_filtered, file = paste0(Toc_dir, "/logTPM_Li7_top_genes_added.csv"), row.names = FALSE)
# write.csv(Li7_LIMORE_filtered, file = paste0(Toc_dir, "/logTPM_Li7_LIMORE_top_genes_added.csv"), row.names = FALSE)
# write.csv(JHH_5_filtered, file = paste0(Toc_dir, "/logTPM_JHH5_top_genes_added.csv"), row.names = FALSE)
# write.csv(JHH_5_LIMORE_filtered, file = paste0(Toc_dir, "/logTPM_JHH5_LIMORE_top_genes_added.csv"), row.names = FALSE)
# write.csv(Huh7_filtered, file = paste0(Toc_dir, "/logTPM_Huh7_top_genes_added.csv"), row.names = FALSE)
# write.csv(Huh7_LIMORE_filtered, file = paste0(Toc_dir, "/logTPM_Huh7_LIMORE_top_genes_added.csv"), row.names = FALSE)
# write.csv(JHH6_LIMORE_filtered, file = paste0(Toc_dir, "/logTPM_JHH6_LIMORE_top_genes_added.csv"), row.names = FALSE)
# write.csv(JHH6_filtered, file = paste0(Toc_dir, "/logTPM_JHH6_top_genes_added.csv"), row.names = FALSE)
# write.csv(HLF_filtered, file = paste0(Toc_dir, "/logTPM_HLF_top_genes_added.csv"), row.names = FALSE)
# write.csv(JHH2_filtered, file = paste0(Toc_dir, "/logTPM_JHH2_top_genes_added.csv"), row.names = FALSE)


# ====================================================================================================================
#                         The TOCs are now prepared for the HeatMap                     #
# ======================================================================================================================

# wdir = "/datasets/joantoni/SRA_data"
# Toc_dir <- paste0(wdir, "/ToC_top_genes/HCC")
# 
# library(pheatmap)
# 
# Mahlavu_filtered <- read.csv(paste0(Toc_dir, "/logTPM_Mahlavu_top_genes_added.csv"))
# Li7_filtered <- read.csv(paste0(Toc_dir, "/logTPM_Li7_top_genes_added.csv"))
# Li7_LIMORE_filtered <- read.csv(paste0(Toc_dir, "/logTPM_Li7_LIMORE_top_genes_added.csv"))
# JHH5_filtered <- read.csv(paste0(Toc_dir, "/logTPM_JHH5_top_genes_added.csv"))
# JHH5_LIMORE_filtered <- read.csv(paste0(Toc_dir, "/logTPM_JHH5_LIMORE_top_genes_added.csv" ))
# HepG2_filtered <- read.csv(paste0(Toc_dir, "/logTPM_HepG2_top_genes_added.csv"))
# Huh7_filtered <- read.csv(paste0(Toc_dir, "/logTPM_Huh7_top_genes_added.csv" ))
# Huh7_LIMORE_filtered <- read.csv(paste0(Toc_dir, "/logTPM_Huh7_LIMORE_top_genes_added.csv"))
# JHH6_LIMORE_filtered <- read.csv(paste0(Toc_dir, "/logTPM_JHH6_LIMORE_top_genes_added.csv"))
# JHH6_filtered <- read.csv(paste0(Toc_dir, "/logTPM_JHH6_top_genes_added.csv"))
# HLF_filtered <- read.csv(paste0(Toc_dir, "/logTPM_HLF_top_genes_added.csv"))
# JHH2_filtered <- read.csv(paste0(Toc_dir, "/logTPM_JHH2_top_genes_added.csv"))
# 
# genes <- read.csv("/projects_eg/projects/TumorSpecificAntigens/HCC_47Candidates_SciAdv.csv")


# Fer una taula afegint les counts de totes les línies

# data <- get(paste0(cell_lines[1], "_filtered"))
# 
# 
# for (i in 2:length(Cell_lines)) {
#   df_name <- paste0(Cell_lines[i], "_filtered")
#   df <- get(df_name)
#   data <- left_join(data, df, by = "gene_id")
# }




# data <- HLF_filtered %>% left_join(Huh7_filtered, by = "gene_id") %>% 
#   left_join(Huh7_LIMORE_filtered, by = "gene_id") %>% 
#   left_join(JHH2_filtered, by = "gene_id") %>% 
#   left_join(JHH5_filtered, by = "gene_id") %>% 
#   left_join(JHH5_LIMORE_filtered, by = "gene_id") %>% 
#   left_join(JHH6_filtered, by = "gene_id") %>%
#   left_join(JHH6_LIMORE_filtered, by = "gene_id") %>% 
#   left_join(Li7_filtered, by = "gene_id") %>% 
#   left_join(Li7_LIMORE_filtered, by = "gene_id") %>% 
#   left_join(Mahlavu_filtered, by = "gene_id")


# data <- data %>% left_join(genes %>% select(gene_id, gene_name), by = "gene_id")
# data <- data %>% select(-gene_id, -starts_with("TPM"))
# data <- data %>% select(gene_name, everything())

# ====================================================================================

#                       HEATMAP

#=========================================================================0
library(pheatmap)
library(tibble)

# Save a copy of the data frame to keep the names
counts_filtered <- counts_filtered %>% left_join(genes_filtered %>% select(gene_id, gene_name), by = "gene_id")
counts_filtered <- counts_filtered %>% select(gene_id, gene_name, everything())

names <- counts_filtered

# for the graph, erase all the columns that start with TPM
counts_filtered <- counts_filtered %>% select(-starts_with("TPM"))


# COnvert everything into numeric
data = mutate_all(counts_filtered[, -c(1, 2)], function(x) as.numeric(as.character(x)))

# Convert into matrix
matrix = as.matrix(data)
rownames(matrix) = names$gene_name
matrix = na.omit(matrix)



# nozeros_matrix_log = matrix[,colSums(matrix) > 0]
# nozeros_matrix_log = nozeros_matrix_log[rowSums(nozeros_matrix_log) > 0,]



# row annotation
# row_annot <- data.frame(
#   Biotype = genes_filtered$coding_noncoding,
#   row.names = genes_filtered$gene_name
# )

row_annot <- genes_filtered %>%
  filter(gene_name %in% rownames(matrix)) %>%  
  select(gene_name, coding_noncoding) %>%
  column_to_rownames("gene_name") %>%
  rename(Biotype = coding_noncoding) 

row_annot <- row_annot[rownames(matrix), , drop = FALSE]

# row_annot = genes %>% select(gene_name, biotype)
# row_annot = row_annot %>% select(gene_name, biotype)
# row_annot = unique(row_annot)
# rownames(row_annot) = row_annot$gene_name
# 
# row_annot_chr = merge(annot, row_annot, by=c("gene_name"))
# row_annot_chr = row_annot_chr %>% select(gene_name, chr) %>% unique()
# rownames(row_annot_chr) = row_annot_chr$gene_name
# row_annot_chr = row_annot_chr %>% mutate(X_nonX = case_when(chr == "X" ~ "X",
#                                                             TRUE ~ "nonX"))
# row_annot_chr = row_annot_chr %>% select(X_nonX)
# row_annot = row_annot %>% select(-c(gene_name))
# 
# row_annotation = data.frame("X_nonX" = row_annot_chr,
#                             "gene_type" = row_annot)
# ## col annotation
# col_annot = data
# 
# 
# col_annot = df_5percent %>% select(patient, project) %>% subset(patient %in% colnames(df_5percent_expr_values))
# col_annot = unique(col_annot)
# rownames(col_annot) = col_annot$patient
# col_annot = col_annot %>% select(-c(patient))


biotype_colors <- list(
  Biotype = c("protein_coding" = "#F39C12", "noncoding" = "#16A085")
)

## heatmap_all_geneTypes keeping the matrix order!!! the first row is the biggest n

ph = pheatmap::pheatmap(
  matrix,
  cluster_rows = FALSE,  # <-- disables row clustering
  cluster_cols = TRUE,   # or FALSE, depending if you want to cluster columns
  clustering_distance_cols = "correlation",
  clustering_distance_rows = "euclidean",
  clustering_method = "complete",
  treeheight_row = 0,
  treeheight_col = 0,
  annotation_row = row_annot,
  annotation_names_row = FALSE,
  annotation_colors = biotype_colors,
  color = colorRampPalette(c("#FCFBFF", "#9388C0", "#3D1778"))(30),
  fontsize = 20,
  cellwidth = 80,
  cellheight = 35,
  fontsize_row = 16,
  fontsize_col = 16,
  main = paste0("Gene expression by ", ctype, " cell line")
)

print(ph)


png(paste0(wdir, "/", ctype, "_heatmap.png"), width = 16000, height = 12000, res = 300)
print(ph)
dev.off()   


pdf(paste0(wdir, "/", ctype, "_heatmap.pdf"), width = 30, height = 120)
print(ph)
dev.off()


# ph = pheatmap::pheatmap(matrix, clustering_distance_cols = "correlation",clustering_distance_rows = "euclidean", clustering_method = "complete",
#                         treeheight_row = 0, treeheight_col = 0,
#                         annotation_row = row_annot,
#                         # annotation_col= col_annot,
#                         # annotation_names_col = FALSE,
#                         annotation_names_row = FALSE,
#                         # show_colnames = FALSE,
#                         # cutree_cols = 3,
#                         annotation_colors = biotype_colors,
#                         color=colorRampPalette(c("#FCFBFF","#9388C0","#3D1778"))(30),
#                         fontsize = 9,
#                         cellwidth = 25,
#                         cellheight = 6.5,
#                         fontsize_row = 6,
#                         fontsize_col = 6,
#                         main = paste0("Gene expression by ", ctype, " cell line"))








#If there is need tgo separate from coding or noncoding

genes_filtered_coding <- genes_filtered %>% filter(genes_filtered$coding_noncoding == "protein_coding")
genes_filtered_noncoding <- genes_filtered %>% filter(genes_filtered$coding_noncoding == "noncoding")


matrix_coding <- matrix[rownames(matrix) %in% genes_filtered_coding$gene_name, ]

matrix_noncoding <- matrix[rownames(matrix) %in% genes_filtered_noncoding$gene_name, ]

ph_coding = pheatmap::pheatmap(matrix_coding, clustering_distance_cols = "correlation",clustering_distance_rows = "euclidean", clustering_method = "complete",
                        treeheight_row = 0, treeheight_col = 0,
                        # annotation_row = row_annot,
                        # annotation_col= col_annot,
                        # annotation_names_col = FALSE,
                        annotation_names_row = FALSE,
                        # show_colnames = FALSE,
                        # cutree_cols = 3,
                        # annotation_colors = biotype_colors,
                        color=colorRampPalette(c("#FCFBFF","#9388C0","#3D1778"))(30),
                        fontsize = 9,
                        main = paste0("Protein Coding Gene expression by ", ctype, " cell line"))
print(ph_coding)

png(paste0(wdir, "/", ctype, "_heatmap_coding.png"), width = 1600, height = 1200, res = 300)
print(ph_coding)
dev.off()   


pdf(paste0(wdir, "/", ctype, "_heatmap_coding.pdf"), width = 10, height = 8)
print(ph_coding)
dev.off()


ph_noncoding = pheatmap::pheatmap(matrix_noncoding, clustering_distance_cols = "correlation",clustering_distance_rows = "euclidean", clustering_method = "complete",
                               treeheight_row = 0, treeheight_col = 0,
                               # annotation_row = row_annot,
                               # annotation_col= col_annot,
                               # annotation_names_col = FALSE,
                               annotation_names_row = FALSE,
                               # show_colnames = FALSE,
                               # cutree_cols = 3,
                               # annotation_colors = biotype_colors,
                               color=colorRampPalette(c("#FCFBFF","#9388C0","#3D1778"))(30),
                               fontsize = 2.5,
                               cellwidth = 60,
                               cellheight = 3,
                               fontsize_row = 7,
                               fontsize_col = 7,
                               main = paste0("Noncoding Gene expression by ", ctype, " cell line"))
print(ph_noncoding)

png(paste0(wdir, "/", ctype, "_heatmap_noncoding.png"), width = 1600, height = 1200, res = 300)
print(ph_noncoding)
dev.off()   


pdf(paste0(wdir, "/", ctype, "_heatmap_noncoding.pdf"), width = 10, height = 8)
print(ph_noncoding)
dev.off()










# ========================================================== # 

# REPEAT THE HEATMAPS ONLY KEEPING THE NONCODING GENES

# ========================================================== # 

library(dplyr)
library(openxlsx)

#ctypes
ctypes = c( "BLCA", "BRCA", "COAD", "HCC", "KIRC", "LUAD", "LUSC", "PRAD")

#filtered TSA dir
wdir = "/datasets/joantoni/Tumor_Specific_Antigens/Filtered/"

#Open the filtered TSA

for (c in ctypes) {
  # Open the filtered TSA
  assign(c, read.csv(paste0(wdir, "TSA_filtered_", c, ".csv")))
  # Keep only the noncoding
  current_tsa <- get(c)
  current_tsa_nc <- current_tsa %>% filter(current_tsa$coding_noncoding == "noncoding")
  # Transfer the noncoding df
  assign(paste0(c, "_noncoding_tsa"), current_tsa_nc)
  # Save the noncoding TSA
  write.csv(current_tsa_nc, file = paste0(wdir, "TSA_filtered_nc_", c, ".csv"), row.names = FALSE)
  write.xlsx(current_tsa_nc, file = paste0(wdir, "TSA_filtered_nc_", c, ".xlsx"), row.names = FALSE)
}

# Keep only the noncoding tsa
rm(list = ls()[!grepl("noncoding_tsa$", ls())])


library(dplyr)
library(openxlsx)
#ctypes
ctypes = c( "BLCA", "BRCA", "COAD", "HCC", "KIRC", "LUAD", "LUSC", "PRAD")
#filtered TSA dir
wdir = "/datasets/joantoni/Tumor_Specific_Antigens/Filtered/"
#coun5ts dir
counts_dir = paste0("/datasets/joantoni/SRA_data/")

 #COUNTS

for (c in ctypes) {
  # Read the counts
  assign(paste0(c,"_counts"), read.csv(paste0(counts_dir, c,  "/", c, "_counts.csv")))
  # Filter every count only keeping the genes that are in tsa noncoding
  tsa_nc <- get(paste0(c, "_noncoding_tsa"))
  counts <- get(paste0(c, "_counts"))
  # Filter
  counts_nc <- counts %>% filter(counts$gene_id %in% tsa_nc$gene_id)
  # get it back
  assign(paste0(c, "_noncoding_counts"), counts_nc )

}




