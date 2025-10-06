# ==== HeatMap - Navarra ==== #
library(dplyr)

genes <- read.csv("/projects_eg/projects/TumorSpecificAntigens/CIMA/NKlist_complete.csv")

genes <- genes %>% rename(gene_name = Gene_ID, gene_id = ENS_ID)

wdir = "/datasets/joantoni/SRA_data/counts_v41/counts_v41"

#Open all log_tpm counts

counts <- read.csv(paste0(wdir, "/logTPM_v41.csv"))

# Filter for the gene list

counts_filtered <- counts %>% filter(gene_id %in% genes$gene_id)

# There is 1 missing gene that are in the gene table but no in our ToCs
missing_genes <- genes$gene_id[!genes$gene_id %in% counts_filtered$gene_id]

# HEATMAP

library(pheatmap)
library(tibble)

# Add the NK_names

counts_filtered <- left_join(counts_filtered, genes[c("NK_ID", "gene_id")], by = "gene_id" )

counts_filtered <- counts_filtered[, c(1, 10, 2:9)]

# Transform counts into logTPM

counts_filtered[, 3:10] <- log2(counts_filtered[, 3:10] + 1)

colnames(counts_filtered) <- gsub("^TPM_", "logTPM_", colnames(counts_filtered))                                                    

# Add the vaccine columns, since it will be needed for the annotation

counts_filtered <- left_join(counts_filtered, genes[c("gene_id", "MHC_vaccine_Wtmouse", "HLA_vaccine_Humanized")],
                             by = "gene_id")

# Keep only the NKs that have a yes in the vaccine columns
counts_filtered_yes <- counts_filtered %>% filter(MHC_vaccine_Wtmouse == "yes" | HLA_vaccine_Humanized == "yes")

counts_filtered_yes <- counts_filtered_yes %>% select(-logTPM_HepG2)

library(xlsx)
write.xlsx(counts_filtered_yes, paste0(wdir, "/NK_expression_by_HCC_v41.xlsx"), row.names = FALSE)
write.csv(counts_filtered_yes, paste0(wdir, "/NK_expression_by_HCC_v41.csv"), row.names = FALSE)


# Duplicate data to store the names
counts_names <- counts_filtered_yes


# Make sure the Counts values are numeric
counts_filtered_yes = mutate_all(counts_filtered_yes[,-c(1, 2, 10, 11)], function(x) as.numeric(as.character(x)))

# COnvert into matrix
matrix = as.matrix(counts_filtered_yes)
rownames(matrix) = counts_names$NK_ID
matrix = na.omit(matrix)


# Annotation
row_annot <- data.frame(
  MHC_vaccine = counts_names$MHC_vaccine_Wtmouse[match(genes$NK_ID, counts_names$NK_ID)],
  HLA_vaccine = counts_names$HLA_vaccine_Humanized[match(genes$NK_ID, counts_names$NK_ID)],
  row.names = genes$NK_ID  
)

vaccine_colours <- list(
  MHC_vaccine = c("yes" = "#F39C12", "no" = "#BDC3C7"),
  HLA_vaccine = c("yes" = "#16A085", "no" = "#95A5A6")
)

library(gtools)

nk_order <- mixedsort(rownames(matrix))

# Reorder the matrix
matrix <- matrix[nk_order, ]

# Also reorder row_annot to match
row_annot <- row_annot[nk_order, ]


ph = pheatmap(matrix, clustering_distance_cols = "correlation",clustering_distance_rows = "euclidean", clustering_method = "complete",
              treeheight_row = 0, treeheight_col = 0,
              annotation_row = row_annot,
              # annotation_col= col_annot,
              # annotation_names_col = FALSE,
              annotation_names_row = FALSE,
              # show_colnames = FALSE,
              # cutree_cols = 3,
              annotation_colors = vaccine_colours,
              color=colorRampPalette(c("#FCFBFF","#9388C0","#3D1778"))(30),
              fontsize = 9,
              main = "NK genes expression by HCC cell line")


png(paste0(wdir, "/NK_HCC_v41.png"), width = 1600, height = 1200, res = 300)
print(ph)
dev.off()   


pdf(paste0(wdir, "/NK_HCC_v41.pdf"), width = 10, height = 8)
print(ph)
dev.off()


