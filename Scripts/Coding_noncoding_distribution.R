# =============== CODING - NONCODING DISTRIBUTION OF THE CHOSEN GENES AMONG THE DIFFERENT CTYPES ===============#

library(dplyr)
library(openxlsx)

# Variables

wdir = "/datasets/joantoni/Tumor_Specific_Antigens/Filtered/"
ctypes = c("BLCA", "BRCA", "COAD", "KIRC", "HCC", "LUAD", "LUSC", "PRAD")

for (c in ctypes) {
  assign(c, read.csv(file = paste0(wdir, "TSA_filtered_", c, ".csv")))
}

coding_noncoding <- data.frame(
  protein_coding = numeric(length(ctypes)),
  noncoding = numeric(length(ctypes)),
  row.names = ctypes
)


# Fill in the counts for each cancer type
for (c in ctypes) {
  # Get the dataset for this cancer type
  current_data <- get(c)
  
  # Count coding and noncoding
  counts <- table(current_data$coding_noncoding)
  
  # Fill in the table
  coding_noncoding[c, "protein_coding"] <- ifelse("protein_coding" %in% names(counts), counts["protein_coding"], 0)
  coding_noncoding[c, "noncoding"] <- ifelse("noncoding" %in% names(counts), counts["noncoding"], 0)
}

write.csv(coding_noncoding, file = paste0(wdir, "coding_noncoding.csv"))





# =========== WHICH GENES APPEAR ON MORE THAN ONE CTYPE? ================== #

all_TSA <- rbind(BLCA, BRCA, COAD, HCC, KIRC, LUAD, LUSC, PRAD)

# Extract the list of the gene_ids
gene_ids <- c(all_TSA$gene_id)
unique_gene_ids <- c(unique(gene_ids))

# If I search for those gene ids in the counts matrixs, every gene its going to be a hit,
# I need to filter every counts for their respective filtered TSA

counts_dir = "/datasets/joantoni/SRA_data/"

for (f in ctypes) {
  assign(paste0(f, "_counts"), read.csv(file = paste0(counts_dir, f, "/", f, "_counts.csv")))
}

for (j in ctypes) {
  #get both df
  current_counts <- get(paste0(j, "_counts"))
  current_tsa <- get(j)
  #filter the counts only keeping the gens fount in their respective tsa
  current_counts_filtered <- filter(current_counts, gene_id %in% current_tsa$gene_id)
  #keep only first column and columns starting with logTPM
  current_counts_filtered <- current_counts_filtered[, c(1, grep("^logTPM", names(current_counts_filtered)))]
  #assign back the filtered counts
  assign(paste0(j, "_counts_filtered"), current_counts_filtered)
  #This shpuld give a BLCA_counts_filtered which has the same gene_ids has BLCA
}


repeated_genes <- data.frame(gene_id = unique_gene_ids,
                             ctypes = character(length(unique_gene_ids)))

repeated_genes <- repeated_genes %>% left_join(all_TSA %>% dplyr::select(gene_id, gene_name, coding_noncoding), by = "gene_id")

repeated_genes <- repeated_genes %>% unique() %>% as.data.frame()

repeated_genes <- repeated_genes %>% dplyr::select(c(1,3,4,2))

# Now, i need that unique_gene_ids goes through the filtered tsa or every ctype, 
# if the gene id is found in any tsa, i want to write the name of this tsa
# on the ctypes column




repeated_genes$ctypes <- ""
repeated_genes$n <- 0  # Initialize the count column

for (i in 1:length(unique_gene_ids)) {
  g <- unique_gene_ids[i]
  gene_ctypes <- c()
  
  for (j in ctypes) {
    current_tsa2 <- get(j)
    if (g %in% current_tsa2$gene_id) {
      gene_ctypes <- c(gene_ctypes, j)
    }
  }
  
  # Store the results
  repeated_genes$ctypes[repeated_genes$gene_id == g] <- paste(gene_ctypes, collapse = ", ")
  repeated_genes$n[repeated_genes$gene_id == g] <- length(gene_ctypes)  # Count them
}


# Filter and keep only the genes that appear on < ctype

repeated_genes <- repeated_genes %>% filter(repeated_genes$n > 1)




 # Now, for every unique gene_id i need to look into the filtered counts for every cancer
# and keep the cell line with the higest expression for this gene

highest_cell_lines <- data.frame(gene_id = unique_gene_ids,
                                 highest_cell = character(length(unique_gene_ids)))


# Pre-allocate for better performance
results_list <- vector("list", length(unique_gene_ids))

for (i in seq_along(unique_gene_ids)) {
  g <- unique_gene_ids[i]
  max_value <- -Inf
  best_cell_line <- ""
  
  for (c in ctypes) {
    current_df2 <- get(paste0(c, "_counts_filtered"))
    gene_only_df <- current_df2[current_df2$gene_id == g, ]
    
    if (nrow(gene_only_df) == 0) next
    
    # Find max across all cell line columns (excluding gene_id)
    expression_cols <- gene_only_df[1, -1, drop = FALSE]
    max_col_idx <- which.max(expression_cols)
    current_max <- as.numeric(expression_cols[1, max_col_idx])
    
    # Get cell line name
    cell_line_name <- gsub("^logTPM_", "", colnames(expression_cols)[max_col_idx]) %>% 
      paste0(" (", c, ")")
    
    if (current_max > max_value) {
      max_value <- current_max
      best_cell_line <- cell_line_name
    }
  }
  
  results_list[[i]] <- data.frame(gene_id = g,
                                  best_cell_line = best_cell_line,
                                  max_expression = max_value,
                                  stringsAsFactors = FALSE)
}

# Combine all results
highest_cell_lines <- do.call(rbind, results_list)



# Add the best cell line and max expession into repeated genes df by gene id

repeated_genes <- repeated_genes %>% 
  left_join(highest_cell_lines, by = "gene_id")



write.csv(repeated_genes, file = paste0(wdir, "repeated_genes_cells.csv"), row.names = FALSE)


better_cell_lines <- repeated_genes %>%
  count(best_cell_line, name = "count") %>%
  rename(cell_line = best_cell_line)

write.csv(better_cell_lines, file = paste0(wdir, "best_cells.csv"), row.names = FALSE)






























# Check which cancer types contain each gene
for (g in unique_gene_ids) {
  found_in_cancer_types <- c()  # Vector to store cancer types where gene is found
  
  for (j in ctypes) {
    current_tsa <- get(j)
    if (g %in% current_tsa$gene_id) {
      found_in_cancer_types <- c(found_in_cancer_types, j)
    }
  }
  
  # Write the cancer types to the ctypes column (comma-separated if multiple)
  repeated_genes$ctypes[repeated_genes$gene_id == g] <- paste(found_in_cancer_types, collapse = ", ")
}

better_cell_lines <- repeated_genes %>%
  count(best_cell_line, name = "count") %>%
  rename(cell_line = best_cell_line)

















# Frequency table for genes, ctypes and coding_noncoding
gene_count <- all_TSA %>%
  group_by(gene_name, gene_id) %>%
  summarise(
    count = n(),
    ctypes = paste(unique(ctype), collapse = ", "),
    coding_noncoding = first(coding_noncoding),
    .groups = "drop"
  ) %>%
  arrange(desc(count))

# Keep only n>1

gene_count <- gene_count %>% filter(gene_count$count > 1)

# Open Counts and filter for the repeated genes

counts_dir = "/datasets/joantoni/SRA_data/"

for (c in ctypes) {
  # Open counts
  assign(paste0(c, "_counts"), read.csv(file = paste0(counts_dir, c, "/", c, "_counts.csv")))
  #Filter the counts for the TSA that pass the threshold
  # Filter for trepeated genes
  current_df <- get(paste0(c, "_counts"))
  current_tsa <- get(c)
  filtered_df <- current_df %>% filter(gene_id %in% current_tsa$gene_id)
  #Keep only logTPM columns
  logTPM_df <- filtered_df %>% select(gene_id, starts_with("logTPM"))
  assign(paste0(c, "_counts"), logTPM_df)
}
  
highest_logTPM <- data.frame(
    gene_id = character(0),
    highest = character(0),
    stringsAsFactors = FALSE
  )
  
repeated_gene_list <- c(gene_count$gene_id)


for (g in repeated_gene_list) {
  max_value <- -Inf
  best_cell_line <- ""
  # Get every cancer type
  for (c in ctypes) {
    current_df2 <- get(paste0(c, "_counts"))
    # In this df, get the gene
    gene_only_df <- current_df2[current_df2$gene_id == g, ]
    #If the gen is not found, pas to the following ctype
    if (nrow(gene_only_df) == 0) next
    # Keep only the columns with the higest number
    max_col <- which.max(gene_only_df[1, -1])
    highest_df <- gene_only_df[, c(1, max_col + 1)]
    current_max <- as.numeric(gene_only_df[1, max_col + 1])
    cell_line_name <- gsub("^logTPM_", "", colnames(gene_only_df)[max_col + 1]) %>% paste0(" (", c, ")")
    # Check if this is the highest across all cancer types
    if (current_max > max_value) {
      max_value <- current_max
      best_cell_line <- cell_line_name
    }
  }
  
  #Add it to the final df (one row per gene with the overall highest cell line)
  if (best_cell_line != "") {
    highest_logTPM <- rbind(highest_logTPM, data.frame(
      gene_id = g,
      highest = best_cell_line
    ))
  }
}
    
gene_count <- left_join(gene_count, highest_logTPM %>% select(gene_id, highest), by = "gene_id") 

better_cells <- highest_logTPM$highest %>% 
  table() %>% 
  as.data.frame() %>%
  arrange(desc(Freq))  # Sort by frequency in descending order

write.csv(gene_count, file = paste0(wdir, "repeated_genes_cells.csv"), row.names = FALSE)

write.csv(better_cells, file = paste0(wdir, "best_cells.csv"), row.names = FALSE)    
    
  



