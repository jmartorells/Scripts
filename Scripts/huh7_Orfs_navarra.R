# OPENING RIBOORF OUTPUT
library(dplyr)
library(stringr)

RiboOrf_dir <- "/projects_eg/projects/marta/FortesLab/250824_AmayaAnalysis_2ndTime/RibORF/"

data_s12 <- read.table(paste0(RiboOrf_dir, "H_S_1_S12_trimmed_raw/pred.pvalue.parameters.txt"), 
                   header = TRUE, 
                   sep = "\t", 
                   stringsAsFactors = FALSE)

data_s11 <- read.table(paste0(RiboOrf_dir, "H_C_1_S11_trimmed_raw/pred.pvalue.parameters.txt"), 
                       header = TRUE, 
                       sep = "\t", 
                       stringsAsFactors = FALSE)

hcc_filtered_tsa <- read.csv("/datasets/joantoni/Tumor_Specific_Antigens/Filtered/TSA_filtered_HCC.csv")

hcc_counts <- read.csv("/datasets/joantoni/SRA_data/HCC/HCC_counts.csv")
hcc_counts_filtered <- hcc_counts %>% filter(hcc_counts$gene_id %in% hcc_filtered_tsa$gene_id)
huh7 <- hcc_counts_filtered %>% select(c(1, ends_with("Huh7")))

huh7 <- huh7 %>% left_join(hcc_filtered_tsa %>% select("gene_id", "transcript_id", "gene_name", "coding_noncoding"), by = "gene_id")
huh7 <- huh7 %>% select(1, 5, 4, 6, 2, 3)                                       

huh7_transcripts <- c(huh7$transcript_id)


orf_s11 <- data_s11 %>% 
  mutate(transcript_id = str_replace(orfID, "\\..*", "")) %>% 
  select(transcript_id, everything(), -orfID)


transcript_max_pvalue <- orf_s11 %>%
  group_by(transcript_id) %>%
  slice_max(pred.pvalue, n = 1, with_ties = FALSE) %>%
  select(transcript_id, pred.pvalue) %>%
  ungroup()

huh7_s11 <- huh7 %>% left_join(transcript_max_pvalue, by = "transcript_id")



orf_s12 <- data_s12 %>% 
  mutate(transcript_id = str_replace(orfID, "\\..*", "")) %>% 
  select(transcript_id, everything(), -orfID)

transcript_max_pvalue_s12 <- orf_s12 %>%
  group_by(transcript_id) %>%
  slice_max(pred.pvalue, n = 1, with_ties = FALSE) %>%
  select(transcript_id, pred.pvalue) %>%
  ungroup()

huh7_s12 <- huh7 %>% left_join(transcript_max_pvalue_s12, by = "transcript_id")


# add everything on the same table
huh7_s11 <- huh7_s11 %>% 
  rename(pred.pvalue_s11 = pred.pvalue)

huh7_s12 <- huh7_s12 %>% 
  rename(pred.pvalue_s12 = pred.pvalue)

huh7_orfs <- huh7_s11 %>% 
  left_join(huh7_s12 %>% select(transcript_id, pred.pvalue_s12), by = "transcript_id")
