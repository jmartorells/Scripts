# OPENINING MANIFEST .JSON ========================0

library(jsonlite)
library(dplyr)
library(tidyverse)
library(vcfR)



# Read the VCF file
vcf <- read.vcfR("/datasets/Hartwig/hmf_dr_464/CPCT02010471T.purple.somatic.vcf.gz")

# ==== MANERA DEF ER-HO AMB VCFr ==========


# Convert to data frame for easier manipulation
vcf_df <- vcfR2tidy(vcf)

# Extract different parts
fix_data <- vcf_df[["fix"]]
info_data <- vcf_df[["meta"]]
gt_data <- vcf_df[["gt"]]


# ========== FERHO AMB BIOCONDUCTOR
library(VariantAnnotation)

vcf <- readVcf("/datasets/Hartwig/hmf_dr_464/CPCT02010471T.purple.somatic.vcf.gz")

# Inspect the header ====
header(vcf)

# Extract names of the samples
samples <- samples(header(vcf))
# Two samples per patient: R is for normal, T is for tumor

# gENOTYPE DATA CAN be used as a guide to know what every data frame means
genotype_data <- geno(header(vcf)) %>% as.data.frame()

# This is how you extract the info stored on every geno data frame
GT <- geno(vcf)$GT
AD <- geno(vcf)$AD
AF <- geno(vcf)$AF

# Try to do the same on info

variants <- info(vcf) %>% as.data.frame()

# To know what do the columns on info means do:
meaning_info <- info(header(vcf))

list_data <- meaning_info@listData %>% as.data.frame()

list_data_names <- meaning_info@rownames %>% as.data.frame()

meaning_info <- cbind(list_data_names, list_data)

# PAVE TI HAS DE VARIANT EFFECT (MISSENSE, BLABLA,...)




