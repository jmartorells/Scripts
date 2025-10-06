# ================== Which genes appear on >1 TSA list? ================== #
library(dplyr)

# Variables

ctypes = c("BLCA", "BRCA", "COAD", "HCC", "KIRC", "LUAD", "LUSC", "PRAD")

wdir = "/datasets/joantoni/SRA_data"

# OPen the TSA lists

for (i in ctypes) {
  assign(i, read.csv(file = paste0(wdir, "/", i, "/TSA_filtered_", i, ".csv")))
}

# Keep only the genes that appear in at leat 2

