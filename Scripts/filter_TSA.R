# ========================== #
#       TSA SELECTION        #
# ========================== #

ctype = "BRCA"
wdir = paste0("/datasets/joantoni/SRA_data/", ctype)
TSA = read.csv(paste0(wdir, "/TSA_allDatasets(", ctype, ").csv"), sep = ";")

# Filter TSA for 10% of cases | Case3 ok
library(dplyr)

TSA_filtered <- TSA %>% filter(n > 10 & abundant_case3 == "ok")

write.csv(TSA_filtered, paste0(wdir, "/TSA_", ctype, "_filtered.csv"), row.names = FALSE)
