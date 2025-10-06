#!/bin/bash

# Cancer type
Project="PRAD"

# Arrays of cell lines and SRR numbers (must be same length)
CELL_LINES=("PC_3" "VCaP" "MDA_PCa_2b" "LNCAPCLONEFGC" "22Rv1" "DU145")
SRRS=("SRR8615641" "SRR8618305" "SRR8615579" "SRR8615547" "SRR8616169" "SRR8615300")

module load SRA-Toolkit/3.1.1

for i in "${!CELL_LINES[@]}"; do
    CELL_LINE="${CELL_LINES[$i]}"
    SRR="${SRRS[$i]}"
    wdir="/datasets/joantoni/SRA_data/$Project/$CELL_LINE/rawData"
    mkdir -p "$wdir"
    (
        cd "$wdir" || exit 1
        prefetch "$SRR" || { echo "Error: prefetch failed for $CELL_LINE"; exit 1; }
        fastq-dump --gzip --split-3 "$SRR" || { echo "Error: download failed for $CELL_LINE"; exit 1; }
    ) &
done

wait # Wait for all background jobs to finish
echo "All downloads complete."