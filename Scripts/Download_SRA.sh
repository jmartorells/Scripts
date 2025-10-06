#!/bin/bash

# Download Fastq from SRA

Project="COAD" #CANCER TYPE
CELL_LINE="" #Cell line
# Directories

mkdir -p /datasets/joantoni/SRA_data/$Project/$CELL_LINE/rawData
wdir=/datasets/joantoni/SRA_data/$Project/$CELL_LINE/rawData
cd $wdir #Where the fastq will be downloaded (check $vdb-config -i for downloading directory)

SRR=SRR8615578 #Run Number SRA


module load SRA-Toolkit/3.1.1


prefetch $SRR || { echo "Error: prefetch failed for $CELL_LINE"; exit 1; }

fastq-dump --gzip --split-3 $SRR || { echo "Error: download failed for $CELL_LINE"; exit 1; } #It will download compressed and creating 2 files if it is paired-end sequencing





