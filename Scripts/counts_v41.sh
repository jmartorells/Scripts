#!/bin/bash
#SBATCH -p normal            # Partition to submit to
#SBATCH --cpus-per-task=14
#SBATCH --mem-per-cpu 13Gb     # Memory in MB
#SBATCH -J featurecounts           # job name
#SBATCH -o logs/featurecounts.%j.out    # File to which standard out will be written
#SBATCH -e logs/featurecounts.%j.err    # File to which standard err will be written

module purge
module load Subread/2.0.3

DIR=/datasets/joantoni/SRA_data/
mkdir -p $DIR/counts_v41/logs

OUTDIR=$DIR/counts_v41
ANNOTGENE="/bicoh/MARGenomics/AnalysisFiles/Annot_files_GTF/Human/gencode.v41.primary_assembly.annotation.gtf"

# Get all BAM files excluding folders with underscores
ALL_INPUT=$(ls /datasets/joantoni/SRA_data/*/02_ReadMapping/BAM_Files/*.bam 2>/dev/null | grep -v -E "SRA_data/[^/]*_[^/]*/02_ReadMapping")

# Separate Mahlavu from others
MAHLAVU_INPUT=$(echo "$ALL_INPUT" | grep "Mahlavu")
OTHER_INPUT=$(echo "$ALL_INPUT" | grep -v "Mahlavu" | paste -sd " " -)

echo "Processing non-Mahlavu files:"
echo $OTHER_INPUT

echo "Processing Mahlavu files:"
echo $MAHLAVU_INPUT

# Run featureCounts for non-Mahlavu samples (with --countReadPairs)
if [[ -n "$OTHER_INPUT" ]]; then
    featureCounts -T $SLURM_CPUS_PER_TASK -s 0 -p -t exon --countReadPairs --largestOverlap -g gene_id -a $ANNOTGENE -o $OUTDIR/CountsTable_others.txt $OTHER_INPUT
fi

# Run featureCounts for Mahlavu samples (without --countReadPairs)
if [[ -n "$MAHLAVU_INPUT" ]]; then
    featureCounts -T $SLURM_CPUS_PER_TASK -s 0 -p -t exon --largestOverlap -g gene_id -a $ANNOTGENE -o $OUTDIR/CountsTable_Mahlavu.txt $MAHLAVU_INPUT
fi

# Merge the count tables if both exist
if [[ -f "$OUTDIR/CountsTable_others.txt" && -f "$OUTDIR/CountsTable_Mahlavu.txt" ]]; then
    echo "Merging count tables..."
    # Extract header from the first file
    head -1 $OUTDIR/CountsTable_others.txt > $OUTDIR/CountsTable_merged.txt
    
    # Extract data (skip header) from both files and merge by gene_id
    tail -n +2 $OUTDIR/CountsTable_others.txt > $OUTDIR/temp_others.txt
    tail -n +2 $OUTDIR/CountsTable_Mahlavu.txt > $OUTDIR/temp_mahlavu.txt
    
    # Join the files on the first column (gene_id)
    join -t $'\t' -1 1 -2 1 <(sort -k1,1 $OUTDIR/temp_others.txt) <(sort -k1,1 $OUTDIR/temp_mahlavu.txt) >> $OUTDIR/CountsTable_merged.txt
    
    # Clean up temporary files
    rm $OUTDIR/temp_others.txt $OUTDIR/temp_mahlavu.txt
    
    echo "Final merged count table created: $OUTDIR/CountsTable_merged.txt"
elif [[ -f "$OUTDIR/CountsTable_others.txt" ]]; then
    cp $OUTDIR/CountsTable_others.txt $OUTDIR/CountsTable_merged.txt
elif [[ -f "$OUTDIR/CountsTable_Mahlavu.txt" ]]; then
    cp $OUTDIR/CountsTable_Mahlavu.txt $OUTDIR/CountsTable_merged.txt
fi
