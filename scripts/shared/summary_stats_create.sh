#!/bin/bash

# Ensure the genes_sorted.bed file is available
GENES_FILE="genes_sorted.bed"
if [ ! -f "$GENES_FILE" ]; then
    echo "Error: $GENES_FILE not found!"
    exit 1
fi
HEADER="Chrom\tPos\tName\trsid\teffectAllele\totherAllele\tBeta\tPval\tminus_log10_pval\tSE\tN\tImpMAF\tnearest_gene(s)"
# Iterate over all .txt.gz files in the current directory
for file in *.txt.gz; do
    # Extract the prefix (file name without extension)
    prefix="${file%.txt.gz}"
    echo "Processing file: $file with prefix: $prefix"
    
    # Create variants.bed file with the same prefix and preserve input columns
    zcat "$file" | awk 'NR==1{header=$0; next} {print $1 "\t" $2-1 "\t" $2 "\t" $0}' > "${prefix}_variants_with_columns.bed"
    
    # Sort the variants.bed file
    bedtools sort -i "${prefix}_variants_with_columns.bed" > "${prefix}_variants_with_columns_sorted.bed"
    
    # Run bedtools closest
    # bedtools closest -a "${prefix}_variants_with_columns_sorted.bed" -b "$GENES_FILE" | awk 'BEGIN{FS=OFS="\t"}{print $4, $5, $6, $7, $8, $9, $10, $11, $12, $13, $14, $15, $16, $17, $18, $19}' > "${prefix}_variants_summary_stats.bed"
    bedtools closest -a "${prefix}_variants_with_columns_sorted.bed" -b "$GENES_FILE" | awk 'BEGIN{FS=OFS="\t"}{print $4, $5, $6, $7, $8, $9, $10, $11, $12, $13, $14, $15, $19}' > "${prefix}_variants_summary_stats.tmp"
    
    # Add header to the output file
    echo -e "$HEADER" > "${prefix}_variants_summary_stats.bed"
    cat "${prefix}_variants_summary_stats.tmp" >> "${prefix}_variants_summary_stats.bed"
    
    # Clean up intermediate files if necessary
    rm "${prefix}_variants_with_columns.bed"
    rm "${prefix}_variants_with_columns_sorted.bed"
    
    echo "Processed and sorted ${file}, summary stats saved as ${prefix}_variants_summary_stats.bed"
done

