#!/bin/bash

# Paths to the input BED file and bigWig file.
# TOOL and bigwig_file can be overridden via environment variables; defaults
# assume this script is run from "decode/gene_files" with bigWigAverageOverBed
# on PATH.
bed_file="GPCR_Ligand_Genes_MANE_hg38.bed"
#bigwig_file="${PHYLOP447_BW:-../hg38.phyloP447way.bw}"
bigwig_file='hg38.phyloP7way.bw'
TOOL="${BIGWIG_AVERAGE_OVER_BED:-bigWigAverageOverBed}"

# Output file where the BED file with appended scores will be saved
output_file="GPCR_Ligand_Genes_MANE_hg38_with_conservation_7_species.bed"

# Read the BED file line by line
while read chr start end gene_name
do
    # Create a region in-memory as a BED format (with 4 fields: chr, start, end, name)
    region_bed=$(echo -e "$chr\t$start\t$end\t$gene_name")

    # Run bigWigAverageOverBed by providing the region directly using process substitution
    avg_score=$("$TOOL" \
                "$bigwig_file" <(echo "$region_bed") /dev/stdout | awk '{print $5}')

    # Append the current line with the average score to the output file
    echo -e "$chr\t$start\t$end\t$gene_name\t$avg_score" >> "$output_file"

done < "$bed_file"

echo "Conservation scores appended to $output_file"


