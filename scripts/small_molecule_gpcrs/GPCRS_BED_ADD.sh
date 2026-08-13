#!/bin/bash

# Set locale
export LC_ALL=C

# Input files
file1="./GPCR_Ligands_Enzymes_Filtered.tsv"
file2="../MANE_hg38.bed"

# Temp files to hold lowercase transformation
temp1_sorted="temp1_sorted.tsv"
temp2_sorted="temp2_sorted.tsv"

# Clean trailing spaces
sed -i 's/[[:space:]]\+$//' $file1
sed -i 's/[[:space:]]\+$//' $file2

# Convert the specified columns to lowercase and sort in temp files
awk -F'\t' 'BEGIN { OFS = "\t" } { $4 = tolower($4); print }' $file1 | sort -t $'\t' -k4,4 > $temp1_sorted
awk -F'\t' 'BEGIN { OFS = "\t" } { $4 = tolower($4); print }' $file2 | sort -t $'\t' -k4,4 > $temp2_sorted

# Join the files on the specified columns (column 4 of file1 and column 4 of file2)
join -t $'\t' -1 4 -2 4 $temp1_sorted $temp2_sorted > GPCR_Ligands_bed.tsv

# Check if the join operation was successful
if [[ $? -ne 0 ]]; then
    echo "Error: Join operation failed."
    exit 1
fi

# Clean up temp files
rm $temp1_sorted $temp2_sorted

echo "Files have been joined and saved to GPCR_Ligands_bed.tsv"

