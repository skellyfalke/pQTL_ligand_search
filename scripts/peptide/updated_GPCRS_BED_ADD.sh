# Set locale
export LC_ALL=C

# Input files
file1="./Ligands_GPCR_Ligands_Gene_Name.tsv"
file2="./MANE_hg38.bed"

# Temp files to hold lowercase transformation
temp1_sorted="temp1_sorted.tsv"
temp2_sorted="temp2_sorted.tsv"
temp_joined="temp_joined.tsv"

# Clean trailing spaces
sed -i 's/[[:space:]]\+$//' $file1
sed -i 's/[[:space:]]\+$//' $file2

# Convert the specified columns to lowercase and sort in temp files
awk -F'\t' 'BEGIN { OFS = "\t" } { $3 = tolower($3); print }' $file1 | sort -t $'\t' -k3,3 > $temp1_sorted
awk -F'\t' 'BEGIN { OFS = "\t" } { $4 = tolower($4); print }' $file2 | sort -t $'\t' -k4,4 > $temp2_sorted

# Join the files on the specified columns (column 2 of file1 and column 4 of file2)
join -t $'\t' -1 3 -2 4 $temp1_sorted $temp2_sorted > $temp_joined

# Convert column 1 to uppercase
awk -F'\t' 'BEGIN { OFS = "\t" } { $1 = toupper($1); print }' $temp_joined > GPCR_Ligands_bed.tsv

# Check if the join operation was successful
if [[ $? -ne 0 ]]; then
    echo "Error: Join operation failed."
    exit 1
fi

# Clean up temp files
rm $temp1_sorted $temp2_sorted $temp_joined

echo "Files have been joined and saved to GPCR_Ligands_bed.tsv"

