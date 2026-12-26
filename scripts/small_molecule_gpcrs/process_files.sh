#!/bin/bash

# Read the GPCR_Ligands_bed.tsv file and create an associative array mapping receptor names to gene details
# MAF floor; must match the --maf passed to GEC in Node 4.
MAF_CUT="${MAF_CUT:-0.05}"

declare -A genes_dict

echo "Reading GPCR_Ligands_bed.tsv..."

while IFS=$'\t' read -r gene receptor ligand ligand_type chr start end; do
    receptor_upper=${receptor^^}
    gene_upper=${gene^^}
    if [[ -z "${genes_dict[$receptor_upper]}" ]]; then
        genes_dict[$receptor_upper]="${gene_upper},${chr},${start},${end}"
    else
        genes_dict[$receptor_upper]+=";${gene_upper},${chr},${start},${end}"
    fi
done < GPCR_Ligands_bed.tsv

# Remove duplicate entries in the values of the dictionary
for receptor in "${!genes_dict[@]}"; do
    IFS=';' read -ra gene_details <<< "${genes_dict[$receptor]}"
    unique_gene_details=($(echo "${gene_details[@]}" | tr ' ' '\n' | sort -u | tr '\n' ' '))
    genes_dict[$receptor]=$(IFS=';'; echo "${unique_gene_details[*]}")
done

echo "Finished reading GPCR_Ligands_bed.tsv. Contents of genes_dict:"
for key in "${!genes_dict[@]}"; do
    echo "$key: ${genes_dict[$key]}"
done

# Iterate over each file in the directory ending with _variants_summary_stats.bed
echo "Processing _variants_summary_stats.bed files..."

for filepath in *_variants_summary_stats.bed; do
    if [[ -f $filepath ]]; then
        filename=$(basename -- "$filepath")
        prefix="${filename%_variants_summary_stats.bed}"
        
        # Extract the receptor name part (assuming it is the third part after splitting by '_')
        IFS='_' read -r -a parts <<< "$prefix"
        receptor="${parts[2]^^}"
        
        echo "Processing file: $filename with receptor: $receptor"
        
        # Check if the receptor exists in the genes dictionary
        if [[ -n "${genes_dict[$receptor]}" ]]; then
            IFS=';' read -ra gene_details <<< "${genes_dict[$receptor]}"
            
            for gene_detail in "${gene_details[@]}"; do
                IFS=',' read -r gene chr start end <<< "$gene_detail"
                start_window=$(( start - 100000 )); (( start_window < 0 )) && start_window=0
                stop_window=$(( end + 100000 ))
                output_file="${prefix}_${gene}_output_file.tsv"

                echo "Filtering for gene: $gene in file: $filename"

                # Use awk to filter the file and append chr, start, and end to the output file
                # Window + MAF selection (see peptide branch for rationale).
                # Output columns: 1-13 original, 14 = LIGAND, 15-17 = window chr/start/stop.
                awk -v gene="$gene" -v chr="$chr" -v start="$start_window" -v end="$stop_window" \
                    -v mafcut="$MAF_CUT" \
                    'BEGIN { OFS = "\t" }
                     NR==1 { next }
                     $1 == chr && $2+0 >= start && $2+0 <= end && $12+0 >= mafcut {
                         print $0, gene, chr, start, end }' "$filepath" > "$output_file"
                
                echo "Generated output file: $output_file"
            done
        else
            echo "No entry for receptor: $receptor in genes_dict"
        fi
    else
        echo "No matching files found for pattern *_variants_summary_stats.bed"
    fi
done

echo "Processing complete."


