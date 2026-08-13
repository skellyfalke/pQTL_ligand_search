#!/bin/bash

# Path to the modifiers file
modifiers_file="modifiers.tsv"
output_file="output_results.tsv"

# Read the modifiers file and store the values in an associative array
declare -A modifiers_values
while IFS=$'\t' read -r uniprot region modifier modified_p_value; do
    modifiers_values["$uniprot"]=$modified_p_value
done < <(tail -n +2 "$modifiers_file")

# Output header to the result file
echo -e "Receptor\tGene\tFraction" > "$output_file"

# Function to extract the receptor name from the file prefix
extract_receptor() {
    local prefix="$1"
    IFS='_' read -r -a parts <<< "$prefix"
    receptors=()
    for part in "${parts[@]}"; do
        if ! [[ "$part" =~ ^[0-9]+$ ]]; then
            if [[ ! " ${receptors[@]} " =~ " ${part} " ]]; then
                receptors+=("$part")
            fi
        fi
    done
    echo "${receptors[*]}"
}

# Iterate over each output_file.tsv in the directory
for file in *_output_file.tsv; do
    file_prefix=$(basename "$file" "_output_file.tsv")
    
    # Extract receptor name
    receptor=$(extract_receptor "$file_prefix")
    
    # Initialize a count for each gene and total count
    declare -A count_entries
    declare -A total_entries

    # Prepare a new filtered file for this specific output file
    filtered_output_file="${file_prefix}_filtered_output.tsv"
    echo -e "Chrom\tPos\tName\trsid\teffectAllele\totherAllele\tBeta\tPval\tminus_log10_pval\tSE\tN\tImpMAF\tnearest_gene(s)\tchr\tstart\tend" > "$filtered_output_file"

    # Iterate over each line in the output file
    while IFS=$'\t' read -r chr pos id rsid ref alt stat_value col8 col9 col10 col11 col12 col13 gene_start gene_end; do
        gene=$col13
        col8_value=$col8

        if [[ -n "${modifiers_values[$gene]}" ]]; then
            modifier_value=${modifiers_values[$gene]}
            total_entries["$gene"]=$((total_entries["$gene"] + 1))
            # Use awk, not bc, for this comparison: bc cannot parse
            # scientific notation (e.g. "7.204e-05"), which real Pval
            # columns contain.
            if awk -v a="$col8_value" -v b="$modifier_value" 'BEGIN{exit !(a<b)}'; then
                count_entries["$gene"]=$((count_entries["$gene"] + 1))

                # Write the line to the filtered output file for this specific output file
                echo -e "Chrom\tPos\tName\trsid\teffectAllele\totherAllele\tBeta\tPval\tminus_log10_pval\tSE\tN\tImpMAF\tnearest_gene(s)\tchr\tstart\tend" >> "$filtered_output_file"
            fi
        fi
    done < "$file"

    # Append the results for this output file to the output file
    for gene in "${!total_entries[@]}"; do
        count=${count_entries[$gene]:-0}
        total=${total_entries[$gene]}
        fraction=$(echo "scale=5; $count / $total" | bc -l)
        echo -e "$receptor\t$gene\t$fraction" >> "$output_file"
    done

    # Unset the count_entries and total_entries arrays for the next file
    unset count_entries
    unset total_entries
done

# Indicate script completion
echo "Script completed. Results written to $output_file"

