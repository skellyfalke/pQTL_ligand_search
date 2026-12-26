#!/bin/bash

# Path to the modifiers file
# MAF floor; must match Nodes 3/4/5/7.
MAF_CUT="${MAF_CUT:-0.05}"

modifiers_file="modifiers.tsv"
output_file="output_results.tsv"
output_file_with_counts="output_results_with_counts.tsv"

# Read the modifiers file and store the values in an associative array
declare -A modifiers_values
while IFS=$'\t' read -r uniprot region modifier modified_p_value; do
    modifiers_values["$uniprot"]=$modified_p_value
done < <(tail -n +2 "$modifiers_file")

# Output header to the result files
echo -e "Receptor\tGene\tFraction" > "$output_file"
echo -e "Receptor\tGene\tCount\tTotal\tFraction" > "$output_file_with_counts"

# Function to extract the receptor-ligand name from the file prefix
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
    # Print the file being processed
    echo "Processing file: $file"
    
    file_prefix=$(basename "$file" "_output_file.tsv")
    
    # Extract receptor-ligand name
    receptor=$(extract_receptor "$file_prefix")
    
    # Initialize a count for each gene and total count
    declare -A count_entries
    declare -A total_entries

    # Prepare a new filtered file for this specific output file
    filtered_output_file="filtered_files/${file_prefix}_filtered_output.tsv"
    mkdir -p filtered_files  # Ensure the directory exists
    echo -e "Chrom\tPos\tName\trsid\teffectAllele\totherAllele\tBeta\tPval\tminus_log10_pval\tSE\tN\tImpMAF\tnearest_gene(s)\tchr\tstart\tend" > "$filtered_output_file"

    # Iterate over each line in the output file
    # Node 3 layout since 2026-12-26: 14 = LIGAND, 15-17 = window.
    # Column 13 is the variant's own nearest gene, which after the switch to
    # window-based selection is usually NOT the ligand.
    while IFS=$'\t' read -r chr pos id rsid ref alt stat_value col8 col9 col10 col11 col12 col13 ligand win_chr win_start win_end; do
        gene=${ligand^^}
        col8_value=$col8
        # Same MAF floor as Nodes 3/4/5/7: ImpMAF is column 12.
        awk -v m="$col12" -v c="$MAF_CUT" 'BEGIN{exit !(m+0>=c+0)}' || continue

        if [[ -n "${modifiers_values[$gene]}" ]]; then
            modifier_value=${modifiers_values[$gene]}
            total_entries["$gene"]=$((total_entries["$gene"] + 1))

            # Use awk, not bc, for this comparison: bc cannot parse
            # scientific notation (e.g. "7.204e-05"), which real Pval
            # columns contain.
            if awk -v a="$col8_value" -v b="$modifier_value" 'BEGIN{exit !(a<b)}'; then
                count_entries["$gene"]=$((count_entries["$gene"] + 1))
                # Write the line to the filtered output file
                echo -e "$chr\t$pos\t$id\t$rsid\t$ref\t$alt\t$stat_value\t$col8\t$col9\t$col10\t$col11\t$col12\t$col13\t$ligand\t$win_chr\t$win_start\t$win_end" >> "$filtered_output_file"
            fi
        fi
    done < "$file"

    # Print after processing the file
    echo "Finished processing: $receptor"

    # Append the results for this output file to the result files
    for gene in "${!total_entries[@]}"; do
        count=${count_entries[$gene]:-0}
        total=${total_entries[$gene]:-0}

        # Print debug information before performing bc calculation
        echo "Debug: count=$count, total=$total before bc command"

        # Ensure count and total are numeric before using bc
        if [[ "$total" =~ ^[0-9]+$ ]] && [[ "$count" =~ ^[0-9]+$ ]]; then
            if [[ "$total" -gt 0 ]]; then
                # Perform division and rounding with precision (5 decimal places)
                fraction=$(echo "scale=5; ($count / $total)" | bc -l)
                echo "Debug: Performing bc calculation: $count / $total"
            else
                fraction="N/A"
            fi
        else
            fraction="Invalid Data"
        fi

        # Append to the original output file
        echo -e "$receptor\t$gene\t$fraction" >> "$output_file"
        
        # Append to the new output file with count and total
        echo -e "$receptor\t$gene\t$count\t$total\t$fraction" >> "$output_file_with_counts"

        # Print the result being written to the output files
        echo "Receptor: $receptor, Gene: $gene, Count: $count, Total: $total, Fraction: $fraction"
    done

    # Unset the count_entries and total_entries arrays for the next file
    unset count_entries
    unset total_entries
done

# Indicate script completion
echo "Script completed. Results written to $output_file and $output_file_with_counts. Filtered files are in the filtered_files directory."

