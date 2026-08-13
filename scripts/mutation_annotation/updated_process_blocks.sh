#!/bin/bash

# Path to the modifiers file
modifiers_file="modifiers.tsv"
output_file="output_results.tsv"
output_file_with_counts="output_results_with_counts.tsv"

# Read the modifiers file and store the values in an associative array
declare -A modifiers_values
while IFS=$'\t' read -r uniprot region modifier modified_p_value; do
    modifiers_values["$uniprot"]=$modified_p_value
done < <(tail -n +2 "$modifiers_file")

# Output header to the result files
echo -e "Receptor-Ligand\tGene\tFraction" > "$output_file"
echo -e "Receptor-Ligand\tGene\tCount\tTotal\tFraction" > "$output_file_with_counts"

# Function to extract the receptor-ligand name from the file prefix
extract_receptor_ligand() {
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
    # Print the file being processed for debugging
    echo "Processing file: $file"
    
    file_prefix=$(basename "$file" "_output_file.tsv")
    
    # Extract receptor-ligand name
    receptor_ligand=$(extract_receptor_ligand "$file_prefix")
    
    # Initialize a count for each gene and total count
    declare -A count_entries
    declare -A total_entries

    # Iterate over each line in the output file
    while IFS=$'\t' read -r chr pos id rsid ref alt stat_value col8 col9 col10 col11 col12 col13 gene_start gene_end; do
        gene=$col13
        col8_value=$col8

        if [[ -n "${modifiers_values[$gene]}" ]]; then
            modifier_value=${modifiers_values[$gene]}
            total_entries["$gene"]=$((total_entries["$gene"] + 1))

            # Convert col8_value and modifier_value from scientific notation to decimal using printf
            col8_value_decimal=$(printf "%.5f" "$col8_value")
            modifier_value_decimal=$(printf "%.5f" "$modifier_value")

            # Debug: Print values before running the bc command
            #echo "Debug: col8_value=$col8_value_decimal, modifier_value=$modifier_value_decimal"

            if (( $(echo "$col8_value_decimal < $modifier_value_decimal" | bc -l) )); then
                count_entries["$gene"]=$((count_entries["$gene"] + 1))
            fi
        fi
    done < <(tail -n +2 "$file")

    # Debug: After processing file, print receptor-ligand and entries
    echo "Finished processing: $receptor_ligand"

    # Append the results for this output file to both output files
    for gene in "${!total_entries[@]}"; do
        count=${count_entries[$gene]:-0}
        total=${total_entries[$gene]:-0}
        
        # Ensure that both count and total are numeric and total is greater than zero
        echo "Debug: count=$count, total=$total before bc command"  # Add debugging info
        
        if [[ "$count" =~ ^[0-9]+$ && "$total" =~ ^[0-9]+$ && "$total" -gt 0 ]]; then
            # Set the scale to 5 to get 5 decimal places and print debug
            echo "Debug: Performing bc calculation: $count / $total"
            fraction=$(echo "scale=5; $count / $total" | bc -l)
        else
            fraction="N/A"  # Use N/A if total is not valid or is zero
        fi
        
        # Append to the original output_results file
        echo -e "$receptor_ligand\t$gene\t$fraction" >> "$output_file"
        
        # Append to the new output file with count and total
        echo -e "$receptor_ligand\t$gene\t$count\t$total\t$fraction" >> "$output_file_with_counts"
        
        # Debugging output to check values
        echo "Receptor: $receptor_ligand, Gene: $gene, Count: $count, Total: $total, Fraction: $fraction"
    done

    # Unset the count_entries and total_entries arrays for the next file
    unset count_entries
    unset total_entries
done

# Indicate script completion
echo "Script completed. Results written to $output_file and $output_file_with_counts"

