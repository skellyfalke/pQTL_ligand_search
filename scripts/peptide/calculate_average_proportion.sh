#!/bin/bash

# Define file paths
cleaned_output_file="cleaned_output_results.tsv"
modifiers_file="modifiers.tsv"
summary_stats_dir="./"
output_file="new_output_results_with_average_proportion.tsv"  # New output file with a different name

# Create the new output file with additional columns
header=$(head -n 1 $cleaned_output_file)
echo -e "${header}\tTotal Fraction\tSignificant Nearest Genes Count\tPercentage of Significant Genes\tAverage Proportion of Significant Variants per Gene" > $output_file

# Function to find the relevant summary_stats.bed file
find_summary_stats_file() {
    local receptor=$1
    IFS=',' read -ra ADDR <<< "$receptor"
    for r in "${ADDR[@]}"; do
        file=$(find $summary_stats_dir -type f -name "*${r}*_summary_stats.bed")
        if [ -n "$file" ]; then
            echo "$file"
            return
        fi
    done
    echo ""
}

echo "Starting processing..."

# Read the cleaned_output_results.tsv file line by line
tail -n +2 $cleaned_output_file | while IFS=$'\t' read -r receptor gene fraction; do
    echo "Processing Receptor: $receptor, Gene: $gene"

    # Find the modified p-value for the gene in modifiers.tsv
    modified_p_value=$(awk -F'\t' -v gene="$gene" '$1 == gene {print $4}' $modifiers_file)
    echo "Found modified p-value for Gene $gene: $modified_p_value"

    # Find the corresponding summary_stats.bed file
    summary_stats_file=$(find_summary_stats_file "$receptor")
    echo "Found summary stats file for Receptor $receptor: $summary_stats_file"

    # If the summary_stats.bed file exists and the modified p-value is found
    if [ -n "$summary_stats_file" ] && [ -n "$modified_p_value" ]; then
        echo "Calculating fraction for $summary_stats_file"

        # Count the total number of entries and the number of entries less than the modified p-value
        total_entries=$(awk -F'\t' 'NR > 1 {print $8}' $summary_stats_file | wc -l)
        exceeding_entries=$(awk -v mod_pval="$modified_p_value" -F'\t' 'NR > 1 {if ($8 < mod_pval) print $8}' $summary_stats_file | wc -l)
        
        # Calculate the fraction
        if [ "$total_entries" -gt 0 ]; then
            fraction_exceeding=$(echo "scale=4; $exceeding_entries / $total_entries" | bc)
        else
            fraction_exceeding="0"
        fi
        echo "Fraction of entries in $summary_stats_file with Pval < $modified_p_value: $fraction_exceeding"

        # Calculate the number of significant nearest genes
        significant_nearest_genes=$(awk -v mod_pval="$modified_p_value" -F'\t' '
            NR > 1 && $8 < mod_pval {
                genes[$13] = 1
            }
            END {
                print length(genes);
            }' $summary_stats_file)
        echo "Number of significant nearest genes in $summary_stats_file: $significant_nearest_genes"

        # Calculate the percentage of significant genes
        total_genes=$(awk -F'\t' 'NR > 1 {print $13}' $summary_stats_file | sort | uniq | wc -l)
        if [ "$total_genes" -gt 0 ]; then
            percentage_significant_genes=$(echo "scale=2; ($significant_nearest_genes / $total_genes) * 100" | bc)
        else
            percentage_significant_genes="0"
        fi
        echo "Percentage of significant genes in $summary_stats_file: $percentage_significant_genes%"

        # Calculate the average proportion of significant variants per gene
        average_proportion_significant_variants=$(awk -v mod_pval="$modified_p_value" -F'\t' '
            NR > 1 {
                total_variants[$13]++
                if ($8 < mod_pval) {
                    significant_variants[$13]++
                }
            }
            END {
                sum_proportions = 0
                count_genes = 0
                for (gene in total_variants) {
                    if (total_variants[gene] > 0) {
                        proportion = significant_variants[gene] / total_variants[gene]
                        sum_proportions += proportion
                        count_genes++
                    }
                }
                if (count_genes > 0) {
                    print sum_proportions / count_genes
                } else {
                    print 0
                }
            }' $summary_stats_file)
        echo "Average proportion of significant variants per gene in $summary_stats_file: $average_proportion_significant_variants"
    else
        fraction_exceeding="NA"
        significant_nearest_genes="NA"
        percentage_significant_genes="NA"
        average_proportion_significant_variants="NA"
        echo "Summary stats file or modified p-value not found for Receptor $receptor and Gene $gene"
    fi

    # Append the result to the new output file
    echo -e "$receptor\t$gene\t$fraction\t$fraction_exceeding\t$significant_nearest_genes\t$percentage_significant_genes\t$average_proportion_significant_variants" >> $output_file
done

echo "Process completed. Updated file: $output_file"

