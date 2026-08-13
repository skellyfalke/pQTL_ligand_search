#!/bin/bash

# Input file
input_file="output_results.tsv"
# Output file
output_file="cleaned_output_results.tsv"

# Create an array of all gene entries
genes=($(tail -n +2 "$input_file" | cut -f2))

# Create the output file and add the header
#echo -e "Receptor\tGene\tFraction\tSuccess Rate (%)" > "$output_file"
echo -e "Receptor\tGene\tFraction" > "$output_file"

# Read the input file line by line
tail -n +2 "$input_file" | while IFS=$'\t' read -r receptor gene fraction; do
  # Replace spaces with commas in the receptor column
  receptor_with_commas="${receptor// /,}"

  # Remove any gene substring if it appears as a whole word in the receptor
  cleaned_receptor="$receptor_with_commas"
  for g in "${genes[@]}"; do
    if [[ $receptor =~ (^|[[:space:]])"$g"($|[[:space:]]) ]]; then
      cleaned_receptor=$(echo "$cleaned_receptor" | sed -E "s/(^|,)$g($|,)/,/g")
    fi
  done

  # Trim leading or trailing commas (if any)
  cleaned_receptor=$(echo "$cleaned_receptor" | sed 's/^,*//;s/,*$//')

  # Calculate the Success Rate
  success_rate=$(echo "$fraction * 100" | bc -l)
  # Format the Success Rate to two decimal places
  formatted_success_rate=$(printf "%.2f" "$success_rate")

  # Write the cleaned line to the output file
  #echo -e "$cleaned_receptor\t$gene\t$fraction\t$formatted_success_rate" >> "$output_file"
  echo -e "$cleaned_receptor\t$gene\t$fraction" >> "$output_file"
done

echo "Cleaning complete. Output saved to $output_file."

