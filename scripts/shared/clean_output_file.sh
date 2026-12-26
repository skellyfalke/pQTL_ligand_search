#!/bin/bash
# Node 6: tidy Node 5's output.
# Node 5 now emits an already-clean, comma-joined receptor string with the
# ligand token removed, so this step only normalises whitespace and passes
# the row through.  Kept as a separate node so the pipeline shape in Figure 1
# still matches the code.
set -uo pipefail
input_file="${OUTPUT_RESULTS:-results/output_results.tsv}"
output_file="${CLEANED_RESULTS:-results/cleaned_output_results.tsv}"

head -n 1 "$input_file" > "$output_file"
tail -n +2 "$input_file" | while IFS=$'\t' read -r receptor gene fraction n_tested n_sig; do
  receptor="${receptor// /,}"
  receptor="$(sed 's/^,*//; s/,*$//; s/,\{2,\}/,/g' <<< "$receptor")"
  printf "%s\t%s\t%s\t%s\t%s\n" "$receptor" "$gene" "$fraction" "$n_tested" "$n_sig" >> "$output_file"
done
echo "Node 6 complete. Output: $output_file"
