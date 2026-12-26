#!/bin/bash
# Node 5: proportion of tested variants in each ligand window that pass the
# ligand's GEC-derived significance threshold.
#
# Input : *_output_file.tsv from Node 3.  Columns:
#           1-13 deCODE summary stats + nearest_gene(s)
#           14   LIGAND (the gene whose window this file is)
#           15-17 window chrom / start / stop
#         modifiers.tsv from Node 4.
# Output: output_results.tsv  (Receptor, Gene, Fraction, N_tested, N_significant)
#
# The ligand is read from column 14, not from the nearest-gene annotation in
# column 13: since Node 3 now selects variants by genomic window, most variants
# in the window have some other nearest gene.
set -uo pipefail

modifiers_file="${MODIFIERS_FILE:-modifiers.tsv}"
output_file="${OUTPUT_RESULTS:-output_results.tsv}"
MAF_CUT="${MAF_CUT:-0.05}"

declare -A modifiers_values
while IFS=$'\t' read -r uniprot region modifier modified_p_value; do
    [[ -z "${uniprot:-}" ]] && continue
    modifiers_values["${uniprot^^}"]=$modified_p_value
done < <(tail -n +2 "$modifiers_file")

echo -e "Receptor\tGene\tFraction\tN_tested\tN_significant" > "$output_file"

# Receptor name from the filename prefix: drop pure-numeric tokens, drop the
# ligand token, de-duplicate, join remaining aliases with commas.
extract_receptor() {
    local prefix="$1" ligand="$2"
    local -a parts out=()
    IFS='_' read -r -a parts <<< "$prefix"
    local part e dup
    for part in "${parts[@]}"; do
        [[ "$part" =~ ^[0-9]+$ ]] && continue
        [[ "${part^^}" == "${ligand^^}" ]] && continue
        dup=0
        for e in "${out[@]:-}"; do [[ "$e" == "$part" ]] && dup=1; done
        (( dup )) || out+=("$part")
    done
    local IFS=','
    echo "${out[*]}"
}

shopt -s nullglob
for file in *_output_file.tsv; do
    file_prefix=$(basename "$file" "_output_file.tsv")

    # Ligand is constant within a file; take it from the first data row.
    ligand=$(awk -F'\t' 'NF>=14 {print toupper($14); exit}' "$file")
    if [[ -z "$ligand" ]]; then
        echo "  skip $file (no data rows)" >&2
        continue
    fi

    thr="${modifiers_values[$ligand]:-}"
    if [[ -z "$thr" ]]; then
        echo "  skip $file (no threshold for ligand $ligand in $modifiers_file)" >&2
        continue
    fi

    receptor=$(extract_receptor "$file_prefix" "$ligand")

    read -r total count < <(awk -F'\t' -v thr="$thr" -v mafcut="$MAF_CUT" '
        NF>=14 && $12+0 >= mafcut { t++; if ($8+0 < thr) c++ }
        END { printf "%d %d\n", t+0, c+0 }' "$file")

    if (( total > 0 )); then
        fraction=$(awk -v c="$count" -v t="$total" 'BEGIN{printf "%.6f", c/t}')
    else
        fraction="0.000000"
    fi

    printf "%s\t%s\t%s\t%d\t%d\n" "$receptor" "$ligand" "$fraction" "$total" "$count" >> "$output_file"
done

echo "Node 5 complete. Results written to $output_file"
