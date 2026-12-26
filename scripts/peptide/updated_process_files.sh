#!/usr/bin/env bash
#
# updated_process_files_noemoji_v6.sh
#
# GPCR_Ligands_bed.tsv (no header) columns:
#   gene   receptor   ligand   chr   start   end
#
# Creates genes_dict[RECEPTOR] = "GENE,CHR,START,END;GENE2,CHR2,START2,END2..."
#
# For each *_variants_summary_stats.bed file, tries every underscore‑
# delimited token after the first two, in order, until it finds one
# that exists in genes_dict.  That token is taken as the receptor.
# This is more robust for filenames like
#   12963_1_GPR107_GP107_variants_summary_stats.bed
# where the receptor is the fourth token (GP107).
#
# Adds ±100 000 bp window, forces gene names to upper‑case in output,
# and appends CHR, WINDOW_START, WINDOW_END to each matching row.
#
# Usage:
#   chmod +x updated_process_files_noemoji_v6.sh
#   ./updated_process_files_noemoji_v6.sh
#

set -euo pipefail

GPCR_FILE="GPCR_Ligands_bed.tsv"
# Minor-allele-frequency floor; must match the --maf passed to GEC in Node 4.
MAF_CUT="${MAF_CUT:-0.05}"
BED_GLOB="*_variants_summary_stats.bed"

[[ -f "$GPCR_FILE" ]] || { echo "Error: $GPCR_FILE not found." >&2; exit 1; }

declare -A genes_dict

echo "Reading $GPCR_FILE ..."

# TSV has no header
while IFS=$'\t' read -r gene receptor ligand chr start end; do
    [[ -z "$receptor" || -z "$gene" ]] && continue
    receptor_upper=${receptor^^}
    gene_upper=${gene^^}
    entry="${gene_upper},${chr},${start},${end}"
    if [[ -z "${genes_dict[$receptor_upper]:-}" ]]; then
        genes_dict[$receptor_upper]="$entry"
    else
        genes_dict[$receptor_upper]+=";$entry"
    fi
done < "$GPCR_FILE"

# Deduplicate
for receptor in "${!genes_dict[@]}"; do
    IFS=';' read -ra rows <<< "${genes_dict[$receptor]}"
    declare -A seen=()
    uniq_rows=()
    for row in "${rows[@]}"; do
        if [[ -z "${seen[$row]:-}" ]]; then
            uniq_rows+=("$row"); seen[$row]=1
        fi
    done
    genes_dict[$receptor]=$(IFS=';'; echo "${uniq_rows[*]}")
done

echo "Finished reading. genes_dict contains ${#genes_dict[@]} receptors."
echo

shopt -s nullglob
echo "Processing files matching $BED_GLOB ..."
for filepath in $BED_GLOB; do
    filename=$(basename -- "$filepath")
    prefix="${filename%_variants_summary_stats.bed}"
    IFS='_' read -r -a parts <<< "$prefix"

    # candidate tokens start after first two fields (often ID + count)
    receptor_upper=""
    for ((i=2; i<${#parts[@]}; i++)); do
        token_upper=${parts[i]^^}
        if [[ -n "${genes_dict[$token_upper]:-}" ]]; then
            receptor_upper=$token_upper
            break
        fi
    done

    if [[ -z "$receptor_upper" ]]; then
        echo "File: $filename   No matching receptor token found in genes_dict"
        continue
    fi

    echo "File: $filename   Receptor: $receptor_upper"

    genes_entry="${genes_dict[$receptor_upper]}"
    IFS=';' read -ra gene_details <<< "$genes_entry"
    for detail in "${gene_details[@]}"; do
        IFS=',' read -r gene chr start end <<< "$detail"
        start_window=$(( start - 100000 )); (( start_window < 0 )) && start_window=0
        stop_window=$(( end + 100000 ))
        output_file="${prefix}_${gene}_output_file.tsv"
        echo "  Extracting gene $gene (${chr}:${start_window}-${stop_window}) -> $output_file"

        # Select variants by GENOMIC WINDOW (gene +/- 100 kb), not by nearest-gene
        # annotation, so that the tested set is the same region whose LD structure
        # GEC uses to set the significance threshold.  Also apply the same MAF cut
        # that GEC is run with, so the correction covers the variants it is applied to.
        # Output columns: 1-13 original, 14 = LIGAND, 15-17 = window chr/start/stop.
        awk -v gene="$gene" -v chr="$chr" -v start_w="$start_window" -v stop_w="$stop_window" \
            -v mafcut="$MAF_CUT" \
            'BEGIN { OFS="\t" }
             NR==1 { next }
             $1 == chr && $2+0 >= start_w && $2+0 <= stop_w && $12+0 >= mafcut {
                 print $0, gene, chr, start_w, stop_w }' \
             "$filepath" > "$output_file"
    done
done

echo "Processing complete."
