#!/bin/bash

# Define directories and files.
# PLINK_DIR and GEC_JAR can be overridden via environment variables; defaults
# assume this script is run from the "decode/small_molecule_gpcrs" working directory.
directory="${PLINK_DIR:-../../plink_files/hg38_plink_files}"
input_dir="."
gec_jar="${GEC_JAR:-./gec.jar}"
output_file="modifiers.tsv"
processed_regions_file="processed_regions.txt"

# Initialize output and processed regions files
rm -f "$output_file" "$processed_regions_file"
touch "$output_file" "$processed_regions_file"

# Add the header to the output file
echo -e "Uniprot\tregion\tmodifier\tmodified_p_value" > "$output_file"

# Declare associative arrays
declare -A gene_names
declare -A unique_entries

# Check if the directory exists
if [ -d "$directory" ]; then
  for input_file in "$input_dir"/*_output_file.tsv; do
    # Node 3 output layout: 1-13 deCODE + nearest_gene, 14 LIGAND,
    # 15-17 window chrom/start/stop.  (Before the window fix the ligand sat
    # in column 13 and the window in 14-16; hence the extra placeholder.)
    while IFS=$'\t' read -r _ _ _ _ _ _ _ _ _ _ _ _ _ Ligand Chrom Start Stop; do
      file="${directory}/${Chrom}_hg38.pgen"

      if [[ -f "$file" ]]; then
        chr=${Chrom}
        chr_num=$(echo ${Chrom} | cut -d 'r' -f 2)
        new_start=$((Start))
        new_stop=$((Stop))
        region="${chr_num}:${new_start}-${new_stop}"
        output_prefix="${chr_num}_${new_start}_${new_stop}_${Ligand}"

        if grep -qxF "$region" "$processed_regions_file"; then
          echo "Region $region already processed. Skipping."
          continue
        fi

        echo "Processing: $file"
        echo -e "${chr_num}\t${new_start}\t${new_stop}" > "${output_prefix}_locus.bed"
        grep EUR "${file%.pgen}.psam" | awk '{print $1}' > "${chr}_EUR.txt"

        if ! plink2 -pfile "${file%.pgen}" --max-alleles 2 --keep "${chr}_EUR.txt" \
          --extract bed0 "${output_prefix}_locus.bed" --make-bed --out "${output_prefix}"; then
          echo "Plink2 failed for ${file%.pgen}. Skipping."
          continue
        fi

        if java -jar "$gec_jar" -Xmx1g --effect-number --plink-binary "${output_prefix}" \
          --maf "${MAF_CUT:-0.05}" --genome --out "${output_prefix}"; then
          echo "GEC completed: ${output_prefix}.sum"

          if [[ -f "${output_prefix}.sum" ]]; then
            effective_number=$(awk 'NR==2 {print $2}' "${output_prefix}.sum")
            if [[ -n "$effective_number" && "$effective_number" != "0" ]]; then
              bonf_threshold=$(awk -v eff="$effective_number" 'BEGIN {printf "%.6g", 0.05 / eff}')
              echo -e "${Ligand}\t${region}\t${effective_number}\t${bonf_threshold}" >> "$output_file"
            else
              echo "Invalid or missing Effective_Number in ${output_prefix}.sum"
            fi
          else
            echo "Missing .sum file for ${output_prefix}. Skipping."
          fi
        else
          echo "GEC failed for ${output_prefix}. Skipping."
        fi

        echo "$region" >> "$processed_regions_file"
        gene_names["$region"]="$Ligand"
        echo "Added Ligand mapping: $region → ${Ligand}"

      else
        echo "Missing file: $file. Skipping."
      fi
    done < <(head -1 "$input_file")
  done
else
  echo "Directory $directory does not exist."
fi

