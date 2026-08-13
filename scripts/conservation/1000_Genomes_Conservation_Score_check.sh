#!/bin/bash

# Paths to the input BED file and the directory containing the VCF files.
# VCF_DIR can be overridden via an environment variable; default assumes the
# 1000 Genomes GRCh38 VCFs (see download_public_inputs.sh) have been placed in
# "decode/vcf".
bed_file="GPCR_Ligand_Genes_MANE_hg38.bed"
vcf_dir="${VCF_DIR:-../vcf}"

# Output file where the BED file with appended variant density, region length, and variant count will be saved
output_file="GPCR_Ligand_Genes_MANE_hg38_with_variant_density_just_genes.bed"

# Read the BED file line by line
while read chr start end gene_name
do
    # Extract just the chromosome number from the BED file (e.g., "chr14" -> "14")
    chr_number=$(echo "$chr" | sed 's/chr//')

    # Adjust start and end positions by subtracting 100Kb from start and adding 100Kb to end
    #adjusted_start=$((start - 100000))
    #adjusted_end=$((end + 100000))
    adjusted_start=$((start))
    adjusted_end=$((end))
    
    # Ensure that start does not go below 0
    if [ "$adjusted_start" -lt 0 ]; then
        adjusted_start=0
    fi

    # Construct the path to the corresponding VCF file for this chromosome
    vcf_file="${vcf_dir}/ALL.chr${chr_number}.shapeit2_integrated_snvindels_v2a_27022019.GRCh38.phased.vcf.gz"

    # Check if the VCF file exists for the chromosome
    if [ -f "$vcf_file" ]; then
        # Output the region being queried for debugging
        echo "Querying region: $chr:$adjusted_start-$adjusted_end in VCF: $vcf_file"

        # Use bcftools to calculate the number of variants in the adjusted region
        variant_count=$(bcftools view -r "${chr_number}:$adjusted_start-$adjusted_end" "$vcf_file" | grep -v "^#" | wc -l)

        # Check if variant_count is non-zero (for debugging)
        echo "Variant count for region $chr:$adjusted_start-$adjusted_end is: $variant_count"

        # Calculate the length of the adjusted region
        region_length=$((adjusted_end - adjusted_start))

        # Calculate variant density (variants per base pair)
        variant_density=$(echo "scale=6; $variant_count / $region_length" | bc)

        # Calculate the variant density per Kb (variants per 1,000 base pairs)
        per_kb_variant_density=$(echo "scale=6; $variant_count / ($region_length / 1000)" | bc)

        # Append the current line with the adjusted region length, variant count, variant density, and per Kb variant density to the output file
        echo -e "$chr\t$adjusted_start\t$adjusted_end\t$gene_name\t$region_length\t$variant_count\t$variant_density\t$per_kb_variant_density" >> "$output_file"
    else
        echo "VCF file for $chr not found! Skipping this region." >> "$output_file"
    fi

done < "$bed_file"

echo "Variant densities, region lengths, and variant counts appended to $output_file"

