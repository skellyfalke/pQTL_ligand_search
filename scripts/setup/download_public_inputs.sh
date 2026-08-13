#!/bin/bash
# Downloads the publicly-downloadable inputs used by this pipeline into the
# current working directory (run this from your "decode" working directory).
#
# What this script DOES fetch automatically:
#   - hg38.phyloP447way.bw   (UCSC, 447-way vertebrate phyloP conservation)
#   - bigWigAverageOverBed   (UCSC userApps binary, needed by
#                             calculate_phylop_conservation.sh and
#                             gene_files/append_across_species_conservation_scores.sh)
#
# What it CANNOT fetch automatically, and why (printed below as reminders):
#   - deCODE pQTL summary statistics   -> requires registration/terms of use
#   - GPCRdb endogenous ligand table   -> exported via their web UI, not a flat file
#   - MANE hg38 gene coordinates (MANE_hg38.bed) -> needs conversion from the
#     official MANE annotation (GFF/GTF -> 4-column BED)
#   - 1000 Genomes GRCh38 phased VCFs  -> large per-chromosome files, choose a
#     mirror/release yourself
#   - GEC.jar, PLINK2                  -> separate academic tools, obtain per
#     your institution's usual process
set -euo pipefail

echo "== Downloading hg38.phyloP447way.bw (UCSC, ~9.3 GB) =="
if [[ -f hg38.phyloP447way.bw ]]; then
    echo "hg38.phyloP447way.bw already present, skipping."
else
    curl -L --fail -o hg38.phyloP447way.bw \
        "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/phyloP447way/hg38.phyloP447way.bw"
fi

echo "== Downloading bigWigAverageOverBed (UCSC userApps binary, linux.x86_64) =="
if [[ -x bigWigAverageOverBed ]]; then
    echo "bigWigAverageOverBed already present, skipping."
else
    curl -L --fail -o bigWigAverageOverBed \
        "https://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/bigWigAverageOverBed"
    chmod +x bigWigAverageOverBed
fi
echo "Add this directory to \$PATH, or set BIGWIG_AVERAGE_OVER_BED=$(pwd)/bigWigAverageOverBed"

cat <<'EOF'

== Manual steps required for the remaining inputs ==

1. deCODE pQTL summary statistics
   Download the per-protein summary statistics files for your GPCRs of
   interest from the deCODE pQTL data release (Ferkingstad et al. 2021).
   Access requires accepting deCODE's terms of use; obtain the per-protein
   "BULK URLS" file from their site and download the .txt.gz files for the
   receptors of interest into this directory.

2. GPCRdb endogenous ligand table
   Export the ligand-receptor table from:
       https://gpcrdb.org/ligand/endogenousbrowser/
   and reduce it to the 'Uniprot', 'Ligand' and 'Type' columns
   (see Ligands_GPCR_Ligands_Gene_Name.tsv for the expected format).

3. MANE hg38 gene coordinates (MANE_hg38.bed)
   Obtain the current MANE annotation from:
       https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/current/
   and convert it to a 4-column BED (chrom, start, end, gene_name) matching
   MANE_hg38.bed's format.

4. 1000 Genomes GRCh38 phased VCFs (only needed for
   gene_files/1000_Genomes_Conservation_Score_check.sh)
   Obtain per-chromosome VCFs named
       ALL.chr<N>.shapeit2_integrated_snvindels_v2a_27022019.GRCh38.phased.vcf.gz
   from the International Genome Sample Resource: https://www.internationalgenome.org/data
   and place them in decode/vcf (or set VCF_DIR).

5. GEC.jar and PLINK2 (only needed for Truly_Final_GPCR_GEC*.sh)
   PLINK2: https://www.cog-genomics.org/plink/2.0/
   GEC: obtain per your lab's established source; place gec.jar in this
   directory or set GEC_JAR to its path.
EOF

echo
echo "Done. Automated downloads placed in: $(pwd)"
