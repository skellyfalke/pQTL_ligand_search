#!/bin/bash
# Runs the full pQTL ligand-search pipeline end to end (Figure 1: Nodes 1-8),
# for both the peptide-ligand branch and the small-molecule ligand branch
# (scripts/small_molecule_gpcrs/).
#
# Setup (once): from the repo directory, run scripts/setup/install_dependencies.sh,
# then from your "decode" working directory, run
# scripts/setup/download_public_inputs.sh.
#
# Run this script FROM your "decode" working directory, i.e.:
#   cd /path/to/decode
#   /path/to/pQTL_ligand_search/run_pipeline.sh
#
# Required input data expected in the working directory before running
# (see scripts/setup/download_public_inputs.sh for the publicly downloadable
# subset):
#   Ligands_GPCR_Ligands_Gene_Name.tsv        - GPCRdb ligand-receptor table
#   MANE_hg38.bed                             - MANE gene coordinates, hg38
#   genes_sorted.bed                          - all-gene coordinates for
#                                                bedtools closest (step 2)
#   *.txt.gz                                  - deCODE pQTL summary stats,
#                                                one per receptor
#   *_variants_summary_stats.bed              - produced by step 2, consumed
#                                                by step 3
#   gene_files/GPCR_Ligand_Genes_MANE_hg38.bed and
#   GPCR_ligand_regions_corrected.tsv         - ligand gene coordinates used
#                                                by step 8 (conservation)
#   small_molecule_gpcrs/GPCR_Ligands_Enzymes_Filtered.tsv
#   small_molecule_gpcrs/*.txt.gz             - as above, for the
#                                                small-molecule branch
#   hg38.phyloP447way.bw and bigWigAverageOverBed on PATH (or via
#   PHYLOP447_BW / BIGWIG_AVERAGE_OVER_BED)   - for step 8
#   PLINK_DIR (PLINK2 .pgen/.psam/.pvar per chromosome) and GEC_JAR
#                                              - for step 4 (GEC); if absent,
#                                                that step is skipped with a
#                                                warning, but downstream
#                                                steps that depend on
#                                                modifiers.tsv will then fail
set -uo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/scripts"
WORK_DIR="$(pwd)"

echo "Pipeline scripts: $SCRIPT_DIR"
echo "Working directory (decode): $WORK_DIR"

require_file() {
    if [[ ! -f "$1" ]]; then
        echo "ERROR: expected input '$1' not found in $(pwd). See run_pipeline.sh header for required inputs." >&2
        exit 1
    fi
}

run_branch() {
    local branch_dir="$1" bed_add_script="$2" process_files_script="$3" \
          gec_script="$4" process_blocks_script="$5" total_fraction_script="$6"

    (
        cd "$branch_dir" || exit 1
        echo
        echo "###### Branch: $branch_dir ######"

        echo "-- Node 1: Add genetic coordinates to GPCR-ligand table ($bed_add_script) --"
        bash "$SCRIPT_DIR/$bed_add_script"

        echo "-- Node 2: Create summary stats bed files (summary_stats_create.sh) --"
        require_file "genes_sorted.bed"
        bash "$SCRIPT_DIR/shared/summary_stats_create.sh"

        echo "-- Node 3: Extract ligand entries ($process_files_script) --"
        bash "$SCRIPT_DIR/$process_files_script"

        echo "-- Node 4: Calculate modified p-value ($gec_script) --"
        bash "$SCRIPT_DIR/$gec_script" || echo "WARNING: $gec_script did not complete (PLINK/GEC inputs missing?). modifiers.tsv may be incomplete."

        echo "-- Node 5: Find proportion of significant variants per ligand gene ($process_blocks_script) --"
        require_file "modifiers.tsv"
        bash "$SCRIPT_DIR/$process_blocks_script"

        echo "-- Node 6: Tidy up output file (clean_output_file.sh) --"
        bash "$SCRIPT_DIR/shared/clean_output_file.sh"

        echo "-- Node 7: Calculate statistics (calculate_statistics.sh) --"
        bash "$SCRIPT_DIR/shared/calculate_statistics.sh"

        echo "Branch complete: $(pwd)/new_output_results_with_statistics.tsv"

        if [[ -n "$total_fraction_script" ]]; then
            echo "-- Supplementary: total fraction ($total_fraction_script, not required downstream) --"
            bash "$SCRIPT_DIR/$total_fraction_script" || echo "WARNING: $total_fraction_script failed (non-critical)."
        fi
    )
}

run_branch "." "peptide/updated_GPCRS_BED_ADD.sh" "peptide/updated_process_files.sh" \
    "peptide/Truly_Final_GPCR_GEC_2.sh" "peptide/process_blocks.sh" "peptide/calculate_total_fraction.sh"

run_branch "small_molecule_gpcrs" "small_molecule_gpcrs/GPCRS_BED_ADD.sh" "small_molecule_gpcrs/process_files.sh" \
    "small_molecule_gpcrs/Truly_Final_GPCR_GEC_2.sh" "small_molecule_gpcrs/process_blocks.sh" "small_molecule_gpcrs/calculate_total_fraction.sh"

echo
echo "-- Node 8: Extract ligand gene conservation scores (calculate_phylop_conservation.sh) --"
require_file "gene_files/GPCR_Ligand_Genes_MANE_hg38.bed"
require_file "GPCR_ligand_regions_corrected.tsv"
bash "$SCRIPT_DIR/conservation/calculate_phylop_conservation.sh"

echo
echo "###### Pipeline complete ######"
echo "Peptide branch results:        ./new_output_results_with_statistics.tsv"
echo "Small-molecule branch results: ./small_molecule_gpcrs/new_output_results_with_statistics.tsv"
echo "Conservation scores:           ./gene_files/phylop447_conservation.tsv"
echo "Run scripts/analysis/Graphing_Results.ipynb next to merge these and produce the figures."
