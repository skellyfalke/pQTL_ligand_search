#!/bin/bash
# Computes mean phyloP (447-way vertebrate) conservation per ligand gene body +/- 100kb,
# reproducing the `conservation` dict used in Graphing_Results.ipynb cell 11.
set -euo pipefail

# DECODE_DIR, BIGWIG and TOOL can be overridden via environment variables;
# defaults assume this script is run from the "decode" working directory with
# the phyloP447way bigWig downloaded there (see download_public_inputs.sh) and
# bigWigAverageOverBed available on PATH.
DECODE_DIR="${DECODE_DIR:-.}"
BIGWIG="${PHYLOP447_BW:-./hg38.phyloP447way.bw}"
TOOL="${BIGWIG_AVERAGE_OVER_BED:-bigWigAverageOverBed}"
PAD=100000

PEPTIDE_BED="$DECODE_DIR/gene_files/GPCR_Ligand_Genes_MANE_hg38.bed"
LIPID_AMINE_TSV="$DECODE_DIR/GPCR_ligand_regions_corrected.tsv"
LIPID_AMINE_GENES="GAD1 ALOX5 TPH1"

RAW_BED="$DECODE_DIR/gene_files/ligand_gene_bodies_raw.bed"
COMBINED_BED="$DECODE_DIR/gene_files/ligand_gene_bodies_padded100kb.bed"
OUT_TAB="$DECODE_DIR/gene_files/phylop447_conservation.tab"
OUT_TSV="$DECODE_DIR/gene_files/phylop447_conservation.tsv"

# 1. Peptide ligand genes: MANE gene body, unpadded (already chr/start/end/name).
cp "$PEPTIDE_BED" "$RAW_BED"

# 2. Lipid/amine ligand genes: pull unpadded region from GPCR_ligand_regions_corrected.tsv
#    (column 2 = ligand gene, column 3 = "chr:start-end"), dedup, convert to BED.
for gene in $LIPID_AMINE_GENES; do
    awk -F'\t' -v g="$gene" '$2 == g {print $3}' "$LIPID_AMINE_TSV" | head -1 |
        awk -F'[:-]' -v g="$gene" 'BEGIN{OFS="\t"} {print "chr"$1, $2, $3, g}' >> "$RAW_BED"
done

# 3. Pad each region by +/- 100kb, clamping start at 0.
awk -v pad="$PAD" 'BEGIN{OFS="\t"} {
    start = $2 - pad; if (start < 0) start = 0
    print $1, start, $3 + pad, $4
}' "$RAW_BED" > "$COMBINED_BED"

# 4. Run bigWigAverageOverBed once over all padded regions.
"$TOOL" "$BIGWIG" "$COMBINED_BED" "$OUT_TAB"

# 5. Extract mean0 (column 5) per gene into a clean TSV, using mean (column 6,
#    covered bases only) for genes whose padded window has an alignment gap
#    (e.g. TPH1: only 142485/228714 bases covered) so the score isn't pulled
#    toward zero by uncovered bases.
USE_COVERED_MEAN_ONLY="TPH1"
echo -e "Gene\tmean_phylop447" > "$OUT_TSV"
awk -v use_mean="$USE_COVERED_MEAN_ONLY" 'BEGIN{OFS="\t"; n=split(use_mean, a, " "); for (i=1;i<=n;i++) use[a[i]]=1}
     {print $1, (($1 in use) ? $6 : $5)}' "$OUT_TAB" >> "$OUT_TSV"

echo "Wrote $OUT_TSV"
