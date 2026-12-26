#!/bin/bash
# Node 7: genome-wide background for each ligand's threshold.
#
# For every row of Node 6's table, scans the receptor's full deCODE summary
# statistics once and reports, among variants passing the same MAF floor used
# in Node 3 and by GEC in Node 4:
#   Total Fraction                 - fraction of all variants below the threshold
#   Significant Nearest Genes Count- genes with >=1 variant below the threshold
#   Percentage of Significant Genes
#   Average Proportion of Significant Variants per Gene (+ SD, SEM)
#
# The MAF floor matters: without it the background is dominated by rare
# imputed variants whose multiple-testing burden the GEC effective number
# (computed on common variants only) does not describe.
#
# One awk pass per file replaces the four separate passes used previously;
# these files are ~3.6 GB each.
set -uo pipefail

cleaned_output_file="${CLEANED_RESULTS:-results/cleaned_output_results.tsv}"
modifiers_file="${MODIFIERS_FILE:-reference_data/modifiers.tsv}"
summary_stats_dir="${SUMMARY_STATS_DIR:-pqtl_variant_data/}"
output_file="${STATS_RESULTS:-results/new_output_results_with_statistics.tsv}"
MAF_CUT="${MAF_CUT:-0.05}"

header=$(head -n 1 "$cleaned_output_file")
printf "%s\tTotal Fraction\tSignificant Nearest Genes Count\tPercentage of Significant Genes\tAverage Proportion of Significant Variants per Gene\tStandard Deviation\tStandard Error of Mean\n" "$header" > "$output_file"

find_summary_stats_file() {
    local receptor=$1 r file
    IFS=',' read -ra ADDR <<< "$receptor"
    for r in "${ADDR[@]}"; do
        file=$(find "$summary_stats_dir" -type f -name "*${r}*_summary_stats.bed" | head -1)
        [[ -n "$file" ]] && { echo "$file"; return; }
    done
    echo ""
}

tail -n +2 "$cleaned_output_file" | while IFS=$'\t' read -r receptor gene fraction n_tested n_sig; do
    thr=$(awk -F'\t' -v g="$gene" 'toupper($1)==toupper(g){print $4; exit}' "$modifiers_file")
    sfile=$(find_summary_stats_file "$receptor")

    if [[ -n "$sfile" && -n "$thr" ]]; then
        read -r tot_frac sig_genes pct_genes mean sd sem < <(
          awk -F'\t' -v thr="$thr" -v mafcut="$MAF_CUT" '
            NR==1 { next }
            $12+0 < mafcut { next }
            {
              g=$13; tot[g]++; nv++
              if ($8+0 < thr) { sig[g]++; ns++ }
            }
            END {
              ng=0; sum=0; sum2=0; sg=0
              for (g in tot) {
                ng++
                p = ((g in sig) ? sig[g] : 0) / tot[g]
                sum += p; sum2 += p*p
                if (g in sig) sg++
              }
              mean = (ng>0) ? sum/ng : 0
              if (ng>1) { v=(sum2-ng*mean*mean)/(ng-1); if(v<0) v=0; sd=sqrt(v); sem=sd/sqrt(ng) }
              else { sd=0; sem=0 }
              printf "%.6f %d %.5f %.10g %.10g %.10g\n",
                     (nv>0 ? ns/nv : 0), sg, (ng>0 ? 100*sg/ng : 0), mean, sd, sem
            }' "$sfile")
    else
        tot_frac=NA; sig_genes=NA; pct_genes=NA; mean=NA; sd=NA; sem=NA
        echo "  no summary stats or threshold for $receptor / $gene" >&2
    fi

    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
      "$receptor" "$gene" "$fraction" "$n_tested" "$n_sig" \
      "$tot_frac" "$sig_genes" "$pct_genes" "$mean" "$sd" "$sem" >> "$output_file"
done

echo "Node 7 complete. Output: $output_file"
