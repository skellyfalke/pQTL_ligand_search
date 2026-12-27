#!/usr/bin/env bash
#
# Node 2 adapter: UKB-PPP (REGENIE) -> the deCODE summary-stats BED the rest of
# the pipeline reads.
#
# Usage:
#   ukbppp_to_bed.sh <file.tar> <GPCRDB_NAME> [outdir] 
#
#   <GPCRDB_NAME> is the receptor identifier used in GPCR_Ligands_bed.tsv
#   (a UniProt entry name: PTH1R, GLP1R, PACR, PAR1, ...). It becomes the LAST
#   token of the output filename, which is what Node 3's identity assertion
#   checks, so getting it wrong makes the run fail rather than mislabel data.
#
# Environment:
#   INFO_CUT   imputation-quality floor (default 0.3, the UKB-PPP convention;
#              set to 0 to keep everything). deCODE had no equivalent column.
#   KEEP_X     1 to keep chrX (default 0: dropped, as deCODE files have no X).
#
# Two things here are easy to get wrong and silently corrupt the result:
#
#   1. POSITION. Each row carries GENPOS and an ID like
#      "22:16692181:G:A:imp:v1". They disagree by ~1.4 Mb: GENPOS is GRCh38,
#      the ID keeps the original GRCh37 coordinate. The pipeline's windows come
#      from MANE hg38, so GENPOS is the only correct source. Parsing the ID -
#      the obvious move, since it looks canonical - shifts every window.
#
#   2. FREQUENCY. A1FREQ is the EFFECT-allele frequency over the full 0-1
#      range, not a minor-allele frequency. ImpMAF must be folded as
#      min(A1FREQ, 1-A1FREQ); applying a 0.05 floor to A1FREQ directly would
#      discard every common variant whose effect allele is the major one.
#
# LOG10P is genuinely -log10(p) (verified against the CHISQ column), so it maps
# straight to minus_log10_pval and Pval is 10^-LOG10P. There is no nearest-gene
# column; since the window fix nothing selects on it, so it is filled with NA.
#
set -euo pipefail

TAR="${1:?usage: ukbppp_to_bed.sh <file.tar> <GPCRDB_NAME> [outdir]}"
GPCRDB="${2:?missing GPCRDB_NAME (the receptor id used in GPCR_Ligands_bed.tsv)}"
OUTDIR="${3:-.}"
INFO_CUT="${INFO_CUT:-0.3}"
KEEP_X="${KEEP_X:-0}"

[[ -f "$TAR" ]] || { echo "no such file: $TAR" >&2; exit 1; }
mkdir -p "$OUTDIR"

base=$(basename "$TAR" .tar)                 # GENE_UniProt_OIDxxxxx_v1_Panel
gene=$(cut -d_ -f1 <<< "$base")
oid=$(grep -o 'OID[0-9]\+' <<< "$base" || echo OID0)
out="$OUTDIR/${oid}_v1_${gene}_${GPCRDB}_variants_summary_stats.bed"
tmp="$out.tmp.$$"

printf 'Chrom\tPos\tName\trsid\teffectAllele\totherAllele\tBeta\tPval\tminus_log10_pval\tSE\tN\tImpMAF\tnearest_gene(s)\n' > "$tmp"

members=$(tar tf "$TAR" | grep '\.gz$')
echo "$gene -> $(basename "$out")"
echo "  INFO >= $INFO_CUT, chrX $([[ $KEEP_X == 1 ]] && echo kept || echo dropped)"

seen_total=0
while read -r m; do
    chrom=$(grep -o 'chr[0-9XY]\+' <<< "$m" | head -1)
    [[ -z "$chrom" ]] && continue
    if [[ "$KEEP_X" != "1" && "$chrom" == "chrX" ]]; then continue; fi
    n=$(tar xOf "$TAR" "$m" | zcat | mawk -v OFS='\t' -v info_cut="$INFO_CUT" '
        NR==1 { next }   # CHROM GENPOS ID ALLELE0 ALLELE1 A1FREQ INFO N TEST BETA SE CHISQ LOG10P EXTRA
        {
          seen++
          if ($7+0 < info_cut) next                     # INFO
          if ($13 == "NA" || $10 == "NA") next
          maf = ($6+0 <= 0.5) ? $6+0 : 1-($6+0)         # fold A1FREQ -> MAF
          lp  = $13+0                                   # already -log10(p)
          p   = (lp > 300) ? 0 : 10^(-lp)
          print "chr" $1, $2, $3, "NA", $5, $4, $10, p, lp, $11, $8, maf, "NA"
        }
        END { print seen+0 > "/dev/stderr" }
      ' 2>>"$tmp.seen" >> "$tmp")
    :
done <<< "$members"

seen_total=$(awk '{s+=$1} END{print s+0}' "$tmp.seen" 2>/dev/null)
kept=$(( $(wc -l < "$tmp") - 1 ))
rm -f "$tmp.seen"

# Node 3 scans by chromosome and position; sort so downstream awk can rely on it.
{ head -1 "$tmp"; tail -n +2 "$tmp" | sort -k1,1V -k2,2n; } > "$out"
rm -f "$tmp"

echo "  $kept variants written of $seen_total read ($(( seen_total - kept )) dropped on INFO/NA)"
echo "  $out"
