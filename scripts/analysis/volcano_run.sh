#!/usr/bin/env bash
# Supplementary volcano plots S1-S21. Run from the decode working directory:
#   python3 <repo>/scripts/analysis/volcano_manifest.py
#   <repo>/scripts/analysis/volcano_run.sh
#   python3 <repo>/scripts/analysis/volcano_plot.py
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
OUT=volcano; mkdir -p "$OUT"
/usr/bin/python3 - <<'PY' > "${TMPDIR:-/tmp}/volcano_jobs.$$"
import json, collections
m=json.load(open('volcano/volcano_manifest.json'))
by=collections.OrderedDict()
for e in m: by.setdefault(e['receptor'], []).append(e)
for rec, es in by.items():
    specs=";".join(f"{e['ligand']}|{e['lig_chrom']}|{e['lig_start']}|{e['lig_stop']}" for e in es)
    c=es[0]
    print("\t".join([rec, es[0]['bed'], specs, f"{c['cis_chrom']}|{c['cis_start']}|{c['cis_stop']}"]))
PY
while IFS=$'\t' read -r rec bed specs cis; do
  echo "  scanning $rec ..."
  mawk -f "$HERE/volcano_extract.awk" \
       -v SPECS="$specs" -v CIS="$cis" -v OUT="$OUT" -v REC="$rec" -v BGFRAC=0.02 "$bed"
done < "${TMPDIR:-/tmp}/volcano_jobs.$$"
echo "done"
