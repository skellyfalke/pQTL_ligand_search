#!/usr/bin/env python3
"""Receptor cis-pQTL audit (Table 3).

A null trans-association means little if the assay cannot detect genetic
effects on the receptor itself. For each receptor this records the strongest
common-variant association inside the receptor's own MANE gene body +/-100 kb,
and marks a cis-pQTL as detected where that exceeds genome-wide significance.

Run from the decode working directory (or set WORK_DIR).
Writes figures/receptor_cis_audit.tsv.
"""
import csv, json, os, subprocess, sys

BASE = os.environ.get('WORK_DIR', os.getcwd())
GW   = 7.30103                      # -log10(5e-8)
MAF  = 0.05

# Receptors re-measured on UKB-PPP (Olink), if their adapted BED is present.
UKB = {
    'PTH1R': 'ukbppp_20261226/bed/OID20571_v1_PTH1R_PTH1R_variants_summary_stats.bed',
    'GLP1R': 'ukbppp_20261226/bed/OID30809_v1_GLP1R_GLP1R_variants_summary_stats.bed',
}
LABEL = {'GPR107': 'GP107', 'UTS2R': 'UR2R'}     # Table 2 uses the GPCRdb label

AWK = ('NR>1 && $1==c && $2>=s && $2<=t && $12+0>=maf '
       '{ if ($9+0 > x) x=$9+0 } END { printf "%.2f", x+0 }')

def peak(bed, chrom, start, stop):
    r = subprocess.run(['mawk', '-v', f'c={chrom}', '-v', f's={start}', '-v',
                        f't={stop}', '-v', f'maf={MAF}', AWK, bed],
                       capture_output=True, text=True)
    if r.returncode != 0:
        sys.exit(f'mawk failed on {bed}: {r.stderr.strip()}')
    return float(r.stdout or 0)

man = json.load(open(os.path.join(BASE, 'volcano/volcano_manifest.json')))
seen = {}
for e in man:
    seen.setdefault(e['receptor'], e)

out = [['Receptor', 'Receptor_region', 'deCODE_max_minus_log10_p',
        'UKB_PPP_max_minus_log10_p', 'cis_pQTL_detected']]
for rec, e in seen.items():
    c, s, t = e['cis_chrom'], e['cis_start'], e['cis_stop']
    d = peak(os.path.join(BASE, e['bed']), c, s, t)
    u, uval = 'not assayed', None
    p = os.path.join(BASE, UKB.get(rec, ''))
    if rec in UKB and os.path.exists(p):
        uval = peak(p, c, s, t); u = f'{uval:.2f}'
    detected = 'Yes' if (d > GW or (uval is not None and uval > GW)) else 'No'
    out.append([LABEL.get(rec, rec), f"{c.lstrip('chr')}:{s}-{t}",
                f'{d:.2f}', u, detected])

dest = os.path.join(BASE, 'figures/receptor_cis_audit.tsv')
with open(dest, 'w', newline='') as fh:
    csv.writer(fh, delimiter='\t', lineterminator='\n').writerows(out)

n_yes = sum(1 for r in out[1:] if r[4] == 'Yes')
print(f'{dest}: {len(out)-1} receptors, {n_yes} with a detected cis-pQTL')
for r in out[1:]:
    print(f'  {r[0]:8} deCODE {r[2]:>6}   UKB-PPP {r[3]:>11}   cis-pQTL {r[4]}')
