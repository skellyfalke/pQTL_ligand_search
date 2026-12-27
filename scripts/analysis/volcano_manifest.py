#!/usr/bin/env python3
"""Build the 22-pair manifest for the supplementary volcano plots, in the
same order as Table 2, so the figures number S1..S22 to match the text."""
import csv, json, os, glob

# Run from the decode working directory (or set WORK_DIR), as the rest of
# the pipeline is; the repo may live anywhere.
BASE = os.environ.get('WORK_DIR', os.getcwd())
RECEPTOR_COORDS = {   # receptor MANE gene body; SSR1 dropped (not a GPCR)
    'GPR107': ('chr9', 130053906, 130140164), 'GLP1R': ('chr6', 39048781, 39091303),
    'PTH1R': ('chr3', 46877721, 46903799),    'UTS2R': ('chr17', 82371765, 82377458),
    'RXFP1': ('chr4', 158521882, 158653372),  'LGR5': ('chr12', 71439798, 71586310),
    'LGR4': ('chr11', 27365961, 27472790),    'GABBR1': ('chr6', 29602238, 29633183),
    'LTB4R': ('chr14', 24311502, 24318036),   'HTR7': ('chr10', 90740823, 90858039),
    'HTR6': ('chr1', 19664875, 19680966),
}
# Table 2 receptor label -> the receptor token used in the data filenames
TOKEN = {'GP107':'GPR107','GLP1R':'GLP1R','PTH1R':'PTH1R','UR2R':'UTS2R','RXFP1':'RXFP1',
         'LGR5':'LGR5','LGR4':'LGR4','GABBR1,GABR1':'GABBR1','LTB4R,LT4R1':'LTB4R',
         'HTR7,5HT7R':'HTR7','HTR6,5HT6R':'HTR6'}

mod = {}
for f in ('reference_data/modifiers.tsv', 'small_molecule_gpcrs/modifiers.tsv'):
    for r in csv.reader(open(os.path.join(BASE, f)), delimiter='\t'):
        if len(r) >= 4 and r[0].strip().upper() not in ('UNIPROT', ''):
            mod[r[0].strip().upper()] = (r[1].strip(), float(r[3]))

def bedfile(tok):
    for d in ('pqtl_variant_data', 'small_molecule_gpcrs'):
        hits = glob.glob(os.path.join(BASE, d, f'*_{tok}_*_variants_summary_stats.bed'))
        if hits: return os.path.relpath(hits[0], BASE)
    raise SystemExit(f'no bed for {tok}')

out = []
for i, row in enumerate(list(csv.reader(open(os.path.join(BASE,
        'figures/GPCR_ligand_regions_corrected.tsv')), delimiter='\t'))[1:], start=1):
    rec_label, lig = row[0], row[1]
    tok = TOKEN[rec_label]
    region, thr = mod[lig.upper()]
    c, se = region.split(':'); s, e = se.split('-')
    rc, rs, re_ = RECEPTOR_COORDS[tok]
    out.append(dict(sfig=f'S{i}', receptor_label=rec_label, receptor=tok, ligand=lig,
                    bed=bedfile(tok), lig_chrom='chr'+c.lstrip('chr'),
                    lig_start=int(s), lig_stop=int(e), thr=thr,
                    cis_chrom=rc, cis_start=rs-100000, cis_stop=re_+100000))
os.makedirs(os.path.join(BASE,'volcano'), exist_ok=True)
json.dump(out, open(os.path.join(BASE,'volcano/volcano_manifest.json'),'w'), indent=1)
print(f'{len(out)} pairs')
for e in out: print(f"  {e['sfig']:4} {e['receptor_label']:14} {e['ligand']:6} {e['lig_chrom']}:{e['lig_start']}-{e['lig_stop']}  thr={e['thr']:.3e}")
