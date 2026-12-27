#!/usr/bin/env python3
"""Supplementary volcano plots S1-S21.

Same visual language as scripts/analysis/visualise_variant_scatters_2.py:
points coloured by ImpMAF on viridis, ligand-window variants outlined in
lightcoral, receptor cis-window variants outlined in steelblue, grey dashed
genome-wide line and a lightcoral dashed ligand GEC threshold.

What changed from the original run: the ligand point set now comes from the
corrected +/-100 kb window (not nearest-gene annotation), the SSR1 pairs are
gone, and GPR107 is paired with SST rather than GHRH.
"""
import json, os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

# Run from the decode working directory (or set WORK_DIR), as the rest of
# the pipeline is; the repo may live anywhere.
BASE = os.environ.get('WORK_DIR', os.getcwd())
PTS  = os.path.join(BASE, 'volcano')
OUT  = os.path.join(BASE, 'figures/supplementary')
os.makedirs(OUT, exist_ok=True)
GW, CIS_KB, STAMP = 5e-8, 100, '27_12_26'
COLS = ['Beta', 'mlogP', 'ImpMAF']

def load(p):
    if not os.path.exists(p) or os.path.getsize(p) == 0:
        return pd.DataFrame(columns=COLS)
    return pd.read_csv(p, sep='\t', header=None, names=COLS)

man = json.load(open(os.path.join(BASE, 'volcano/volcano_manifest.json')))
cache = {}
for e in man:
    rec, lig, tok = e['receptor'], e['ligand'], e['receptor']
    if rec not in cache:
        cache[rec] = (load(f'{PTS}/{rec}__bg.tsv'), load(f'{PTS}/{rec}__cis.tsv'))
    bg, cis = cache[rec]
    fg = load(f'{PTS}/{rec}__{lig}__fg.tsv')

    fig, ax = plt.subplots(figsize=(7, 6), dpi=120)
    ax.scatter(bg['Beta'], bg['mlogP'], c=bg['ImpMAF'], cmap='viridis', s=10,
               alpha=0.25, edgecolor='grey', linewidths=0.2, vmin=0.0, vmax=1.0,
               marker='o', rasterized=True)
    ax.scatter(cis['Beta'], cis['mlogP'], c=cis['ImpMAF'], cmap='viridis', s=15,
               alpha=0.95, vmin=0.0, vmax=1.0, edgecolor='steelblue',
               linewidths=0.7, marker='o', zorder=3)
    sc = ax.scatter(fg['Beta'], fg['mlogP'], c=fg['ImpMAF'], cmap='viridis', s=15,
                    alpha=0.95, vmin=0.0, vmax=1.0, edgecolor='lightcoral',
                    linewidths=0.7, marker='o', zorder=4)
    if fg.empty:   # keep the colorbar even if a window is empty
        sc = ax.scatter([], [], c=[], cmap='viridis', vmin=0.0, vmax=1.0)
    cb = plt.colorbar(sc, ax=ax, pad=0.01)
    cb.set_label('Imputed Minor Allele Frequency (ImpMAF)', fontsize=10)

    ax.set_xlabel('Beta', fontsize=12)
    ax.set_ylabel('-log10(p)', fontsize=12)
    ax.set_title(f"deCode pQTL data: Variation affecting {tok}", fontsize=14, pad=10)
    ax.axhline(-np.log10(GW), color='grey', ls='--', lw=0.8, label='Genome-wide threshold')
    ax.axhline(-np.log10(e['thr']), color='lightcoral', ls='--', lw=0.8,
               label=f'{lig} threshold')

    handles, labels = ax.get_legend_handles_labels()
    for colour, text in ((('lightcoral'), f'Ligand: {lig} (\u00b1{CIS_KB}kb)'),
                         (('steelblue'),  f'Receptor: {tok} (\u00b1{CIS_KB}kb)')):
        handles.append(Line2D([0], [0], marker='o', linestyle='None', markersize=7,
                              markerfacecolor='none', markeredgecolor=colour,
                              markeredgewidth=1.2, label=text))
        labels.append(text)
    ax.legend(handles=handles, labels=labels, frameon=False, loc='upper right', fontsize=9)
    plt.tight_layout()

    name = f"Figure_{e['sfig']}_{tok}_{lig}_volcano_{STAMP}.png"
    fig.savefig(os.path.join(OUT, name), dpi=300, bbox_inches='tight')
    plt.close(fig)
    print(f"  {e['sfig']:4} {tok:7} {lig:6} ligand-window pts={len(fg):6,}  cis={len(cis):6,}  bg(2%)={len(bg):8,}  -> {name}")
print(f"\n{len(man)} supplementary figures written to {OUT}")
