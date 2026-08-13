#!/usr/bin/env python3
"""
Scatter plot generator for GPCR GWAS files.

Features:
• Handles multiple ligands per GWAS file
• Highlights ligand-specific variants with an outlined marker
• Highlights receptor cis-window variants (receptor MANE gene body +/-100kb)
  with a distinct outlined marker
• Colors all variants by ImpMAF using a colormap
• Adds genome-wide and ligand-specific significance threshold lines
• Optionally subsamples background variants for performance
"""

import glob, os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

# ---------------------------------------------------------------------
# CONFIGURATION
# ---------------------------------------------------------------------
DATA_DIR   = os.path.expanduser('~/zeberg_lab_local/projects/on_time/GPCRs/decode')
OUT_DIR    = os.path.join(DATA_DIR, 'scatter_plots')
os.makedirs(OUT_DIR, exist_ok=True)

CHUNKSIZE          = 1_000_000
BG_SAMPLE_FRACTION = 0.02  # Set to 1.0 to plot all background variants
RANDOM_STATE       = 42
GW_THRESHOLD       = 5e-8
CIS_WINDOW         = 100_000  # +/-100kb around the receptor's MANE gene body,
                              # matching the ligand-window convention used
                              # elsewhere in this study

USECOLS = ['Chrom', 'Pos', 'Beta', 'Pval', 'minus_log10_pval', 'ImpMAF']
DTYPES  = dict(
    Chrom='category', Pos=np.int32,
    Beta=np.float32,  Pval=np.float64,
    minus_log10_pval=np.float32, ImpMAF=np.float32,
)

# Receptor MANE gene body coordinates (chrom, start, end), keyed by the token
# used in the GWAS filename (e.g. "12963_1_GPR107_GP107.txt.gz" -> "GPR107").
RECEPTOR_COORDS = {
    'GPR107':  ('chr9',  130053906, 130140164),
    'GLP1R':   ('chr6',  39048781,  39091303),
    'PTH1R':   ('chr3',  46877721,  46903799),
    'UTS2R':   ('chr17', 82371765,  82377458),
    'RXFP1':   ('chr4',  158521882, 158653372),
    'LGR5':    ('chr12', 71439798,  71586310),
    'LGR4':    ('chr11', 27365961,  27472790),
    'SSR1':    ('chr6',  7281143,   7313199),
    'GABBR1':  ('chr6',  29602238,  29633183),
    'LTB4R':   ('chr14', 24311502,  24318036),
    'HTR7':    ('chr10', 90740823,  90858039),
    'HTR6':    ('chr1',  19664875,  19680966),
}

# ---------------------------------------------------------------------
# Load ligand‑specific modified p‑value thresholds (main + small-molecule sets)
MODIFIER_P = {}
for modifiers_path in [os.path.join(DATA_DIR, 'modifiers.tsv'),
                        os.path.join(DATA_DIR, 'small_molecule_gpcrs', 'modifiers.tsv')]:
    modifiers_df = pd.read_csv(modifiers_path, sep='\t')
    MODIFIER_P.update(dict(zip(modifiers_df['Uniprot'], modifiers_df['modified_p_value'])))

# ---------------------------------------------------------------------
def neglog10(p: pd.Series) -> pd.Series:
    """Safe –log10 transformation that avoids -inf."""
    return -np.log10(np.clip(p, 1e-323, 1))

# ---------------------------------------------------------------------
for gz_path in glob.glob(os.path.join(DATA_DIR, '*.txt.gz')) + \
               glob.glob(os.path.join(DATA_DIR, 'small_molecule_gpcrs', '*.txt.gz')):
    base        = os.path.basename(gz_path)[:-7]  # strip .txt.gz
    tsv_dir     = os.path.dirname(gz_path)
    tsv_pattern = os.path.join(tsv_dir, f'{base}*_output_file.tsv')
    tsv_files   = sorted(glob.glob(tsv_pattern))

    if not tsv_files:
        print(f'Skipping {base}: no *_output_file.tsv files found')
        continue

    receptor_token = base.split('_')[2]
    receptor_coord = RECEPTOR_COORDS.get(receptor_token)
    if receptor_coord is None:
        print(f'  ! No receptor coordinates for {receptor_token}; cis-window will be empty')
        cis_chrom, cis_start, cis_end = None, None, None
    else:
        cis_chrom, gstart, gend = receptor_coord
        cis_start, cis_end = gstart - CIS_WINDOW, gend + CIS_WINDOW

    print(f'\n▶ Processing GWAS file: {os.path.basename(gz_path)} '
          f'({len(tsv_files)} ligand file(s))')

    # Build the set of (chrom, pos) hits for every ligand sharing this receptor file
    ligand_hit_sets = {}
    for tsv_path in tsv_files:
        ligand = os.path.basename(tsv_path)\
                   .split('_output_file.tsv')[0].split('_')[-1]
        hl = pd.read_csv(tsv_path, sep='\t', header=None, usecols=[0, 1],
                         names=['Chrom', 'Pos'],
                         dtype={'Chrom': str, 'Pos': np.int32})
        ligand_hit_sets[ligand] = set(zip(hl['Chrom'], hl['Pos']))

    # Single pass over this (large) receptor file: split each chunk into
    # per-ligand foreground, receptor cis-window, and background variants.
    fg_points  = {ligand: [] for ligand in ligand_hit_sets}
    cis_points = []
    bg_points  = []
    total_rows = 0

    for chunk in pd.read_csv(
            gz_path, sep='\t', compression='gzip',
            usecols=USECOLS, dtype=DTYPES,
            chunksize=CHUNKSIZE, low_memory=False):

        total_rows += len(chunk)

        if 'minus_log10_pval' in chunk.columns and chunk['minus_log10_pval'].notna().any():
            chunk['mlogP'] = chunk['minus_log10_pval']
        else:
            chunk['mlogP'] = neglog10(chunk['Pval'])

        chunk['ImpMAF'] = pd.to_numeric(chunk['ImpMAF'], errors='coerce')
        chunk = chunk.dropna(subset=['Beta', 'mlogP', 'ImpMAF'])

        chrom_str = chunk['Chrom'].astype(str)
        chrom_pos = list(zip(chrom_str, chunk['Pos']))
        chrom_pos_idx = pd.Series(chrom_pos, index=chunk.index)

        is_any_ligand = pd.Series(False, index=chunk.index)
        for ligand, hl_set in ligand_hit_sets.items():
            is_hit = chrom_pos_idx.isin(hl_set)
            fg_points[ligand].append(chunk.loc[is_hit, ['Beta', 'mlogP', 'ImpMAF']])
            is_any_ligand |= is_hit

        if cis_chrom is not None:
            is_cis = (chrom_str == cis_chrom) & \
                     (chunk['Pos'] >= cis_start) & (chunk['Pos'] <= cis_end) & \
                     (~is_any_ligand)
        else:
            is_cis = pd.Series(False, index=chunk.index)
        cis_points.append(chunk.loc[is_cis, ['Beta', 'mlogP', 'ImpMAF']])

        bg_chunk = chunk.loc[~is_any_ligand & ~is_cis, ['Beta', 'mlogP', 'ImpMAF']]
        if BG_SAMPLE_FRACTION < 1.0 and not bg_chunk.empty:
            bg_chunk = bg_chunk.sample(frac=BG_SAMPLE_FRACTION,
                                       random_state=RANDOM_STATE)
        bg_points.append(bg_chunk)

    bg  = pd.concat(bg_points, ignore_index=True)
    cis = pd.concat(cis_points, ignore_index=True)
    print(f'    cis-window variants ({receptor_token} +/-{CIS_WINDOW//1000}kb): {len(cis):,}')

    for ligand, mod_p in ((l, MODIFIER_P.get(l)) for l in ligand_hit_sets):
        fg = pd.concat(fg_points[ligand], ignore_index=True)
        print(f'  ➤ Ligand: {ligand} (modified p={mod_p if mod_p else "n/a"}, '
              f'ligand-window hits: {len(fg):,})')

        # ---------------------- Plotting ----------------------
        fig, ax = plt.subplots(figsize=(7, 6), dpi=120)

        # Plot background variants
        ax.scatter(
            bg['Beta'], bg['mlogP'],
            c=bg['ImpMAF'], cmap='viridis',
            s=10, alpha=0.25,
            edgecolor='grey', linewidths=0.2,
            vmin=0.0, vmax=1.0,
            marker='o', label=None, rasterized=True)

        # Plot receptor cis-window variants (outlined, no legend fill)
        ax.scatter(
            cis['Beta'], cis['mlogP'],
            c=cis['ImpMAF'], cmap='viridis',
            s=15, alpha=0.95,
            vmin=0.0, vmax=1.0,
            edgecolor='steelblue', linewidths=0.7,
            marker='o', label=None, zorder=3)

        # Plot ligand-specific variants (outlined, no legend fill)
        scatter_fg = ax.scatter(
            fg['Beta'], fg['mlogP'],
            c=fg['ImpMAF'], cmap='viridis',
            s=15, alpha=0.95,
            vmin=0.0, vmax=1.0,
            edgecolor='lightcoral', linewidths=0.7,
            marker='o', label=None, zorder=4)

        # Colorbar
        cb = plt.colorbar(scatter_fg, ax=ax, pad=0.01)
        cb.set_label('Imputed Minor Allele Frequency (ImpMAF)', fontsize=10)

        # Axes and thresholds
        ax.set_xlabel('Beta', fontsize=12)
        ax.set_ylabel('-log10(p)', fontsize=12)
        ax.set_title("deCode pQTL data: Variation affecting " + f"{receptor_token}", fontsize=14, pad=10)

        ax.axhline(-np.log10(GW_THRESHOLD), color='grey', ls='--', lw=0.8,
                   label='Genome-wide threshold')
        if mod_p is not None:
            ax.axhline(-np.log10(mod_p), color='lightcoral', ls='--', lw=0.8,
                       label=f'{ligand} threshold')

        # Custom legend handles: hollow (outline-only) markers for the
        # ligand and receptor cis-window categories, so the legend swatch
        # doesn't show a solid fill (fill colour encodes ImpMAF on the plot
        # itself and isn't meaningful as a single legend swatch colour).
        handles, labels = ax.get_legend_handles_labels()
        handles += [
            Line2D([0], [0], marker='o', linestyle='None', markersize=7,
                   markerfacecolor='none', markeredgecolor='lightcoral', markeredgewidth=1.2,
                   label=f'Ligand: {ligand} (±{CIS_WINDOW//1000}kb)'),
            Line2D([0], [0], marker='o', linestyle='None', markersize=7,
                   markerfacecolor='none', markeredgecolor='steelblue', markeredgewidth=1.2,
                   label=f'Receptor: {receptor_token} (±{CIS_WINDOW//1000}kb)'),
        ]
        labels += [f'Ligand: {ligand} (±{CIS_WINDOW//1000}kb)', f'Receptor: {receptor_token} (±{CIS_WINDOW//1000}kb)']
        ax.legend(handles=handles, labels=labels, frameon=False, loc='upper right', fontsize=9)

        plt.tight_layout()

        # Save
        out_png = os.path.join(OUT_DIR, f'{base}_{ligand}_scatter.png')
        fig.savefig(out_png, dpi=300, bbox_inches='tight')
        plt.close(fig)

        print(f'    → saved {out_png}')

    print(f'    (rows processed: {total_rows:,})')

print('\nDone.')
