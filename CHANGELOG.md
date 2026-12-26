# Changelog

## 2026-12-26 — window and allele-frequency correction

Two faults were found in how the tested variant set was built. They worked in
the same direction: the significance threshold was applied to a set of variants
different from the one it was derived from. Correcting them changes the
headline result from **4/23 (17.4%)** to **1/23 (4.3%)**.

### 1. The ±100 kb window was computed but never applied (Node 3)

`updated_process_files.sh` (and the small-molecule `process_files.sh`) selected
variants with

```awk
toupper($13) == gene { ... print $0, chr, start_w, stop_w }
```

that is, by **nearest-gene annotation**. The window bounds were appended to each
row as columns but never used as a filter, while Node 4 computed the GEC
effective number over **all SNPs in the ±100 kb window**.

Measured on the deCODE data, **22.3% of tested variants (4,157 of 18,622) lay
outside the window whose LD structure set their threshold** — 57.6% for RSPO3,
32.3% for SST, 22.7% for RSPO2. The single significant variant for LGR5/RSPO2
(chr8:107,746,814) sat 52 kb outside its own GEC region.

Variants are now selected by genomic coordinate within the same window GEC uses.
The ligand moves to **column 14** of Node 3's output (columns 15–17 carry the
window), because once selection is by coordinate the nearest gene in column 13
is usually not the ligand. Nodes 4 and 5 were updated to match.

### 2. No allele-frequency floor on the tested set (Nodes 3, 5, 7)

GEC was run with `--maf 0.05`, so its effective number counts independent tests
among **common** variants. It was then applied to a set in which **89% of
variants had MAF < 5% and 58% had MAF < 1%**. Rare variants are in near-linkage
equilibrium with everything around them, so the correction understated the real
testing burden — by 44× for RSPO3 (threshold 5.2×10⁻⁴ against 0.05/4,193 =
1.2×10⁻⁵).

Four of the five variants driving the old 4/23 result had imputed MAF between
0.019% and 0.027% — roughly 13 to 19 carriers in 35,559 — with |β| of 0.73 to
1.33 SD. None survives correction for the number of variants actually tested.

`MAF_CUT` (default 0.05) is now shared by Node 3, Node 4's `--maf`, Node 5 and
Node 7's genome-wide background, so all four describe the same variant set.

### 3. Smaller fixes

- **Node 5** `extract_receptor` joined every non-numeric filename token, so the
  Receptor column read `LGR4 RSPO3` — receptor *and* ligand. It now drops the
  ligand token and comma-joins the remaining aliases.
- **Node 5** read 15 variable names for 16 columns, misaligning `gene_start` /
  `gene_end` (unused, so harmless, but wrong).
- **Node 5** now also reports `N_tested` and `N_significant`, so a fraction can
  be audited without rerunning.
- **Node 4** deduplicated processed regions with `grep -q`, a substring match:
  `1:1000-2000` matched `11:1000-20000`. Now `grep -qxF`.
- **Node 7** made four separate awk passes over each ~3.6 GB summary-statistics
  file; now one.
- **`scripts/mutation_annotation/`** (a separate extension, not part of Nodes
  1-9) keyed on column 13 and would have silently used the variant's own
  nearest gene as the ligand under the new layout. Now keys on column 14 and
  applies the same `MAF_CUT`.
- Added `scripts/analysis/power_analysis.py`.

### Results after the fix

| | before | after |
|---|---|---|
| Pairs with ≥1 significant variant | 4/23 (17.4%) | **1/23 (4.3%)**, exact 95% CI 0.1–21.9% |
| Pairs exceeding their genome-wide background | ~2/4 | **0/23** |
| Spearman ρ, conservation | 0.17 (p = 0.45) | −0.10 (p = 0.66) |
| Pearson r, conservation | −0.03 (p = 0.90) | −0.05 (p = 0.80) |

Sensitivity analysis — all variants in the window regardless of MAF, corrected
by the number actually tested rather than the GEC effective number — returns
**0/23**.

The surviving hit is SSR1/SSRA–CORT: chr1:10460542, rs775217510, β = 0.068,
P = 2.17×10⁻⁴, ImpMAF 0.052, threshold 4.95×10⁻⁴. It is a different variant
from the one that passed before the fix (rs116267842, MAF 0.033, now below the
MAF floor).

## 2026-08-13 — earlier fixes

1. `tail -n +2` dropped the first variant of every gene from `*_output_file.tsv`
   (those files have no header).
2. `bc` cannot parse scientific-notation p-values, so those comparisons silently
   evaluated false; replaced with `awk`.
3. The fraction was printed at `scale=2`, rounding real values (~0.0002–0.001)
   to `0`; raised to `scale=5`.
4. `small_molecule_gpcrs/process_files.sh` read the wrong column order from
   `GPCR_Ligands_bed.tsv`, breaking that branch's Node 3.
5. `small_molecule_gpcrs/GPCRS_BED_ADD.sh` pointed at a path the directory
   reorganisation had moved.
