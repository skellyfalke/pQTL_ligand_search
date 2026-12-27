# Changelog

## 2026-12-27 — UKB-PPP adapter, and a cis-pQTL audit that changes what the null can claim

### Node 2 adapter for REGENIE

`scripts/ukbppp/ukbppp_to_bed.sh` converts a UKB-PPP tar to the deCODE BED the
pipeline reads. Two columns are easy to get wrong and would corrupt the result
silently:

- **Position.** Each row carries `GENPOS` and an ID such as
  `22:16692181:G:A:imp:v1`, which disagree by ~1.4 Mb: `GENPOS` is GRCh38, the
  ID keeps the original GRCh37 coordinate. The pipeline's windows are MANE
  hg38, so `GENPOS` is the only correct source. This was confirmed empirically:
  PTH1R's lead cis variant sits at `GENPOS` 46,883,148, inside the hg38 gene
  body, while its ID says 46,924,638, which is outside it.
- **Frequency.** `A1FREQ` is the effect-allele frequency over the full 0-1
  range, so ImpMAF must be folded as `min(A1FREQ, 1-A1FREQ)`. Applying the 0.05
  floor to `A1FREQ` directly would discard every common variant whose effect
  allele is the major one.

`LOG10P` is genuinely -log10(p), verified against the CHISQ column. chrX is
dropped by default (deCODE files have none) and INFO is filtered at 0.3, which
removes ~230 of 15.5 M rows since UKB-PPP ships pre-filtered.

Sample size is **not** what the UKB-PPP headline suggests: the European
discovery N per protein is ~33,000, slightly below deCODE's 35,559. This buys
no power. It is a second platform, not a bigger study.

### Replication

All four deCODE pairs involving PTH1R and GLP1R are null on Olink too, over
comparable numbers of common variants (69-80% of deCODE's in the same windows).

### The cis-pQTL audit (`scripts/analysis/cis_audit.py`, Table 3)

A null trans result means little if the assay cannot detect genetic effects on
the receptor itself. Across the eleven receptors, only **LGR4 (35.43) and LGR5
(8.56)** show a cis-pQTL above genome-wide significance in deCODE. For the
other nine the strongest common cis variant does not exceed 2.9.

PTH1R shows this can be the assay rather than the protein: **1.84 in deCODE
against 58.70 in UKB-PPP**, same protein, comparable N, lead variant inside the
gene body. GLP1R is null in cis on both platforms (2.86, 2.17).

So **11 of the 22 pairs** rest on a receptor assay with a demonstrated
cis-pQTL (LGR4 4, LGR5 4, PTH1R 3). The headline 0/22 is unchanged, but it
applies most securely to those 11. Added to the paper as methods 2.6, two
results paragraphs with Table 3, a discussion paragraph and one abstract
sentence.

## 2026-12-27 (later still) — Node 3 fails on a receptor-identity mismatch

Node 3 matched a receptor by trying each underscore-delimited filename token
until one appeared in `GPCR_Ligands_bed.tsv`, and took the first hit without
checking it named the right protein. That is how SSR1 got through.

deCODE names its files `<seqid>_<version>_<HGNC gene>_<UniProt entry name>`,
and the GPCRdb identifiers in the bed table are UniProt entry names, so a
genuine receptor always matches the **last** token:

| file | matched | last token |
|---|---|---|
| `12963_1_GPR107_GP107_...` | GP107 | GP107 |
| `13530_5_UTS2R_UR2R_...` | UR2R | UR2R |
| `13547_5_HTR7_5HT7R_...` | 5HT7R | 5HT7R |
| `8106_15_SSR1_SSRA_...` | **SSR1** | **SSRA** |

A match at the HGNC position whose last token is not itself a known receptor
means the identifier has collided with another protein's gene symbol. Node 3
now treats that as a fatal error naming both identifiers, and also refuses a
filename that matches two different receptors. `ALLOW_IDENTITY_MISMATCH=1`
downgrades it to a warning.

Verified both ways against the real filenames: all eleven receptors pass, and
the SSR1 file stops the run.

## 2026-12-27 (later) — regenerated at 22 pairs

Fixing the ninth malformed curation row added UR2R-UTS2B, so the whole analysis
was rerun and every artefact regenerated.

- Table 2, Figure 2, Figure 3 and the volcano set S1-S22 rebuilt from
  `results_corrected_22pair/`; the paper's counts, confidence interval and
  supplementary range updated.
- phyloP for the UTS2B window computed the same way as the rest
  (`bigWigAverageOverBed`, 447-way, gene body +/-100 kb) = 0.047492. The method
  was checked by reproducing UTS2's stored -0.179696 exactly.
- **Figure 2 group-band fix.** `num_group1` was hardcoded at 21 while the
  peptide frame held 19 rows, so the blue "Peptides" band ran two bars into the
  lipid/amine group and covered GABBR1-GAD1 and LTB4R-ALOX5. Both band widths
  now come from `len(df1)` and `len(df2)`, which counts bars rather than pairs -
  the frames carry an extra alias row for each receptor that has one
  (`GPR107,GP107`, `UTS2R,UR2R`), so the two counts differ. The same fix is
  applied to the Figure 2 cell of `Graphing_Results.ipynb` (Node 9), which is
  where the figure is actually produced. A second cell further down the
  notebook hardcodes `num_group1 = 19` for a different plot and is left alone,
  but it is fragile in the same way.

Result: **0 of 22**, exact 95% CI 0-15.4%, across 11 receptors. Conservation
remains undefined. P(0/22 | true rate 17.4%) = 0.015.

## 2026-12-27 — wrong proteins and wrong ligand genes; result 1/23 -> 0/21

Three curation faults, all of the same kind: a biological entity matched by
name rather than by a stable identifier.

### 1. SSR1 is not a somatostatin receptor (2 pairs removed)

The GPCRdb identifier `SSR1` denotes **somatostatin receptor 1**, whose HGNC
gene symbol is `SSTR1` (UniProt SSR1_HUMAN, chr14). Node 3 matches receptors by
scanning filename tokens, and the deCODE aptamer 8106-15 is named for the HGNC
gene `SSR1` — **translocon-associated protein subunit alpha** (UniProt
SSRA_HUMAN, chr6), an endoplasmic reticulum protein unrelated to any GPCR.

Both SSR1 pairs therefore measured plasma levels of an ER translocon subunit
against variation near the somatostatin and cortistatin genes. One of them,
SSR1-CORT, was the **only surviving hit** after the 2026-12-26 window/MAF fix.

Neither deCODE nor the Olink Explore 3072 panel assays any somatostatin
receptor, so these pairs cannot be re-tested against the intended protein.
They are excluded.

### 2. Seven wrong gene assignments in the peptide curation tables

`reference/protein_gene_mapping_final_corrected_updated.tsv` and the file Node 1
actually reads, `reference/Ligands_GPCR_Ligands_Gene_Name.tsv`, assigned several
peptides to the wrong precursor gene. Both files also contained contradictory
duplicate rows, so the join in Node 1 emitted the right and the wrong window for
the same pair.

| Peptide | was | now |
|---|---|---|
| Neuronostatin | GHRH | **SST** — a somatostatin-gene product (Samson et al. 2008, J Biol Chem 283:31949) |
| Prosaptide | PRNP | **PSAP** — a prosaposin fragment; PRNP is the prion protein |
| Large Neuromedin N | NMU | **NTS** — NMU is neuromedin U |
| Pacap-27, Pacap-38 | VIP | **ADCYAP1** |
| Phi | ADCYAP1 | **VIP** — the VIP gene encodes PHI/PHM |
| Vip | NTS | **VIP** |
| Urotensin II-Related Peptide | UTS2 | **UTS2B** |

Only the neuronostatin row affected the deCODE panel: GPR107 was scanned over
GHRH's window on chr20 instead of SST's on chr3. Rescanned over the correct
window it yields 0 of 715 common variants, so the headline is unchanged — but
the pair, its genome-wide background and its conservation score all move.

The rest matter for any extension. GPR37's only pair is prosaptide, and VIPR1
has eight pairs built on PACAP/PHI/VIP — both receptors are on the Olink panel.

De-duplicating the two tables collapsed 307 -> 107 and 85 -> 85 rows, and the
regenerated `GPCR_Ligands_bed.tsv` went 257 -> 99 rows. Node 1 reproduces the
corrected table exactly.

### 3. Table 2 listed gene bodies, not the windows GEC used

Every `Region` in the Table 2 source was the MANE gene body, while the caption
said "± 100 Kb" and every threshold in `modifiers.tsv` had in fact been computed
on the padded window. All 21 regions now come from `modifiers.tsv`.

### Results

| | 2026-12-26 | now |
|---|---|---|
| Pairs | 23 | **21** |
| Receptors | 12 | **11** |
| Pairs with >=1 significant variant | 1 (4.3%) | **0 (0%)**, exact 95% CI 0-16.1% |
| Conservation correlation | rho = -0.10 (p = 0.66) | **undefined** — the outcome is constant at zero |

A complete null. If the originally reported 17.4% were the true rate, the chance
of observing 0/21 is 0.018.

### Added

- `scripts/analysis/volcano_{manifest.py,extract.awk,run.sh,plot.py}` —
  supplementary volcano plots S1-S21, rebuilt on the corrected windows.
  Replaces `visualise_variant_scatters_2.py`, which is kept for reference but
  has stale input paths (`DATA_DIR/*.txt.gz` and `DATA_DIR/modifiers.tsv` both
  moved) and reads gzip through pandas; the awk pass is ~10x faster.
- `scripts/analysis/render_table2.py` — regenerates the Table 2 image.
- `reference/` — the two curation tables, now under version control because
  they are hand-maintained and were the source of these errors.

### 4. Nine column-shifted rows in the Node 1 input

Nine rows of `reference/Ligands_GPCR_Ligands_Gene_Name.tsv` had been written by
splitting a multi-word peptide name on whitespace, which shifted the receptor,
peptide and gene fields out of their columns:

    2/intermedin   adrenomedullin   CALCR
    peptide        glucagon-like    1-(7-36)
    n              neuromedin       NTR1
    ii-related     urotensin        peptide

Most were inert, since `n` and `peptide` match no gene. Two were not: both
CALCR rows carried `CALCR` in the *gene* column, so adrenomedullin and
calcitonin were given the receptor's own chr7 coordinates as their ligand
window. CALCR is not assayed in deCODE, so no published result depended on it.

All nine are rebuilt from the receptor and peptide assignments in
`ligand_reference_tables/fixed_GPCR_peptide_ligands_reduced_file.tsv`:

| Receptor | Peptide | Gene |
|---|---|---|
| CALCR | adrenomedullin 2/intermedin | ADM2 |
| CALCR | calcitonin (salmon) | CALCA |
| GLP1R | glucagon-like peptide 1-(7-36) amide | GCG |
| GLP1R | glucagon-like peptide 1-(7-37) | GCG |
| NTR1 | large neuromedin n | NTS |
| NTR1 | large neurotensin | NTS |
| NTR1 | neuromedin n | NTS |
| NTR2 | neuromedin n | NTS |
| UR2R | urotensin ii-related peptide | UTS2B |

`GPCR_Ligands_bed.tsv` goes 99 -> 106 rows. CALCR, NTR1 and NTR2 are not on the
deCODE panel, and the two GLP1R rows both resolve to GCG, which GLP1R already
has. **UR2R is on the panel and did not previously have UTS2B**, so this adds a
22nd testable pair. Its GEC effective number over chr3:191,167,168-191,430,526
is 196.26 (threshold 2.548e-4) and 0 of 1,310 common variants pass, so the
result is unchanged in kind: **0 of 22**, exact 95% CI 0-15.4%. The paper and
figures still state 21 pairs and have not been regenerated.

Note that `calcitonin (salmon)` is a salmon peptide used pharmacologically, not
a human endogenous ligand, and arguably does not belong in a panel of human
ligand-receptor pairs. It is restored as the source table has it; CALCR is not
on the panel either way.

### Still unverified

`Xenin -> NTS` and `Hcg -> CGB` in the peptide mapping. Xenin's precursor was
not resolved; hCG beta is really the CGB3/CGB5/CGB8 cluster, and `CGB` does not
resolve in MANE. Neither is used by any pair in the current panel.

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
