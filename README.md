# pQTL Ligand Search

Scripts for screening pQTL summary statistics (deCODE, Ferkingstad et al. 2021)
for variants near a receptor's endogenous ligand gene that are significantly
associated with the receptor's plasma protein level, across a panel of human
GPCR-ligand pairs. Includes a downstream analysis testing whether the
proportion of significant variants for a ligand is associated with the
ligand gene's evolutionary conservation (phyloP, 447-way vertebrate).

> **See [CHANGELOG.md](CHANGELOG.md).** The 2026-12-27 revision removes two
> pairs whose receptor was the wrong protein entirely (GPCRdb `SSR1` is
> somatostatin receptor 1; the matched deCODE aptamer measures the unrelated
> gene `SSR1`, translocon-associated protein alpha) and corrects seven wrong
> peptide-to-gene assignments in `reference/`, one of which adds a 22nd pair
> (UR2R-UTS2B). The result is now **0 of 22 pairs**. The 2026-12-26 revision fixes how the
> tested variant set is built: variants are now selected by genomic window
> rather than by nearest-gene annotation, and both the tested set and the
> genome-wide background are restricted to the same minor-allele-frequency
> range GEC is run over. This changes the headline result from 4/23 pairs
> (17.4%) to 1/23 (4.3%). Results produced by earlier versions should not be
> cited.

This repository contains **code only**. No genomic data, summary statistics,
or genotype files are included — see [Setup](#setup) for how to obtain the
required inputs.

## Pipeline

Each script consumes the output of the previous one. The pipeline runs twice
in parallel — once for peptide ligands and once for small-molecule/amine
ligands (`scripts/small_molecule_gpcrs/`) — converging with the conservation
branch (Node 8) at the final merge/correlation step.

```mermaid
flowchart TD
    Start(["Start"])
    N1["Add Genetic Coordinates To GPCR-Ligand Table - GPCRS_ADD_BED.sh"]
    N2["Create Summary Stats Bed Files (From Decode Files) - summary_stats_create.sh"]
    N3["Extract Ligand Entries - process_files.sh"]
    N4["Calculate Modified P-Value - Truly_Final_GPCR_GEC_2.sh"]
    N5["Find Proportion Of Significant Variants Per Ligand Gene - process_blocks.sh"]
    N6["Tidy Up Output File - clean_output_file.sh"]
    N7["Calculate Statistics - calculate_statistics.sh"]
    N8["Extract Ligand Gene Conservation Scores - calculate_phylop_conservation.sh"]
    N9["Merge Statistics and Conservation Scores; Correlation Analysis - Graphing_Results.ipynb"]
    End(["End"])

    Start --> N1
    N1 --> N2
    N2 --> N3
    N3 --> N4
    N4 --> N5
    N5 --> N6
    N6 --> N7
    N1 --> N8
    N7 --> N9
    N8 --> N9
    N9 --> End

    classDef default fill:#DED9F7,stroke:#8B7FD1,color:#222222;
    classDef merge fill:#F5E9D9,stroke:#D1A85B,color:#222222;
    class N9 merge;
```

`run_pipeline.sh` runs Nodes 1-8 for both branches in sequence. Node 9 (merge
and correlation analysis) is the `scripts/analysis/Graphing_Results.ipynb`
notebook, run separately.

### Key parameter

`MAF_CUT` (default `0.05`) is shared by Node 3 (variant selection), Node 4
(GEC's `--maf`), Node 5 (the ligand fraction) and Node 7 (the genome-wide
background). These must agree: GEC's effective number of independent tests is
computed over common variants, so applying it to a set containing rare variants
understates the testing burden. Override it for the whole run with
`MAF_CUT=0.01 ./run_pipeline.sh`.

### Node 3 output layout

| Columns | Contents |
|---|---|
| 1-13 | deCODE summary statistics + `nearest_gene(s)` |
| 14 | **LIGAND** - the gene whose window this file covers |
| 15-17 | window chromosome, start, stop |

Column 14 matters: since selection is by coordinate, the nearest gene in column
13 is usually *not* the ligand. Nodes 4 and 5 both key on column 14.

## Requirements

| Software | Version used |
|---|---|
| Python | 3.11.8 |
| bash | 5.1.16 |
| bedtools | 2.30.0 |
| bcftools | 1.13 |
| bigWigAverageOverBed (UCSC) | v2 |
| Java (for GEC) | OpenJDK 17 |
| PLINK2 | v2.00a3 |
| pandas | 2.2.1 |
| plotly | 5.19.0 |
| scipy | 1.15.0 |
| kaleido | 0.2.1 |

## Setup

Run these three steps in order:

1. **Install software** (`scripts/setup/install_dependencies.sh`) — installs
   bedtools, bcftools, Java, and the required Python packages via apt/pip;
   prints a manual-install pointer for PLINK2 if it isn't already on `PATH`.

   ```bash
   ./scripts/setup/install_dependencies.sh
   ```

2. **Download public inputs**, run from your `decode` working directory
   (`scripts/setup/download_public_inputs.sh`) — automatically fetches the
   phyloP447way bigWig and the `bigWigAverageOverBed` binary; prints
   manual-step instructions for the inputs that require registration or
   web-UI export (deCODE pQTL summary statistics, the GPCRdb ligand table,
   MANE gene coordinates, GEC.jar).

   ```bash
   cd /path/to/decode
   /path/to/pQTL_ligand_search/scripts/setup/download_public_inputs.sh
   ```

3. **Run the pipeline**, from the same working directory
   (`run_pipeline.sh`) — see the script header for the full list of expected
   input files and environment-variable overrides (`PLINK_DIR`, `GEC_JAR`,
   `PHYLOP447_BW`, `BIGWIG_AVERAGE_OVER_BED`).

   ```bash
   /path/to/pQTL_ligand_search/run_pipeline.sh
   ```

   Then open `scripts/analysis/Graphing_Results.ipynb` to merge both
   branches' results with the conservation scores and produce the figures.

## Directory layout

- `run_pipeline.sh` — the single entry point; orchestrates everything below.
- `scripts/setup/` — dependency installation and public-input download.
- `scripts/shared/` — steps identical between both ligand branches
  (Nodes 2, 6, 7).
- `scripts/peptide/` — peptide-ligand branch (Nodes 1, 3, 4, 5).
- `scripts/small_molecule_gpcrs/` — small-molecule/amine-ligand branch
  equivalents, where their logic differs from the peptide branch.
- `scripts/conservation/` — Node 8 (`calculate_phylop_conservation.sh`).
- `scripts/mutation_annotation/` — a separate extension that annotates
  variant/mutation type and CADD scores on top of the core pipeline's output;
  not part of Nodes 1-9 above.
- `scripts/analysis/` — Node 9 (`Graphing_Results.ipynb`), `power_analysis.py`,
  `render_table2.py`, the supplementary volcano pipeline (`volcano_*.py/.awk/.sh`),
  and the superseded `visualise_variant_scatters_2.py`.
- `reference/` — hand-maintained peptide-to-gene curation tables read by Node 1.

## Notes

- The GEC step (`Truly_Final_GPCR_GEC_2.sh`) requires per-chromosome PLINK2
  genotype files that are not distributed here; if they're unavailable,
  `run_pipeline.sh` warns and continues, but downstream steps that depend on
  `modifiers.tsv` will then fail.
- `calculate_phylop_conservation.sh` treats bases outside phyloP alignment
  coverage as zero (UCSC `bigWigAverageOverBed`'s `mean0`), except for genes
  with a substantial coverage gap in their padded window (currently TPH1,
  ~38% uncovered), where the covered-bases-only mean is used instead.
