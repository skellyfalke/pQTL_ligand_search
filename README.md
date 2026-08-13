# pQTL Ligand Search

Scripts for screening pQTL summary statistics (deCODE, Ferkingstad et al. 2021)
for variants near a receptor's endogenous ligand gene that are significantly
associated with the receptor's plasma protein level, across a panel of human
GPCR-ligand pairs. Includes a downstream analysis testing whether the
proportion of significant variants for a ligand is associated with the
ligand gene's evolutionary conservation (phyloP, 447-way vertebrate).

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
    N1["Add Genetic Coordinates To GPCR-Ligand Table<br/><br/>GPCRS_ADD_BED.sh"]
    N2["Create Summary Stats Bed Files (From Decode Files)<br/><br/>summary_stats_create.sh"]
    N3["Extract Ligand Entries<br/><br/>process_files.sh"]
    N4["Calculate Modified P-Value<br/><br/>Truly_Final_GPCR_GEC_2.sh"]
    N5["Find Proportion Of Significant Variants Per Ligand Gene<br/><br/>process_blocks.sh"]
    N6["Tidy Up Output File<br/><br/>clean_output_file.sh"]
    N7["Calculate Statistics<br/><br/>calculate_statistics.sh"]
    N8["Extract Ligand Gene Conservation Scores<br/><br/>calculate_phylop_conservation.sh"]
    N9["Merge Statistics & Conservation Scores;<br/>Correlation Analysis<br/><br/>Graphing_Results.ipynb"]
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
   MANE gene coordinates, 1000 Genomes VCFs, GEC.jar).

   ```bash
   cd /path/to/decode
   /path/to/pQTL_ligand_search/scripts/setup/download_public_inputs.sh
   ```

3. **Run the pipeline**, from the same working directory
   (`run_pipeline.sh`) — see the script header for the full list of expected
   input files and environment-variable overrides (`PLINK_DIR`, `GEC_JAR`,
   `PHYLOP447_BW`, `BIGWIG_AVERAGE_OVER_BED`, `VCF_DIR`).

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
- `scripts/peptide/` — peptide-ligand branch (Nodes 1, 3, 4, 5), plus
  supplementary/exploratory statistics scripts not used in the final output.
- `scripts/small_molecule_gpcrs/` — small-molecule/amine-ligand branch
  equivalents, where their logic differs from the peptide branch.
- `scripts/conservation/` — Node 8 (`calculate_phylop_conservation.sh`) plus
  earlier/alternate conservation-scoring approaches kept for reference.
- `scripts/mutation_annotation/` — a separate extension that annotates
  variant/mutation type and CADD scores on top of the core pipeline's output;
  not part of Nodes 1-9 above.
- `scripts/analysis/` — Node 9 (`Graphing_Results.ipynb`) and a supplementary
  standalone plotting script.

## Notes

- The GEC step (`Truly_Final_GPCR_GEC_2.sh`) requires per-chromosome PLINK2
  genotype files that are not distributed here; if they're unavailable,
  `run_pipeline.sh` warns and continues, but downstream steps that depend on
  `modifiers.tsv` will then fail.
- `calculate_phylop_conservation.sh` treats bases outside phyloP alignment
  coverage as zero (UCSC `bigWigAverageOverBed`'s `mean0`), except for genes
  with a substantial coverage gap in their padded window (currently TPH1,
  ~38% uncovered), where the covered-bases-only mean is used instead.
