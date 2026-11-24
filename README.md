
# ARF (v3.0)

**A**nalysis of **R**ibosomal RNA **F**ragments — an R package for turning Ribo-seq rRNA fragment data into biological predictions about ribosomal heterogeneity and collision dynamics.

Ribosome profiling (Ribo-seq) produces position-specific rRNA fragment abundances as a by-product of ribosome footprinting. ARF makes these interpretable by overlaying fragment patterns on the 3D structure of the ribosome: it identifies which ribosomal proteins show altered contact-site coverage between conditions (**ribosomal heterogeneity**) and whether ribosome collision rates are changing (**collision abundance**). Enrichment is scored with RPSEA (GSEA over RP-rRNA proximity sets) and z-scored against 99 circularly-shifted random controls to remove positional rRNA fragmentation bias. An optional ssRPSEA layer (ssGSEA + limma) adds per-sample RP activity weighting.

ARF ships with prebuilt structural data for human, mouse, and yeast and works out of the box for these organisms with a single function call. For any other species, the v3.0 collision interface pipeline (`ARF_build_collision_sets()`) takes any disome PDB structure and builds all necessary gene sets automatically. This extends beyond standard elongating ribosomes: any two-copy high-resolution complex — factor-bound, hibernating, or stalled — can be used, making ARF applicable to a wide range of structural and biological contexts.

The analysis is always expressed in the coordinate system of the rRNA FASTA you provide. That FASTA should be the same one used to align your Ribo-seq reads (Bowtie/STAR), so that bedGraph chromosome names match the gene set identifiers ARF builds internally.

Two prediction methods are included:

- **dripARF** — **D**ifferential **R**ibosomal protein **I**ncorporation **P**rediction: identifies RPs with altered contact-site coverage between conditions, nominating candidates driving ribosomal heterogeneity.
- **dricARF** — **D**ifferential **RI**bosome **C**ollision prediction: extends dripARF with collision interface sets (Rib.Col., Col.Int.) to simultaneously predict changes in ribosome collision abundance and RP heterogeneity.

## Further reading

For detailed worked examples including non-model organisms, see:

**[docs/ARF_use_cases.md](docs/ARF_use_cases.md)**

For the collision interface pipeline (SASA, Rib.Col., Col.Int. set building), see:

**[docs/ARF_collision_sets.md](docs/ARF_collision_sets.md)**

For validation and benchmarking notebooks:

- **[docs/ARF_collision_set_validation.md](docs/ARF_collision_set_validation.md)** — Rib.Col. and Col.Int. pipeline validation against ARF reference presets (7QVP, 6I7O, 6T83, 6SV4)
- **[docs/ARF_mouse_structure_comparison.md](docs/ARF_mouse_structure_comparison.md)** — dripARF robustness across 13 mouse monosome structures
- **[docs/yeast_dricARF_benchmark.md](docs/yeast_dricARF_benchmark.md)** — dricARF benchmark across four yeast disome/trisome structures

---

## Installation

In an R (>= 4.1) environment:

```R
install.packages("devtools")
devtools::install_github("fallerlab/ARF@main")
```

### Required R libraries

Please make sure the following packages are installed:

- DESeq2 (>= 1.30.1)
- SummarizedExperiment
- matrixStats
- clusterProfiler
- fgsea
- ComplexHeatmap
- grid
- ggplot2
- ggrepel
- scales
- reshape2
- bio3d
- Biostrings
- msa
- cowplot
- dplyr
- magrittr
- readr
- RColorBrewer
- circlize
- wesanderson
- GSVA
- limma
- tidyr
- reticulate

### Python dependency (collision pipeline only)

The collision interface functions (`ARF_build_collision_sets` and related) require Python >= 3.10 with `gemmi` and `freesasa`. Run once after installation:

```R
ARF::configure_sasa_python()
```

See **[docs/ARF_collision_sets.md](docs/ARF_collision_sets.md)** for full setup options (existing conda/mamba environments, direct Python path, etc.).

### Installing all dependencies

```R
install.packages('renv', dependencies = TRUE)

## Initiate renv to manage the R environment
renv::init()

## Install CRAN packages
install.packages(
  c('remotes', 'curl', 'ggrepel', 'reshape2', 'scales',
    'dplyr', 'magrittr', 'readr', 'RColorBrewer',
    'circlize', 'wesanderson', 'bio3d', 'cowplot', 'tidyr'),
  dependencies = TRUE)

## Install Bioconductor packages
remotes::install_bioc(
  c('DESeq2', 'SummarizedExperiment', 'matrixStats',
    'clusterProfiler', 'fgsea', 'ComplexHeatmap',
    'msa', 'Biostrings', 'GSVA', 'limma'),
  dependencies = TRUE)

renv::install("fallerlab/ARF@main")
```

---

## Quick start

### Step 1 — Align Ribo-seq reads to rRNA sequences

Trim adapters from your Ribo-seq reads, then align them to the rRNA FASTA files provided in the `rRNAs/` folder:

| Organism | rRNA FASTA file |
|---|---|
| Human (*H. sapiens*) | `rRNAs/4V6X_human_rRNAs.fa` |
| Mouse (*M. musculus*) | `rRNAs/mouse_rRNAs.fa` |
| Yeast (*S. cerevisiae*) | `rRNAs/6T7I_yeast_rRNAs.fa` |

Example alignment with bowtie2 (any short-read aligner works):

```bash
bowtie2 -x rRNAs/mouse_rRNAs -U trimmed_reads.fastq -S output.sam
```

> **Note:** You must align to the rRNA FASTA files provided here — the rRNA position coordinates used in ARF are tied to these specific sequences.

### Step 2 — Convert BAM to bedGraph (recommended)

Pre-processing alignments to bedGraph format is optional but significantly speeds up ARF:

```bash
bedtools genomecov -bg -ibam output.bam > output.bedGraph
```

ARF accepts both `.bam` and `.bedGraph` files as input.

### Step 3 — Prepare a samples file

Create a tab-separated TSV file describing your samples. The minimum required columns are:

| sampleName | bedGraphFile | group |
|---|---|---|
| ctrl_rep1 | path/to/ctrl_rep1.bedGraph | CTRL |
| ctrl_rep2 | path/to/ctrl_rep2.bedGraph | CTRL |
| treat_rep1 | path/to/treat_rep1.bedGraph | TREAT |
| treat_rep2 | path/to/treat_rep2.bedGraph | TREAT |

See `test_data/` for example samples files.

### Step 4 — Run dripARF or dricARF

```R
# Ribosome heterogeneity predictions (dripARF)
dripARF_results <- ARF::dripARF(
  samplesFile = "samples.tsv",
  rRNAs_fasta = "rRNAs/mouse_rRNAs.fa",
  organism    = "mm",
  QCplot      = TRUE,
  targetDir   = "dripARF_results/"
)

# Ribosome collision + heterogeneity predictions (dricARF)
dricARF_results <- ARF::dricARF(
  samplesFile = "samples.tsv",
  rRNAs_fasta = "rRNAs/6T7I_yeast_rRNAs.fa",
  organism    = "sc",
  QCplot      = TRUE,
  targetDir   = "dricARF_results/"
)
```

Both functions return a data frame of predictions for all pairwise comparisons between groups, and write comparison-specific CSV files plus scatterplot and heatmap PDFs to `targetDir`. Set `ssRPSEAplots = TRUE` to additionally save per-comparison scatter plots of `weighted.RPSEA.NES_randZ` vs `RPSEA.NES_randZ`.

---

## Understanding the output

The results data frame contains one row per (RP, comparison). Key columns:

| Column | Description |
|---|---|
| `comp` | Comparison label, e.g. `"CTRL_vs_TREAT"` |
| `Description` | Ribosomal protein name (e.g. `"eL1"`, `"uS3"`) or collision set name (`"SAS"`, `"Col.Int."`, `"Rib.Col."`) |
| `RPSEA.NES` | Normalised Enrichment Score from GSEA over RP-rRNA proximity sets. Magnitude reflects enrichment strength; sign reflects direction of change |
| `RPSEA.NES_randZ` | Z-score of NES relative to 99 circularly-shifted random control sets. Corrects for positional rRNA fragmentation bias. Values > 1–2 indicate a signal unlikely to arise from positional artefacts |
| `ssRPSEA.weight` | Per-RP, per-comparison weight derived from ssGSEA sample-level activity scores modelled with limma: `(1 − adj.P.Val) / (1 + \|logFC\|)` |
| `weighted.RPSEA.NES_randZ` | `RPSEA.NES_randZ` scaled by `ssRPSEA.weight` — combines positional enrichment with sample-level RP activity |
| `RPSEA.padj` | Benjamini-Hochberg adjusted p-value from RPSEA |
| `ORA.overlap` | Number of significantly differential rRNA positions (|\log_2FC| > 0.5, padj < 0.05) within the RP proximity set |
| `ORA.setSize` | Total number of rRNA positions in the RP proximity set |
| `ORA.padj` | Adjusted p-value from overrepresentation analysis (ORA) |
| `C1.avg.read.c` | Average DESeq2-normalised rRNA fragment count in condition 1 across RP contact positions |
| `C2.avg.read.c` | Average DESeq2-normalised rRNA fragment count in condition 2 across RP contact positions |

A strong hit typically has `RPSEA.padj < 0.05`, `ORA.padj < 0.05`, `|RPSEA.NES| > 1`, and `RPSEA.NES_randZ > 1`. Use `dripARF_simplify_results()` to filter by these thresholds.

---

## Built-in organisms and supported structures

ARF has preset RP-rRNA proximity data for three organisms:

| Code | Species | PDB structure | Collision sets |
|---|---|---|---|
| `"hs"` | *Homo sapiens* (human) | 4V6X | Yes (7QVP-derived) |
| `"mm"` | *Mus musculus* (mouse) | 4V6X liftover | Yes |
| `"sc"` | *Saccharomyces cerevisiae* (yeast) | 6T7I | Yes (6I7O, 6T83, 6SV4) |

For any other organism, structural data can be built from any PDB disome structure — see paths 3 and 4 below (RP proximity sets and collision sets respectively).

---

## Using ARF — four paths

### Path 1 — Preset organism, preset rRNA FASTA

The simplest case. Pass an organism code and the bundled preset FASTA:

```R
dripARF_results <- ARF::dripARF(
  samplesFile = "samples.tsv",
  rRNAs_fasta = "rRNAs/mouse_rRNAs.fa",
  organism    = "mm",
  compare     = "group",
  comparisons = list(c("CTRL", "TREAT")),
  targetDir   = "dripARF_results/"
)
```

### Path 2 — Preset organism, custom rRNA FASTA

If your Ribo-seq reads were aligned to a different rRNA FASTA (e.g. a custom ENSEMBL-derived file with different sequence names), pass it directly. ARF detects the name mismatch and automatically lifts all structural coordinates to your FASTA via ClustalW alignment — no extra steps needed.

```R
dricARF_results <- ARF::dricARF(
  samplesFile = "samples.tsv",
  rRNAs_fasta = "my_custom_rRNAs.fa",
  organism    = "hs",
  compare     = "group",
  comparisons = list(c("CTRL", "TREAT")),
  targetDir   = "dricARF_results/"
)
```

### Path 3 — Any structure, RP proximity sets

To build RP-rRNA proximity sets from a custom PDB structure:

**Step 1 — Compute RP-rRNA distances**

```R
RP_proximity_df <- ARF::ARF_parse_PDB_ribosome(
  species            = "ec",
  PDBid              = "6XZA",
  download_directory = "./my_results/"
)
```

> **Note:** For PDB structures not in the ARF database, chain names must be manually mapped to standard RP nomenclature via the `PDB_chains_2_RP_nomenclature` argument. See [docs/ARF_use_cases.md](docs/ARF_use_cases.md) for a helper function that automates this.

> **Important — nomenclature maps are structure-specific.** Any automatically generated
> conversion table (mapping auth chain IDs to universal RP names) must be treated as a
> starting point, not a final answer. Chain descriptions, auth chain IDs, and RP naming
> conventions differ across PDB entries, organisms, and RCSB release versions. Fusion
> proteins, non-RP binders, and novel chains can receive ambiguous or incorrect
> assignments. Always review and correct the table manually before passing it to
> `ARF_parse_PDB_ribosome`. SASA-based collision sets (Paths 1, 2 and 4) do not require this
> step — the warning applies only to RP proximity sets (Path 3).

**Step 2 — Liftover coordinates to your rRNA FASTA**

```R
LO.RP_proximity_df <- ARF::ARF_convert_Ribo3D_pos(
  source_distance_file = "./Ribosome.3D.6XZA.ARF.minimum_distances.csv",
  source_rRNAs_fasta   = "./my_results/6XZA.rRNAs.fasta",
  target_species       = "ec",
  target_rRNAs_fasta   = "./my_organism/rRNAs.fa",
  rRNA_pairs           = list(c("rRNA_16S", "ec_rRNA_16S"),
                              c("rRNA_23S", "ec_rRNA_23S"),
                              c("rRNA_5S",  "ec_rRNA_5S")),
  type = "distances"
)
```

**Step 3 — Build RP proximity gene sets**

```R
gsea_sets_RP <- ARF::dripARF_get_RP_proximity_sets(
  RP_proximity_df = LO.RP_proximity_df,
  rRNAs_fasta     = "./my_organism/rRNAs.fa"
)
```

**Step 4 — Run dripARF or dricARF**

```R
dricARF_results <- ARF::dricARF(
  samplesFile         = "samples.tsv",
  rRNAs_fasta         = "./my_organism/rRNAs.fa",
  organism            = NULL,
  gsea_sets_RP        = gsea_sets_RP,
  RP_proximity_df     = LO.RP_proximity_df,
  gsea_sets_Collision = collision_sets$gsea_sets_Collision,  # from Path 4
  targetDir           = "./my_results/"
)
```

For complete worked examples including custom PDB nomenclature table generation, see:

**[docs/ARF_use_cases.md](docs/ARF_use_cases.md)**

### Path 4 — Any structure, collision sets (v3.0+)

For any organism with a disome PDB structure, `ARF_build_collision_sets()` downloads the structure, runs SASA, and builds Rib.Col. and Col.Int. gene sets in one call. The sets are expressed in the coordinate system of the rRNA FASTA you provide — the same FASTA used to align your reads. RP proximity sets must be built separately (Path 3).

This is not limited to standard elongating ribosomes: any two-copy high-resolution structure works, including factor-bound, hibernating, or stalled complexes.

```R
# Build collision sets from a disome structure
collision_sets <- ARF::ARF_build_collision_sets(
  PDBid          = "9GFT",
  target_species = "ec",
  target_rRNAs_fasta = "EscherichiaColi.fa",
  output_dir     = "./ecoli_sets/"
)

dricARF_results <- ARF::dricARF(
  samplesFile         = "samples.tsv",
  rRNAs_fasta         = "EscherichiaColi.fa",
  organism            = NULL,
  gsea_sets_Collision = collision_sets$gsea_sets_Collision,
  gsea_sets_RP        = gsea_sets_RP,       # from Path 3
  RP_proximity_df     = RP_proximity_df,    # from Path 3
  targetDir           = "./results/"
)
```

See **[docs/ARF_collision_sets.md](docs/ARF_collision_sets.md)** for the full pipeline including Python setup, step-by-step control, and multi-structure runs.

---

## Function reference

### dripARF pipeline

| Function | Purpose |
|---|---|
| `dripARF()` | Main entry point: runs the full dripARF pipeline end-to-end |
| `read_ARF_samples_file()` | Read the tab-separated samples TSV into a data frame |
| `dripARF_read_rRNA_fragments()` | Read bedGraph/BAM files and build the rRNA position × sample count matrix |
| `dripARF_get_DESEQ_dds()` | Normalise rRNA counts with DESeq2 |
| `dripARF_report_RPset_group_counts()` | Compute group-wise average normalised counts per RP proximity set |
| `dripARF_predict_heterogeneity()` | Core enrichment analysis: RPSEA + ORA per RP per comparison |
| `dripARF_simplify_results()` | Filter results by RPSEA/ORA significance thresholds |
| `dripARF_result_heatmap()` | Heatmap of NES and NES_randZ across RPs and comparisons |
| `dripARF_result_scatterplot()` | Scatterplot of RPSEA NES vs NES_randZ per comparison |
| `dripARF_report_RPspec_pos_results()` | Extract per-position DESeq2 results for RP proximity sets |
| `dripARF_rRNApos_heatmaps()` | Heatmap of position-specific differential rRNA fragment abundances |
| `dripARF_add_replicates()` | Create pseudo-replicates for single-sample groups — violates DESeq2 assumptions; use only as a last resort and interpret results with caution |
| `dripARF_threshold_test()` | Run dripARF across multiple proximity distance thresholds (experimental) |

### dricARF pipeline

dricARF uses the full dripARF stack internally and adds:

| Function | Purpose |
|---|---|
| `dricARF()` | Main entry point: runs the full dricARF pipeline end-to-end |
| `dricARF_liftover_collision_sets()` | Liftover built-in cryo-EM collision structure sets to a target organism |
| `dricARF_result_scatterplot()` | Two-panel scatterplot highlighting collision set predictions |

### Collision interface pipeline (v3.0+)

| Function | Purpose |
|---|---|
| `ARF_build_collision_sets()` | One-call entry point: download, SASA, and build Rib.Col. + Col.Int. sets |
| `configure_sasa_python()` | Set up the Python environment (FreeSASA + Gemmi) for SASA calculations |
| `check_sasa_python()` | Verify the configured Python environment is working |
| `ARF_download_structure_files()` | Download PDB/CIF and rRNA FASTA for a structure |
| `ARF_run_SASA()` | Run residue-level SASA via the Python backend |
| `ARF_parse_structure_fasta()` | Parse a structure FASTA into rRNA sequences and a conversion table |
| `ARF_build_SASA_candidates()` | Select Rib.Col. candidate residues from a SASA TSV via a user-supplied `select_fn` (default: z-score > 1.64) |
| `dricARF_build_SASA_set()` | Liftover SASA candidates to a target species and build GSEA sets |
| `ARF_build_ColInt_set()` | Build Col.Int. sets from cross-ribosome 3D proximity distances |
| `auto_pair_rRNAs()` | Automatically pair source and target rRNAs by global alignment score |

### Structural / utility functions

| Function | Purpose |
|---|---|
| `ARF_check_organism()` | Validate organism code; print available PDB structures if invalid |
| `ARF_parse_PDB_ribosome()` | Compute RP-rRNA minimum Euclidean distances from a PDB/CIF structure |
| `ARF_convert_Ribo3D_pos()` | Liftover 3D distance coordinates to a target organism via rRNA alignment |
| `dripARF_get_RP_proximity_sets()` | Convert proximity matrix to GSEA gene sets with random controls |

---

## Testing the installation

If ARF installed successfully, test it with the datasets provided in `test_data/`. They cover all four usage paths:

**Path 1 — preset organism, preset FASTA**

- **Mouse RP-tagging** (`Rpl10aRps25Rpl22_samples_mouse.tsv`): 12 samples across three FLAG-tagged RPs (uL1/Rpl10a, eL22/Rpl22, eS25/Rps25) and Total ribosome controls. Use with `organism = "mm"` and `dripARF()`.
- **Yeast 3-AT** (`SRP043036_Lareau_Brown_2014.tsv`): 7 samples from Lareau & Brown 2014 (SRP043036), *S. cerevisiae* control vs 10 and 60 min 3-aminotriazole (3-AT) treatment. Use with `organism = "sc"` and `dripARF()` or `dricARF()`.

**Path 1 — preset organism, collision sets (dricARF)**

- **Yeast dricARF benchmark** (`yeast_collision/`): five published yeast Ribo-seq datasets (SRP043036 anisomycin, SRP188933 eS7, SRP278190 Hel2/RQC, SRP285384 hard-stall, SRP347428 mRNAQC) with ready-made samples TSVs. Use with `organism = "sc"` and `dricARF()`. These are the datasets used in `docs/yeast_dricARF_benchmark.Rmd`.

**Path 3 — custom structure, RP proximity sets**

- ***E. coli* pH stress** (`Escherichia_PRJNA906596/riboseq/`): 9 samples across three pH conditions (7.6, 5.8, 4.4) with three replicates each. Use with a custom *E. coli* PDB structure and `dripARF()` to test ribosome heterogeneity analysis in a non-preset organism.
- ***Arabidopsis* 3-AT stress** (`Arabidopsis_PRJNA925168/riboseq/`): Ribo-seq samples across *A. thaliana* genotypes. Use with the four high-resolution *A. thaliana* structures (9H3G, 9H6I, 9HES, 9HMW) and `dripARF()`.

**Paths 3+4 — custom structure, RP proximity + collision sets (v3.0+)**

- ***E. coli* collision factor mutants** (`Escherichia_coli_PRJNA1126309/riboseq/`): 6 samples comparing WT, *hrpA*, and *hrpA smrB* double mutant (2 replicates each). These collision-related factors make this dataset well suited for testing `dricARF()` with custom *E. coli* collision sets built via `ARF_build_collision_sets()` (Path 4) and RP proximity sets from `ARF_parse_PDB_ribosome()` (Path 3).

---

## Citations

If you use ARF in your research, please cite the relevant publication(s) below:

Ferhat Alkan, Oscar G Wilkins, Santiago Hernández-Pérez, Sofia Ramalho, Joana Silva, Jernej Ule, William J Faller; Identifying ribosome heterogeneity using ribosome profiling, *Nucleic Acids Research*, Volume 50, Issue 16, 9 September 2022, Page e95; gkac484, [https://doi.org/10.1093/nar/gkac484](https://doi.org/10.1093/nar/gkac484)

Edwin Sakyi Kyei-Baffour, Jitske Bak, Joana Silva, William J Faller, Ferhat Alkan; Detecting ribosome collisions with differential rRNA fragment analysis in ribosome profiling data, *NAR Genomics and Bioinformatics*, Volume 7, Issue 2, June 2025; lqaf045, [https://doi.org/10.1093/nargab/lqaf045](https://doi.org/10.1093/nargab/lqaf045)

Edwin Sakyi Kyei-Baffour, William J Faller, Ferhat Alkan; Multi-species support for ribosome collision and heterogeneity predictions with ARF, 2026, (Under Review).

Edwin S Kyei-Baffour, William J Faller, Ferhat Alkan; Ribo-seq rRNA reads reveal co-predicted signatures of ribosome heterogeneity and collisions, *Briefings in Bioinformatics*, Volume 27, Issue 5, September 2026; bbag575, [https://doi.org/10.1093/bib/bbag575](https://doi.org/10.1093/bib/bbag575)

---

## Copyright

Copyright 2026 Ferhat Alkan, Edwin Sakyi Kyei-Baffour, William J Faller.

Released under the [GPL-3 License](LICENSE).

---

## Contact

For questions, bug reports, and feature requests, please use the [GitHub Issues tab](../../issues) or contact: <fallerlab@gmail.com> and/or <feralkan@gmail.com>.
