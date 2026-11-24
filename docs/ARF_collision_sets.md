<div class="container-fluid main-container">

<div class="row">

<div class="col-xs-12 col-sm-4 col-md-3">

<div id="TOC" class="tocify">

</div>

</div>

<div class="toc-content col-xs-12 col-sm-8 col-md-9">

<div id="header">

# ARF Collision Interface Analysis — User Guide

</div>

> **Path 3 of the ARF workflow.** This guide covers Path 3
> (collision-interface gene sets) from the four-path framework described
> in the README. Path 3 sets are designed to be combined with Path 4
> RP-proximity sets and passed together to `dricARF()`. For Path 4
> (RP-proximity sets) and Path 1 (preset organisms), see
> `ARF_use_cases.Rmd`.

> **Package context** — This guide covers the collision-interface
> functions in the **ARF** package. `ARF_build_collision_sets()` is the
> one-call entry point that runs the full pipeline. The individual
> functions `ARF_run_SASA`, `ARF_download_structure_files`,
> `ARF_parse_structure_fasta`, `ARF_build_SASA_candidates`,
> `dricARF_build_SASA_set`, and `ARF_build_ColInt_set` are available for
> step-by-step control. All SASA steps depend on a Python backend
> (FreeSASA + Gemmi).

------------------------------------------------------------------------

<div id="what-is-collision-interface-analysis" class="section level2">

## What is collision interface analysis?

ARF builds gene sets that capture which parts of the rRNA are positioned
at the collision interface of collided ribosomes. Two complementary
approaches are used:

**Rib.Col. sets** are based on **SASA burial**. A large probe radius
(default 10 Å) scans the intact complex. For each rRNA residue the
differential SASA (max − min across the two chains, Å²) is computed. A
user-supplied `select_fn` function then decides which positions are
retained as candidates: by default it z-scores the raw differential SASA
and keeps positions with z \> 1.64 (top ~5%, matching the original
SASA_3D analysis). Each selected position is then extended by ±1 nt in
rRNA coordinate space. This is sensitive to concave pockets and buried
contacts.

**Col.Int. sets** are based on **cross-ribosome 3D proximity**. The
structure is treated as a disome: chains are automatically partitioned
into two ribosome copies via k-means clustering of chain centroids. For
each rRNA nucleotide (N1 atom) in one copy, the minimum distance to all
ribosomal-protein Cα atoms and rRNA N1 atoms of the other copy is
computed. The selection threshold is the 5th percentile of within-copy
rRNA-to-RP distances, so it is calibrated to the same structural scale.
Positions below this threshold are extended by ±1 nt in rRNA coordinate
space. This is a direct measurement of the inter-ribosomal contact
surface. Pass `n_copies = 1L` to fall back to the monosome RP-proximity
method (not recommended for Col.Int.).

Both sets are expressed in GSEA format — a `data.frame` with columns
`ont` (set name) and `gene` (residue identifier such as
`ec_23S_rRNA_145`) — and are designed to be passed to `dricARF()` as
`gsea_sets_Collision`.

------------------------------------------------------------------------

</div>

<div id="setup" class="section level2">

## Setup

<div id="install-the-package" class="section level3">

### 1. Install the package

``` r
# Install from local source or repository
remotes::install_local("path/to/ARF")
```

</div>

<div id="configure-the-python-environment" class="section level3">

### 2. Configure the Python environment

ARF uses a Python backend (FreeSASA + Gemmi) for SASA calculations. Run
`configure_sasa_python()` once to create a dedicated environment with
the needed packages.

**Option A — miniconda** (recommended; no prior Python installation
needed, works on all platforms):

``` r
reticulate::install_miniconda(force = FALSE)   # no-op if already installed
ARF::configure_sasa_python(env_type = "conda")
```

If you already have conda, miniconda, or micromamba installed, point
reticulate to it before calling `configure_sasa_python()`. Micromamba is
a drop-in replacement for the conda CLI and works with
`env_type = "conda"`:

``` r
# conda / miniconda / anaconda
options(reticulate.conda_binary = "/path/to/conda")

# micromamba (works because it accepts the same CLI as conda)
options(reticulate.conda_binary = "/path/to/micromamba")

ARF::configure_sasa_python(env_type = "conda")
```

**Option B — use an existing Python** (e.g. from a
conda/mamba/micromamba environment):

``` r
# Find your Python path:
#   Sys.which("python3")                          # system Python
#   reticulate::py_discover_environment()$python  # reticulate's choice
#   system("micromamba run -n myenv which python3", intern = TRUE)

ARF::configure_sasa_python(
  envname = "sasa-python",
  python  = "/path/to/your/python3"
)
```

Option A installs a self-contained miniconda and creates a conda
environment with `gemmi` and `freesasa`. Option B registers an existing
Python directly if the packages are already present, or creates a
virtualenv from it if not. Either way, the call is a no-op on subsequent
runs unless `force = TRUE` is passed.

To verify the setup:

``` r
ARF::check_sasa_python()
```

------------------------------------------------------------------------

</div>

</div>

<div id="quick-start" class="section level2">

## Quick start

`ARF_build_collision_sets()` runs the entire pipeline — download, SASA,
FASTA parsing, candidate selection, and set building — in one call. All
intermediate files are written to `output_dir`.

<div id="single-structure" class="section level3">

### Single structure

``` r
# Reference rRNA FASTA used for Ribo-seq mapping (shipped with the package)
target_rRNAs_fasta <- system.file("extdata", "EscherichiaColi.fa", package = "ARF")
if (!nzchar(target_rRNAs_fasta))
  target_rRNAs_fasta <- "inst/extdata/EscherichiaColi.fa"   # dev fallback

collision_sets <- ARF::ARF_build_collision_sets(
  PDBid              = "9GFT",
  target_species     = "ec",
  target_rRNAs_fasta = target_rRNAs_fasta,
  output_dir         = outdir,
  algorithm          = "LeeRichards",
  probe_radius       = 10,
  n_threads          = 1L,  # LeeRichards is single-threaded
  n_copies           = 2L   # disome cross-ribosome distances for Col.Int. (default)
)
```

    ## use default substitution matrix
    ## use default substitution matrix
    ## use default substitution matrix
    ## use default substitution matrix
    ## use default substitution matrix
    ## use default substitution matrix

``` r
# The combined set is ready for dricARF()
gsea_sets_Collision <- collision_sets$gsea_sets_Collision
```

All files are saved under `outdir` (here
`testrun/collision_sets/9GFT/`):

| File                     | Contents                                        |
|--------------------------|-------------------------------------------------|
| `9GFT.cif`               | Downloaded structure                            |
| `9GFT.fasta`             | Downloaded PDB FASTA                            |
| `9GFT_sasa.tsv`          | Raw SASA output from Python backend             |
| `9GFT_rRNA.fasta`        | Extracted and prefixed rRNA sequences           |
| `input_sasa.tsv`         | Cleaned SASA table used for candidate selection |
| `9GFT.Ribosome.3D.*.csv` | Intermediate 3D distance files                  |

Inspect the output:

``` r
# Set names present in the output
unique(gsea_sets_Collision$ont)
```

    ##   [1] "Rib.Col."        "Rand1_Rib.Col."  "Rand2_Rib.Col."  "Rand3_Rib.Col." 
    ##   [5] "Rand4_Rib.Col."  "Rand5_Rib.Col."  "Rand6_Rib.Col."  "Rand7_Rib.Col." 
    ##   [9] "Rand8_Rib.Col."  "Rand9_Rib.Col."  "Rand10_Rib.Col." "Rand11_Rib.Col."
    ##  [13] "Rand12_Rib.Col." "Rand13_Rib.Col." "Rand14_Rib.Col." "Rand15_Rib.Col."
    ##  [17] "Rand16_Rib.Col." "Rand17_Rib.Col." "Rand18_Rib.Col." "Rand19_Rib.Col."
    ##  [21] "Rand20_Rib.Col." "Rand21_Rib.Col." "Rand22_Rib.Col." "Rand23_Rib.Col."
    ##  [25] "Rand24_Rib.Col." "Rand25_Rib.Col." "Rand26_Rib.Col." "Rand27_Rib.Col."
    ##  [29] "Rand28_Rib.Col." "Rand29_Rib.Col." "Rand30_Rib.Col." "Rand31_Rib.Col."
    ##  [33] "Rand32_Rib.Col." "Rand33_Rib.Col." "Rand34_Rib.Col." "Rand35_Rib.Col."
    ##  [37] "Rand36_Rib.Col." "Rand37_Rib.Col." "Rand38_Rib.Col." "Rand39_Rib.Col."
    ##  [41] "Rand40_Rib.Col." "Rand41_Rib.Col." "Rand42_Rib.Col." "Rand43_Rib.Col."
    ##  [45] "Rand44_Rib.Col." "Rand45_Rib.Col." "Rand46_Rib.Col." "Rand47_Rib.Col."
    ##  [49] "Rand48_Rib.Col." "Rand49_Rib.Col." "Rand50_Rib.Col." "Rand51_Rib.Col."
    ##  [53] "Rand52_Rib.Col." "Rand53_Rib.Col." "Rand54_Rib.Col." "Rand55_Rib.Col."
    ##  [57] "Rand56_Rib.Col." "Rand57_Rib.Col." "Rand58_Rib.Col." "Rand59_Rib.Col."
    ##  [61] "Rand60_Rib.Col." "Rand61_Rib.Col." "Rand62_Rib.Col." "Rand63_Rib.Col."
    ##  [65] "Rand64_Rib.Col." "Rand65_Rib.Col." "Rand66_Rib.Col." "Rand67_Rib.Col."
    ##  [69] "Rand68_Rib.Col." "Rand69_Rib.Col." "Rand70_Rib.Col." "Rand71_Rib.Col."
    ##  [73] "Rand72_Rib.Col." "Rand73_Rib.Col." "Rand74_Rib.Col." "Rand75_Rib.Col."
    ##  [77] "Rand76_Rib.Col." "Rand77_Rib.Col." "Rand78_Rib.Col." "Rand79_Rib.Col."
    ##  [81] "Rand80_Rib.Col." "Rand81_Rib.Col." "Rand82_Rib.Col." "Rand83_Rib.Col."
    ##  [85] "Rand84_Rib.Col." "Rand85_Rib.Col." "Rand86_Rib.Col." "Rand87_Rib.Col."
    ##  [89] "Rand88_Rib.Col." "Rand89_Rib.Col." "Rand90_Rib.Col." "Rand91_Rib.Col."
    ##  [93] "Rand92_Rib.Col." "Rand93_Rib.Col." "Rand94_Rib.Col." "Rand95_Rib.Col."
    ##  [97] "Rand96_Rib.Col." "Rand97_Rib.Col." "Rand98_Rib.Col." "Rand99_Rib.Col."
    ## [101] "Col.Int."        "Rand1_Col.Int."  "Rand2_Col.Int."  "Rand3_Col.Int." 
    ## [105] "Rand4_Col.Int."  "Rand5_Col.Int."  "Rand6_Col.Int."  "Rand7_Col.Int." 
    ## [109] "Rand8_Col.Int."  "Rand9_Col.Int."  "Rand10_Col.Int." "Rand11_Col.Int."
    ## [113] "Rand12_Col.Int." "Rand13_Col.Int." "Rand14_Col.Int." "Rand15_Col.Int."
    ## [117] "Rand16_Col.Int." "Rand17_Col.Int." "Rand18_Col.Int." "Rand19_Col.Int."
    ## [121] "Rand20_Col.Int." "Rand21_Col.Int." "Rand22_Col.Int." "Rand23_Col.Int."
    ## [125] "Rand24_Col.Int." "Rand25_Col.Int." "Rand26_Col.Int." "Rand27_Col.Int."
    ## [129] "Rand28_Col.Int." "Rand29_Col.Int." "Rand30_Col.Int." "Rand31_Col.Int."
    ## [133] "Rand32_Col.Int." "Rand33_Col.Int." "Rand34_Col.Int." "Rand35_Col.Int."
    ## [137] "Rand36_Col.Int." "Rand37_Col.Int." "Rand38_Col.Int." "Rand39_Col.Int."
    ## [141] "Rand40_Col.Int." "Rand41_Col.Int." "Rand42_Col.Int." "Rand43_Col.Int."
    ## [145] "Rand44_Col.Int." "Rand45_Col.Int." "Rand46_Col.Int." "Rand47_Col.Int."
    ## [149] "Rand48_Col.Int." "Rand49_Col.Int." "Rand50_Col.Int." "Rand51_Col.Int."
    ## [153] "Rand52_Col.Int." "Rand53_Col.Int." "Rand54_Col.Int." "Rand55_Col.Int."
    ## [157] "Rand56_Col.Int." "Rand57_Col.Int." "Rand58_Col.Int." "Rand59_Col.Int."
    ## [161] "Rand60_Col.Int." "Rand61_Col.Int." "Rand62_Col.Int." "Rand63_Col.Int."
    ## [165] "Rand64_Col.Int." "Rand65_Col.Int." "Rand66_Col.Int." "Rand67_Col.Int."
    ## [169] "Rand68_Col.Int." "Rand69_Col.Int." "Rand70_Col.Int." "Rand71_Col.Int."
    ## [173] "Rand72_Col.Int." "Rand73_Col.Int." "Rand74_Col.Int." "Rand75_Col.Int."
    ## [177] "Rand76_Col.Int." "Rand77_Col.Int." "Rand78_Col.Int." "Rand79_Col.Int."
    ## [181] "Rand80_Col.Int." "Rand81_Col.Int." "Rand82_Col.Int." "Rand83_Col.Int."
    ## [185] "Rand84_Col.Int." "Rand85_Col.Int." "Rand86_Col.Int." "Rand87_Col.Int."
    ## [189] "Rand88_Col.Int." "Rand89_Col.Int." "Rand90_Col.Int." "Rand91_Col.Int."
    ## [193] "Rand92_Col.Int." "Rand93_Col.Int." "Rand94_Col.Int." "Rand95_Col.Int."
    ## [197] "Rand96_Col.Int." "Rand97_Col.Int." "Rand98_Col.Int." "Rand99_Col.Int."

``` r
# Number of positions per set (foreground only)
gsea_sets_Collision |>
  dplyr::filter(!grepl("^Rand", ont)) |>
  dplyr::count(ont)
```

    ##        ont   n
    ## 1 Col.Int.  32
    ## 2 Rib.Col. 321

------------------------------------------------------------------------

</div>

<div id="multiple-structures" class="section level3">

### Multiple structures

Pass a vector of PDB IDs with a matching `set_name` vector. Each
structure gets its own labelled sets (e.g. `"ec_9gft_disome_Rib.Col."`).
Because both structures share the same rRNA coordinates,
`ARF_build_collision_sets()` automatically adds joint `Rib.Col.` and
`Col.Int.` sets representing the union of positions across all
structures, with fresh circular-shift Rand sets generated from that
union — identical to what the built-in organism presets use.

The expensive SASA step is skipped for 9GFT because `overwrite = FALSE`
reuses the existing TSV from the single-structure run above.

``` r
multi_outdir <- "testrun/collision_sets"

multi_sets <- ARF::ARF_build_collision_sets(
  PDBid              = c("9GFT", "9GGR"),
  target_species     = "ec",
  target_rRNAs_fasta = target_rRNAs_fasta,
  output_dir         = multi_outdir,   # expands to multi_outdir/9GFT, multi_outdir/9GGR
  set_name           = c("ec_9gft_disome", "ec_9ggr_disome"),
  probe_radius       = 10,
  overwrite          = FALSE
)
```

    ## use default substitution matrix
    ## use default substitution matrix
    ## use default substitution matrix
    ## use default substitution matrix
    ## use default substitution matrix
    ## use default substitution matrix
    ## use default substitution matrix
    ## use default substitution matrix
    ## use default substitution matrix
    ## use default substitution matrix
    ## use default substitution matrix
    ## use default substitution matrix

``` r
gsea_sets_Collision_multi <- multi_sets$gsea_sets_Collision
```

Inspect the output:

``` r
# All set names — per-structure and joint
unique(gsea_sets_Collision_multi$ont)
```

    ##   [1] "ec_9gft_disome_Rib.Col."        "Rand1_ec_9gft_disome_Rib.Col." 
    ##   [3] "Rand2_ec_9gft_disome_Rib.Col."  "Rand3_ec_9gft_disome_Rib.Col." 
    ##   [5] "Rand4_ec_9gft_disome_Rib.Col."  "Rand5_ec_9gft_disome_Rib.Col." 
    ##   [7] "Rand6_ec_9gft_disome_Rib.Col."  "Rand7_ec_9gft_disome_Rib.Col." 
    ##   [9] "Rand8_ec_9gft_disome_Rib.Col."  "Rand9_ec_9gft_disome_Rib.Col." 
    ##  [11] "Rand10_ec_9gft_disome_Rib.Col." "Rand11_ec_9gft_disome_Rib.Col."
    ##  [13] "Rand12_ec_9gft_disome_Rib.Col." "Rand13_ec_9gft_disome_Rib.Col."
    ##  [15] "Rand14_ec_9gft_disome_Rib.Col." "Rand15_ec_9gft_disome_Rib.Col."
    ##  [17] "Rand16_ec_9gft_disome_Rib.Col." "Rand17_ec_9gft_disome_Rib.Col."
    ##  [19] "Rand18_ec_9gft_disome_Rib.Col." "Rand19_ec_9gft_disome_Rib.Col."
    ##  [21] "Rand20_ec_9gft_disome_Rib.Col." "Rand21_ec_9gft_disome_Rib.Col."
    ##  [23] "Rand22_ec_9gft_disome_Rib.Col." "Rand23_ec_9gft_disome_Rib.Col."
    ##  [25] "Rand24_ec_9gft_disome_Rib.Col." "Rand25_ec_9gft_disome_Rib.Col."
    ##  [27] "Rand26_ec_9gft_disome_Rib.Col." "Rand27_ec_9gft_disome_Rib.Col."
    ##  [29] "Rand28_ec_9gft_disome_Rib.Col." "Rand29_ec_9gft_disome_Rib.Col."
    ##  [31] "Rand30_ec_9gft_disome_Rib.Col." "Rand31_ec_9gft_disome_Rib.Col."
    ##  [33] "Rand32_ec_9gft_disome_Rib.Col." "Rand33_ec_9gft_disome_Rib.Col."
    ##  [35] "Rand34_ec_9gft_disome_Rib.Col." "Rand35_ec_9gft_disome_Rib.Col."
    ##  [37] "Rand36_ec_9gft_disome_Rib.Col." "Rand37_ec_9gft_disome_Rib.Col."
    ##  [39] "Rand38_ec_9gft_disome_Rib.Col." "Rand39_ec_9gft_disome_Rib.Col."
    ##  [41] "Rand40_ec_9gft_disome_Rib.Col." "Rand41_ec_9gft_disome_Rib.Col."
    ##  [43] "Rand42_ec_9gft_disome_Rib.Col." "Rand43_ec_9gft_disome_Rib.Col."
    ##  [45] "Rand44_ec_9gft_disome_Rib.Col." "Rand45_ec_9gft_disome_Rib.Col."
    ##  [47] "Rand46_ec_9gft_disome_Rib.Col." "Rand47_ec_9gft_disome_Rib.Col."
    ##  [49] "Rand48_ec_9gft_disome_Rib.Col." "Rand49_ec_9gft_disome_Rib.Col."
    ##  [51] "Rand50_ec_9gft_disome_Rib.Col." "Rand51_ec_9gft_disome_Rib.Col."
    ##  [53] "Rand52_ec_9gft_disome_Rib.Col." "Rand53_ec_9gft_disome_Rib.Col."
    ##  [55] "Rand54_ec_9gft_disome_Rib.Col." "Rand55_ec_9gft_disome_Rib.Col."
    ##  [57] "Rand56_ec_9gft_disome_Rib.Col." "Rand57_ec_9gft_disome_Rib.Col."
    ##  [59] "Rand58_ec_9gft_disome_Rib.Col." "Rand59_ec_9gft_disome_Rib.Col."
    ##  [61] "Rand60_ec_9gft_disome_Rib.Col." "Rand61_ec_9gft_disome_Rib.Col."
    ##  [63] "Rand62_ec_9gft_disome_Rib.Col." "Rand63_ec_9gft_disome_Rib.Col."
    ##  [65] "Rand64_ec_9gft_disome_Rib.Col." "Rand65_ec_9gft_disome_Rib.Col."
    ##  [67] "Rand66_ec_9gft_disome_Rib.Col." "Rand67_ec_9gft_disome_Rib.Col."
    ##  [69] "Rand68_ec_9gft_disome_Rib.Col." "Rand69_ec_9gft_disome_Rib.Col."
    ##  [71] "Rand70_ec_9gft_disome_Rib.Col." "Rand71_ec_9gft_disome_Rib.Col."
    ##  [73] "Rand72_ec_9gft_disome_Rib.Col." "Rand73_ec_9gft_disome_Rib.Col."
    ##  [75] "Rand74_ec_9gft_disome_Rib.Col." "Rand75_ec_9gft_disome_Rib.Col."
    ##  [77] "Rand76_ec_9gft_disome_Rib.Col." "Rand77_ec_9gft_disome_Rib.Col."
    ##  [79] "Rand78_ec_9gft_disome_Rib.Col." "Rand79_ec_9gft_disome_Rib.Col."
    ##  [81] "Rand80_ec_9gft_disome_Rib.Col." "Rand81_ec_9gft_disome_Rib.Col."
    ##  [83] "Rand82_ec_9gft_disome_Rib.Col." "Rand83_ec_9gft_disome_Rib.Col."
    ##  [85] "Rand84_ec_9gft_disome_Rib.Col." "Rand85_ec_9gft_disome_Rib.Col."
    ##  [87] "Rand86_ec_9gft_disome_Rib.Col." "Rand87_ec_9gft_disome_Rib.Col."
    ##  [89] "Rand88_ec_9gft_disome_Rib.Col." "Rand89_ec_9gft_disome_Rib.Col."
    ##  [91] "Rand90_ec_9gft_disome_Rib.Col." "Rand91_ec_9gft_disome_Rib.Col."
    ##  [93] "Rand92_ec_9gft_disome_Rib.Col." "Rand93_ec_9gft_disome_Rib.Col."
    ##  [95] "Rand94_ec_9gft_disome_Rib.Col." "Rand95_ec_9gft_disome_Rib.Col."
    ##  [97] "Rand96_ec_9gft_disome_Rib.Col." "Rand97_ec_9gft_disome_Rib.Col."
    ##  [99] "Rand98_ec_9gft_disome_Rib.Col." "Rand99_ec_9gft_disome_Rib.Col."
    ## [101] "ec_9gft_disome_Col.Int."        "Rand1_ec_9gft_disome_Col.Int." 
    ## [103] "Rand2_ec_9gft_disome_Col.Int."  "Rand3_ec_9gft_disome_Col.Int." 
    ## [105] "Rand4_ec_9gft_disome_Col.Int."  "Rand5_ec_9gft_disome_Col.Int." 
    ## [107] "Rand6_ec_9gft_disome_Col.Int."  "Rand7_ec_9gft_disome_Col.Int." 
    ## [109] "Rand8_ec_9gft_disome_Col.Int."  "Rand9_ec_9gft_disome_Col.Int." 
    ## [111] "Rand10_ec_9gft_disome_Col.Int." "Rand11_ec_9gft_disome_Col.Int."
    ## [113] "Rand12_ec_9gft_disome_Col.Int." "Rand13_ec_9gft_disome_Col.Int."
    ## [115] "Rand14_ec_9gft_disome_Col.Int." "Rand15_ec_9gft_disome_Col.Int."
    ## [117] "Rand16_ec_9gft_disome_Col.Int." "Rand17_ec_9gft_disome_Col.Int."
    ## [119] "Rand18_ec_9gft_disome_Col.Int." "Rand19_ec_9gft_disome_Col.Int."
    ## [121] "Rand20_ec_9gft_disome_Col.Int." "Rand21_ec_9gft_disome_Col.Int."
    ## [123] "Rand22_ec_9gft_disome_Col.Int." "Rand23_ec_9gft_disome_Col.Int."
    ## [125] "Rand24_ec_9gft_disome_Col.Int." "Rand25_ec_9gft_disome_Col.Int."
    ## [127] "Rand26_ec_9gft_disome_Col.Int." "Rand27_ec_9gft_disome_Col.Int."
    ## [129] "Rand28_ec_9gft_disome_Col.Int." "Rand29_ec_9gft_disome_Col.Int."
    ## [131] "Rand30_ec_9gft_disome_Col.Int." "Rand31_ec_9gft_disome_Col.Int."
    ## [133] "Rand32_ec_9gft_disome_Col.Int." "Rand33_ec_9gft_disome_Col.Int."
    ## [135] "Rand34_ec_9gft_disome_Col.Int." "Rand35_ec_9gft_disome_Col.Int."
    ## [137] "Rand36_ec_9gft_disome_Col.Int." "Rand37_ec_9gft_disome_Col.Int."
    ## [139] "Rand38_ec_9gft_disome_Col.Int." "Rand39_ec_9gft_disome_Col.Int."
    ## [141] "Rand40_ec_9gft_disome_Col.Int." "Rand41_ec_9gft_disome_Col.Int."
    ## [143] "Rand42_ec_9gft_disome_Col.Int." "Rand43_ec_9gft_disome_Col.Int."
    ## [145] "Rand44_ec_9gft_disome_Col.Int." "Rand45_ec_9gft_disome_Col.Int."
    ## [147] "Rand46_ec_9gft_disome_Col.Int." "Rand47_ec_9gft_disome_Col.Int."
    ## [149] "Rand48_ec_9gft_disome_Col.Int." "Rand49_ec_9gft_disome_Col.Int."
    ## [151] "Rand50_ec_9gft_disome_Col.Int." "Rand51_ec_9gft_disome_Col.Int."
    ## [153] "Rand52_ec_9gft_disome_Col.Int." "Rand53_ec_9gft_disome_Col.Int."
    ## [155] "Rand54_ec_9gft_disome_Col.Int." "Rand55_ec_9gft_disome_Col.Int."
    ## [157] "Rand56_ec_9gft_disome_Col.Int." "Rand57_ec_9gft_disome_Col.Int."
    ## [159] "Rand58_ec_9gft_disome_Col.Int." "Rand59_ec_9gft_disome_Col.Int."
    ## [161] "Rand60_ec_9gft_disome_Col.Int." "Rand61_ec_9gft_disome_Col.Int."
    ## [163] "Rand62_ec_9gft_disome_Col.Int." "Rand63_ec_9gft_disome_Col.Int."
    ## [165] "Rand64_ec_9gft_disome_Col.Int." "Rand65_ec_9gft_disome_Col.Int."
    ## [167] "Rand66_ec_9gft_disome_Col.Int." "Rand67_ec_9gft_disome_Col.Int."
    ## [169] "Rand68_ec_9gft_disome_Col.Int." "Rand69_ec_9gft_disome_Col.Int."
    ## [171] "Rand70_ec_9gft_disome_Col.Int." "Rand71_ec_9gft_disome_Col.Int."
    ## [173] "Rand72_ec_9gft_disome_Col.Int." "Rand73_ec_9gft_disome_Col.Int."
    ## [175] "Rand74_ec_9gft_disome_Col.Int." "Rand75_ec_9gft_disome_Col.Int."
    ## [177] "Rand76_ec_9gft_disome_Col.Int." "Rand77_ec_9gft_disome_Col.Int."
    ## [179] "Rand78_ec_9gft_disome_Col.Int." "Rand79_ec_9gft_disome_Col.Int."
    ## [181] "Rand80_ec_9gft_disome_Col.Int." "Rand81_ec_9gft_disome_Col.Int."
    ## [183] "Rand82_ec_9gft_disome_Col.Int." "Rand83_ec_9gft_disome_Col.Int."
    ## [185] "Rand84_ec_9gft_disome_Col.Int." "Rand85_ec_9gft_disome_Col.Int."
    ## [187] "Rand86_ec_9gft_disome_Col.Int." "Rand87_ec_9gft_disome_Col.Int."
    ## [189] "Rand88_ec_9gft_disome_Col.Int." "Rand89_ec_9gft_disome_Col.Int."
    ## [191] "Rand90_ec_9gft_disome_Col.Int." "Rand91_ec_9gft_disome_Col.Int."
    ## [193] "Rand92_ec_9gft_disome_Col.Int." "Rand93_ec_9gft_disome_Col.Int."
    ## [195] "Rand94_ec_9gft_disome_Col.Int." "Rand95_ec_9gft_disome_Col.Int."
    ## [197] "Rand96_ec_9gft_disome_Col.Int." "Rand97_ec_9gft_disome_Col.Int."
    ## [199] "Rand98_ec_9gft_disome_Col.Int." "Rand99_ec_9gft_disome_Col.Int."
    ## [201] "ec_9ggr_disome_Rib.Col."        "Rand1_ec_9ggr_disome_Rib.Col." 
    ## [203] "Rand2_ec_9ggr_disome_Rib.Col."  "Rand3_ec_9ggr_disome_Rib.Col." 
    ## [205] "Rand4_ec_9ggr_disome_Rib.Col."  "Rand5_ec_9ggr_disome_Rib.Col." 
    ## [207] "Rand6_ec_9ggr_disome_Rib.Col."  "Rand7_ec_9ggr_disome_Rib.Col." 
    ## [209] "Rand8_ec_9ggr_disome_Rib.Col."  "Rand9_ec_9ggr_disome_Rib.Col." 
    ## [211] "Rand10_ec_9ggr_disome_Rib.Col." "Rand11_ec_9ggr_disome_Rib.Col."
    ## [213] "Rand12_ec_9ggr_disome_Rib.Col." "Rand13_ec_9ggr_disome_Rib.Col."
    ## [215] "Rand14_ec_9ggr_disome_Rib.Col." "Rand15_ec_9ggr_disome_Rib.Col."
    ## [217] "Rand16_ec_9ggr_disome_Rib.Col." "Rand17_ec_9ggr_disome_Rib.Col."
    ## [219] "Rand18_ec_9ggr_disome_Rib.Col." "Rand19_ec_9ggr_disome_Rib.Col."
    ## [221] "Rand20_ec_9ggr_disome_Rib.Col." "Rand21_ec_9ggr_disome_Rib.Col."
    ## [223] "Rand22_ec_9ggr_disome_Rib.Col." "Rand23_ec_9ggr_disome_Rib.Col."
    ## [225] "Rand24_ec_9ggr_disome_Rib.Col." "Rand25_ec_9ggr_disome_Rib.Col."
    ## [227] "Rand26_ec_9ggr_disome_Rib.Col." "Rand27_ec_9ggr_disome_Rib.Col."
    ## [229] "Rand28_ec_9ggr_disome_Rib.Col." "Rand29_ec_9ggr_disome_Rib.Col."
    ## [231] "Rand30_ec_9ggr_disome_Rib.Col." "Rand31_ec_9ggr_disome_Rib.Col."
    ## [233] "Rand32_ec_9ggr_disome_Rib.Col." "Rand33_ec_9ggr_disome_Rib.Col."
    ## [235] "Rand34_ec_9ggr_disome_Rib.Col." "Rand35_ec_9ggr_disome_Rib.Col."
    ## [237] "Rand36_ec_9ggr_disome_Rib.Col." "Rand37_ec_9ggr_disome_Rib.Col."
    ## [239] "Rand38_ec_9ggr_disome_Rib.Col." "Rand39_ec_9ggr_disome_Rib.Col."
    ## [241] "Rand40_ec_9ggr_disome_Rib.Col." "Rand41_ec_9ggr_disome_Rib.Col."
    ## [243] "Rand42_ec_9ggr_disome_Rib.Col." "Rand43_ec_9ggr_disome_Rib.Col."
    ## [245] "Rand44_ec_9ggr_disome_Rib.Col." "Rand45_ec_9ggr_disome_Rib.Col."
    ## [247] "Rand46_ec_9ggr_disome_Rib.Col." "Rand47_ec_9ggr_disome_Rib.Col."
    ## [249] "Rand48_ec_9ggr_disome_Rib.Col." "Rand49_ec_9ggr_disome_Rib.Col."
    ## [251] "Rand50_ec_9ggr_disome_Rib.Col." "Rand51_ec_9ggr_disome_Rib.Col."
    ## [253] "Rand52_ec_9ggr_disome_Rib.Col." "Rand53_ec_9ggr_disome_Rib.Col."
    ## [255] "Rand54_ec_9ggr_disome_Rib.Col." "Rand55_ec_9ggr_disome_Rib.Col."
    ## [257] "Rand56_ec_9ggr_disome_Rib.Col." "Rand57_ec_9ggr_disome_Rib.Col."
    ## [259] "Rand58_ec_9ggr_disome_Rib.Col." "Rand59_ec_9ggr_disome_Rib.Col."
    ## [261] "Rand60_ec_9ggr_disome_Rib.Col." "Rand61_ec_9ggr_disome_Rib.Col."
    ## [263] "Rand62_ec_9ggr_disome_Rib.Col." "Rand63_ec_9ggr_disome_Rib.Col."
    ## [265] "Rand64_ec_9ggr_disome_Rib.Col." "Rand65_ec_9ggr_disome_Rib.Col."
    ## [267] "Rand66_ec_9ggr_disome_Rib.Col." "Rand67_ec_9ggr_disome_Rib.Col."
    ## [269] "Rand68_ec_9ggr_disome_Rib.Col." "Rand69_ec_9ggr_disome_Rib.Col."
    ## [271] "Rand70_ec_9ggr_disome_Rib.Col." "Rand71_ec_9ggr_disome_Rib.Col."
    ## [273] "Rand72_ec_9ggr_disome_Rib.Col." "Rand73_ec_9ggr_disome_Rib.Col."
    ## [275] "Rand74_ec_9ggr_disome_Rib.Col." "Rand75_ec_9ggr_disome_Rib.Col."
    ## [277] "Rand76_ec_9ggr_disome_Rib.Col." "Rand77_ec_9ggr_disome_Rib.Col."
    ## [279] "Rand78_ec_9ggr_disome_Rib.Col." "Rand79_ec_9ggr_disome_Rib.Col."
    ## [281] "Rand80_ec_9ggr_disome_Rib.Col." "Rand81_ec_9ggr_disome_Rib.Col."
    ## [283] "Rand82_ec_9ggr_disome_Rib.Col." "Rand83_ec_9ggr_disome_Rib.Col."
    ## [285] "Rand84_ec_9ggr_disome_Rib.Col." "Rand85_ec_9ggr_disome_Rib.Col."
    ## [287] "Rand86_ec_9ggr_disome_Rib.Col." "Rand87_ec_9ggr_disome_Rib.Col."
    ## [289] "Rand88_ec_9ggr_disome_Rib.Col." "Rand89_ec_9ggr_disome_Rib.Col."
    ## [291] "Rand90_ec_9ggr_disome_Rib.Col." "Rand91_ec_9ggr_disome_Rib.Col."
    ## [293] "Rand92_ec_9ggr_disome_Rib.Col." "Rand93_ec_9ggr_disome_Rib.Col."
    ## [295] "Rand94_ec_9ggr_disome_Rib.Col." "Rand95_ec_9ggr_disome_Rib.Col."
    ## [297] "Rand96_ec_9ggr_disome_Rib.Col." "Rand97_ec_9ggr_disome_Rib.Col."
    ## [299] "Rand98_ec_9ggr_disome_Rib.Col." "Rand99_ec_9ggr_disome_Rib.Col."
    ## [301] "ec_9ggr_disome_Col.Int."        "Rand1_ec_9ggr_disome_Col.Int." 
    ## [303] "Rand2_ec_9ggr_disome_Col.Int."  "Rand3_ec_9ggr_disome_Col.Int." 
    ## [305] "Rand4_ec_9ggr_disome_Col.Int."  "Rand5_ec_9ggr_disome_Col.Int." 
    ## [307] "Rand6_ec_9ggr_disome_Col.Int."  "Rand7_ec_9ggr_disome_Col.Int." 
    ## [309] "Rand8_ec_9ggr_disome_Col.Int."  "Rand9_ec_9ggr_disome_Col.Int." 
    ## [311] "Rand10_ec_9ggr_disome_Col.Int." "Rand11_ec_9ggr_disome_Col.Int."
    ## [313] "Rand12_ec_9ggr_disome_Col.Int." "Rand13_ec_9ggr_disome_Col.Int."
    ## [315] "Rand14_ec_9ggr_disome_Col.Int." "Rand15_ec_9ggr_disome_Col.Int."
    ## [317] "Rand16_ec_9ggr_disome_Col.Int." "Rand17_ec_9ggr_disome_Col.Int."
    ## [319] "Rand18_ec_9ggr_disome_Col.Int." "Rand19_ec_9ggr_disome_Col.Int."
    ## [321] "Rand20_ec_9ggr_disome_Col.Int." "Rand21_ec_9ggr_disome_Col.Int."
    ## [323] "Rand22_ec_9ggr_disome_Col.Int." "Rand23_ec_9ggr_disome_Col.Int."
    ## [325] "Rand24_ec_9ggr_disome_Col.Int." "Rand25_ec_9ggr_disome_Col.Int."
    ## [327] "Rand26_ec_9ggr_disome_Col.Int." "Rand27_ec_9ggr_disome_Col.Int."
    ## [329] "Rand28_ec_9ggr_disome_Col.Int." "Rand29_ec_9ggr_disome_Col.Int."
    ## [331] "Rand30_ec_9ggr_disome_Col.Int." "Rand31_ec_9ggr_disome_Col.Int."
    ## [333] "Rand32_ec_9ggr_disome_Col.Int." "Rand33_ec_9ggr_disome_Col.Int."
    ## [335] "Rand34_ec_9ggr_disome_Col.Int." "Rand35_ec_9ggr_disome_Col.Int."
    ## [337] "Rand36_ec_9ggr_disome_Col.Int." "Rand37_ec_9ggr_disome_Col.Int."
    ## [339] "Rand38_ec_9ggr_disome_Col.Int." "Rand39_ec_9ggr_disome_Col.Int."
    ## [341] "Rand40_ec_9ggr_disome_Col.Int." "Rand41_ec_9ggr_disome_Col.Int."
    ## [343] "Rand42_ec_9ggr_disome_Col.Int." "Rand43_ec_9ggr_disome_Col.Int."
    ## [345] "Rand44_ec_9ggr_disome_Col.Int." "Rand45_ec_9ggr_disome_Col.Int."
    ## [347] "Rand46_ec_9ggr_disome_Col.Int." "Rand47_ec_9ggr_disome_Col.Int."
    ## [349] "Rand48_ec_9ggr_disome_Col.Int." "Rand49_ec_9ggr_disome_Col.Int."
    ## [351] "Rand50_ec_9ggr_disome_Col.Int." "Rand51_ec_9ggr_disome_Col.Int."
    ## [353] "Rand52_ec_9ggr_disome_Col.Int." "Rand53_ec_9ggr_disome_Col.Int."
    ## [355] "Rand54_ec_9ggr_disome_Col.Int." "Rand55_ec_9ggr_disome_Col.Int."
    ## [357] "Rand56_ec_9ggr_disome_Col.Int." "Rand57_ec_9ggr_disome_Col.Int."
    ## [359] "Rand58_ec_9ggr_disome_Col.Int." "Rand59_ec_9ggr_disome_Col.Int."
    ## [361] "Rand60_ec_9ggr_disome_Col.Int." "Rand61_ec_9ggr_disome_Col.Int."
    ## [363] "Rand62_ec_9ggr_disome_Col.Int." "Rand63_ec_9ggr_disome_Col.Int."
    ## [365] "Rand64_ec_9ggr_disome_Col.Int." "Rand65_ec_9ggr_disome_Col.Int."
    ## [367] "Rand66_ec_9ggr_disome_Col.Int." "Rand67_ec_9ggr_disome_Col.Int."
    ## [369] "Rand68_ec_9ggr_disome_Col.Int." "Rand69_ec_9ggr_disome_Col.Int."
    ## [371] "Rand70_ec_9ggr_disome_Col.Int." "Rand71_ec_9ggr_disome_Col.Int."
    ## [373] "Rand72_ec_9ggr_disome_Col.Int." "Rand73_ec_9ggr_disome_Col.Int."
    ## [375] "Rand74_ec_9ggr_disome_Col.Int." "Rand75_ec_9ggr_disome_Col.Int."
    ## [377] "Rand76_ec_9ggr_disome_Col.Int." "Rand77_ec_9ggr_disome_Col.Int."
    ## [379] "Rand78_ec_9ggr_disome_Col.Int." "Rand79_ec_9ggr_disome_Col.Int."
    ## [381] "Rand80_ec_9ggr_disome_Col.Int." "Rand81_ec_9ggr_disome_Col.Int."
    ## [383] "Rand82_ec_9ggr_disome_Col.Int." "Rand83_ec_9ggr_disome_Col.Int."
    ## [385] "Rand84_ec_9ggr_disome_Col.Int." "Rand85_ec_9ggr_disome_Col.Int."
    ## [387] "Rand86_ec_9ggr_disome_Col.Int." "Rand87_ec_9ggr_disome_Col.Int."
    ## [389] "Rand88_ec_9ggr_disome_Col.Int." "Rand89_ec_9ggr_disome_Col.Int."
    ## [391] "Rand90_ec_9ggr_disome_Col.Int." "Rand91_ec_9ggr_disome_Col.Int."
    ## [393] "Rand92_ec_9ggr_disome_Col.Int." "Rand93_ec_9ggr_disome_Col.Int."
    ## [395] "Rand94_ec_9ggr_disome_Col.Int." "Rand95_ec_9ggr_disome_Col.Int."
    ## [397] "Rand96_ec_9ggr_disome_Col.Int." "Rand97_ec_9ggr_disome_Col.Int."
    ## [399] "Rand98_ec_9ggr_disome_Col.Int." "Rand99_ec_9ggr_disome_Col.Int."
    ## [401] "Rib.Col."                       "Rand1_Rib.Col."                
    ## [403] "Rand2_Rib.Col."                 "Rand3_Rib.Col."                
    ## [405] "Rand4_Rib.Col."                 "Rand5_Rib.Col."                
    ## [407] "Rand6_Rib.Col."                 "Rand7_Rib.Col."                
    ## [409] "Rand8_Rib.Col."                 "Rand9_Rib.Col."                
    ## [411] "Rand10_Rib.Col."                "Rand11_Rib.Col."               
    ## [413] "Rand12_Rib.Col."                "Rand13_Rib.Col."               
    ## [415] "Rand14_Rib.Col."                "Rand15_Rib.Col."               
    ## [417] "Rand16_Rib.Col."                "Rand17_Rib.Col."               
    ## [419] "Rand18_Rib.Col."                "Rand19_Rib.Col."               
    ## [421] "Rand20_Rib.Col."                "Rand21_Rib.Col."               
    ## [423] "Rand22_Rib.Col."                "Rand23_Rib.Col."               
    ## [425] "Rand24_Rib.Col."                "Rand25_Rib.Col."               
    ## [427] "Rand26_Rib.Col."                "Rand27_Rib.Col."               
    ## [429] "Rand28_Rib.Col."                "Rand29_Rib.Col."               
    ## [431] "Rand30_Rib.Col."                "Rand31_Rib.Col."               
    ## [433] "Rand32_Rib.Col."                "Rand33_Rib.Col."               
    ## [435] "Rand34_Rib.Col."                "Rand35_Rib.Col."               
    ## [437] "Rand36_Rib.Col."                "Rand37_Rib.Col."               
    ## [439] "Rand38_Rib.Col."                "Rand39_Rib.Col."               
    ## [441] "Rand40_Rib.Col."                "Rand41_Rib.Col."               
    ## [443] "Rand42_Rib.Col."                "Rand43_Rib.Col."               
    ## [445] "Rand44_Rib.Col."                "Rand45_Rib.Col."               
    ## [447] "Rand46_Rib.Col."                "Rand47_Rib.Col."               
    ## [449] "Rand48_Rib.Col."                "Rand49_Rib.Col."               
    ## [451] "Rand50_Rib.Col."                "Rand51_Rib.Col."               
    ## [453] "Rand52_Rib.Col."                "Rand53_Rib.Col."               
    ## [455] "Rand54_Rib.Col."                "Rand55_Rib.Col."               
    ## [457] "Rand56_Rib.Col."                "Rand57_Rib.Col."               
    ## [459] "Rand58_Rib.Col."                "Rand59_Rib.Col."               
    ## [461] "Rand60_Rib.Col."                "Rand61_Rib.Col."               
    ## [463] "Rand62_Rib.Col."                "Rand63_Rib.Col."               
    ## [465] "Rand64_Rib.Col."                "Rand65_Rib.Col."               
    ## [467] "Rand66_Rib.Col."                "Rand67_Rib.Col."               
    ## [469] "Rand68_Rib.Col."                "Rand69_Rib.Col."               
    ## [471] "Rand70_Rib.Col."                "Rand71_Rib.Col."               
    ## [473] "Rand72_Rib.Col."                "Rand73_Rib.Col."               
    ## [475] "Rand74_Rib.Col."                "Rand75_Rib.Col."               
    ## [477] "Rand76_Rib.Col."                "Rand77_Rib.Col."               
    ## [479] "Rand78_Rib.Col."                "Rand79_Rib.Col."               
    ## [481] "Rand80_Rib.Col."                "Rand81_Rib.Col."               
    ## [483] "Rand82_Rib.Col."                "Rand83_Rib.Col."               
    ## [485] "Rand84_Rib.Col."                "Rand85_Rib.Col."               
    ## [487] "Rand86_Rib.Col."                "Rand87_Rib.Col."               
    ## [489] "Rand88_Rib.Col."                "Rand89_Rib.Col."               
    ## [491] "Rand90_Rib.Col."                "Rand91_Rib.Col."               
    ## [493] "Rand92_Rib.Col."                "Rand93_Rib.Col."               
    ## [495] "Rand94_Rib.Col."                "Rand95_Rib.Col."               
    ## [497] "Rand96_Rib.Col."                "Rand97_Rib.Col."               
    ## [499] "Rand98_Rib.Col."                "Rand99_Rib.Col."               
    ## [501] "Col.Int."                       "Rand1_Col.Int."                
    ## [503] "Rand2_Col.Int."                 "Rand3_Col.Int."                
    ## [505] "Rand4_Col.Int."                 "Rand5_Col.Int."                
    ## [507] "Rand6_Col.Int."                 "Rand7_Col.Int."                
    ## [509] "Rand8_Col.Int."                 "Rand9_Col.Int."                
    ## [511] "Rand10_Col.Int."                "Rand11_Col.Int."               
    ## [513] "Rand12_Col.Int."                "Rand13_Col.Int."               
    ## [515] "Rand14_Col.Int."                "Rand15_Col.Int."               
    ## [517] "Rand16_Col.Int."                "Rand17_Col.Int."               
    ## [519] "Rand18_Col.Int."                "Rand19_Col.Int."               
    ## [521] "Rand20_Col.Int."                "Rand21_Col.Int."               
    ## [523] "Rand22_Col.Int."                "Rand23_Col.Int."               
    ## [525] "Rand24_Col.Int."                "Rand25_Col.Int."               
    ## [527] "Rand26_Col.Int."                "Rand27_Col.Int."               
    ## [529] "Rand28_Col.Int."                "Rand29_Col.Int."               
    ## [531] "Rand30_Col.Int."                "Rand31_Col.Int."               
    ## [533] "Rand32_Col.Int."                "Rand33_Col.Int."               
    ## [535] "Rand34_Col.Int."                "Rand35_Col.Int."               
    ## [537] "Rand36_Col.Int."                "Rand37_Col.Int."               
    ## [539] "Rand38_Col.Int."                "Rand39_Col.Int."               
    ## [541] "Rand40_Col.Int."                "Rand41_Col.Int."               
    ## [543] "Rand42_Col.Int."                "Rand43_Col.Int."               
    ## [545] "Rand44_Col.Int."                "Rand45_Col.Int."               
    ## [547] "Rand46_Col.Int."                "Rand47_Col.Int."               
    ## [549] "Rand48_Col.Int."                "Rand49_Col.Int."               
    ## [551] "Rand50_Col.Int."                "Rand51_Col.Int."               
    ## [553] "Rand52_Col.Int."                "Rand53_Col.Int."               
    ## [555] "Rand54_Col.Int."                "Rand55_Col.Int."               
    ## [557] "Rand56_Col.Int."                "Rand57_Col.Int."               
    ## [559] "Rand58_Col.Int."                "Rand59_Col.Int."               
    ## [561] "Rand60_Col.Int."                "Rand61_Col.Int."               
    ## [563] "Rand62_Col.Int."                "Rand63_Col.Int."               
    ## [565] "Rand64_Col.Int."                "Rand65_Col.Int."               
    ## [567] "Rand66_Col.Int."                "Rand67_Col.Int."               
    ## [569] "Rand68_Col.Int."                "Rand69_Col.Int."               
    ## [571] "Rand70_Col.Int."                "Rand71_Col.Int."               
    ## [573] "Rand72_Col.Int."                "Rand73_Col.Int."               
    ## [575] "Rand74_Col.Int."                "Rand75_Col.Int."               
    ## [577] "Rand76_Col.Int."                "Rand77_Col.Int."               
    ## [579] "Rand78_Col.Int."                "Rand79_Col.Int."               
    ## [581] "Rand80_Col.Int."                "Rand81_Col.Int."               
    ## [583] "Rand82_Col.Int."                "Rand83_Col.Int."               
    ## [585] "Rand84_Col.Int."                "Rand85_Col.Int."               
    ## [587] "Rand86_Col.Int."                "Rand87_Col.Int."               
    ## [589] "Rand88_Col.Int."                "Rand89_Col.Int."               
    ## [591] "Rand90_Col.Int."                "Rand91_Col.Int."               
    ## [593] "Rand92_Col.Int."                "Rand93_Col.Int."               
    ## [595] "Rand94_Col.Int."                "Rand95_Col.Int."               
    ## [597] "Rand96_Col.Int."                "Rand97_Col.Int."               
    ## [599] "Rand98_Col.Int."                "Rand99_Col.Int."

``` r
# Position counts for foreground sets only
gsea_sets_Collision_multi |>
  dplyr::filter(!grepl("^Rand", ont)) |>
  dplyr::count(ont)
```

    ##                       ont   n
    ## 1                Col.Int.  33
    ## 2                Rib.Col. 376
    ## 3 ec_9gft_disome_Col.Int.  32
    ## 4 ec_9gft_disome_Rib.Col. 321
    ## 5 ec_9ggr_disome_Col.Int.  30
    ## 6 ec_9ggr_disome_Rib.Col. 320

The joint `Rib.Col.` and `Col.Int.` sets (without a structure-specific
prefix) are the ones to pass to `dricARF()`. Per-structure sets are
available via `multi_sets$structures[["9GFT"]]` and
`multi_sets$structures[["9GGR"]]` for downstream inspection.

See **[Using collision sets for
prediction](#using-collision-sets-for-prediction)** for a full
prediction workflow.

------------------------------------------------------------------------

</div>

</div>

<div id="step-by-step-pipeline" class="section level2">

## Step-by-step pipeline

Use the step-by-step approach when you need to inspect intermediate
results, cache expensive computations, or customise individual steps.

All downloaded files and outputs are written under `outdir`
(`testrun/collision_sets/9GFT/` relative to the repository root),
created by the setup chunk above.

<div id="step-1-download-files-and-compute-sasa" class="section level3">

### Step 1 — Download files and compute SASA

``` r
sasa_result <- ARF::ARF_run_SASA(
  PDBid              = "9GFT",
  PDB_file           = NULL,          # NULL → download automatically
  rRNAs_file         = NULL,          # NULL → download FASTA automatically
  download_directory = outdir,
  output_file        = file.path(outdir, "9GFT_sasa.tsv"),
  overwrite          = FALSE,
  algorithm          = "LeeRichards",
  probe_radius       = 10,            # large probe for interface scanning
  n_threads          = 1L             # LeeRichards is single-threaded; use ShrakeRupley for n_threads > 1
)

# Resolved paths (important when files were downloaded)
PDB_file   <- sasa_result$PDB_file
fasta_file <- sasa_result$fasta_file
```

**Tip**: If you already have the `.cif` and `.fasta` files, pass their
paths directly to skip the download:

``` r
sasa_result <- ARF::ARF_run_SASA(
  PDBid      = "9GFT",
  PDB_file   = file.path(outdir, "9GFT.cif"),
  rRNAs_file = file.path(outdir, "9GFT.fasta")
)
```

Or download separately (useful for slow networks or batch workflows):

``` r
files <- ARF::ARF_download_structure_files(
  PDBid              = "9GFT",
  download_directory = outdir
)
# files$PDB_file, files$fasta_file
```

<div id="build-the-conversion-table-and-rrna-sequence-objects"
class="section level4">

#### Build the conversion table and rRNA sequence objects

> **Note on nomenclature generation.** The conversion table derived here
> is specific to this structure (9GFT). `ARF_parse_structure_fasta()`
> automates the parsing step, but the resulting mapping is not
> guaranteed to be correct for every chain: auth chain IDs, FASTA
> description formats, and RP naming vary across PDB entries. Always
> inspect the returned `conversion_table` and correct any misassignments
> before proceeding. See the README for guidance on what to verify.

After the SASA run, parse the downloaded FASTA to derive the conversion
table and extract the rRNA sequences. `ARF_parse_structure_fasta()`
handles this in one call.

The function reads the RCSB FASTA format
(`>ID|chain_info|description|organism`) and processes chains in two
passes. rRNA chains are identified by a case-insensitive match for
“ribosomal RNA” in the description; they are named by extracting the
size designator (e.g. “16S”, “23S”) and prefixed with “rRNA\_”. Protein
chains are assigned a name from the description field: entries
containing “protein”, “factor”, or “initiator” have their last
whitespace-delimited token taken as the RP name (e.g. “50S ribosomal
protein **uL18**”); all other entries use the first token. Spaces are
replaced with underscores. The result must always be inspected before
use — non-standard headers, fusion proteins, or multi-copy entries can
produce ambiguous assignments.

``` r
rRNAs_file_clean <- file.path(outdir, "9GFT_rRNA.fasta")

parsed <- ARF::ARF_parse_structure_fasta(
  fasta_file        = fasta_file,
  target_species    = "ec",
  rRNAs_output_file = rRNAs_file_clean   # NULL to skip writing
)

conversion_table <- parsed$conversion_table
rRNA_seqs        <- parsed$rRNA_seqs
target_species   <- "ec"
```

`rRNA_seqs` is a `BStringSet` with names like `ec_5S_ribosomal_RNA`,
`ec_16S_ribosomal_RNA`, and a 23S entry whose exact label depends on the
RCSB header (e.g. `ec_23S_RNA` for 9GFT, `ec_23S_ribosomal_RNA` for
9GGR).

Clean the SASA table:

``` r
# sasa_result$annotations is already a data.frame
pdb_sasa_df <- sasa_result$annotations |>
  dplyr::mutate(
    entity_description = dplyr::case_when(
      grepl("protein", entity_description) ~
        sub(".*protein", "", entity_description),
      TRUE ~ entity_description
    ),
    entity_description = gsub("^'|'$|^ | $", "", entity_description),
    entity_description = gsub(" ", "_", entity_description)
  )

input_sasa_file <- file.path(outdir, "input_sasa.tsv")
write.table(pdb_sasa_df, input_sasa_file,
            row.names = FALSE, quote = FALSE, sep = "\t")
```

------------------------------------------------------------------------

</div>

</div>

<div id="step-2-build-sasa-candidates" class="section level3">

### Step 2 — Build SASA candidates

``` r
# Strip the species prefix — ARF_build_SASA_candidates matches against the
# entity_description column in the SASA TSV (e.g. "23S_RNA" for 9GFT,
# "23S_ribosomal_RNA" for 9GGR), which has no prefix. The prefix is added back
# internally by the function.
rRNAs <- sub(paste0("^", target_species, "_"), "", names(rRNA_seqs))
# e.g. "5S_ribosomal_RNA", "23S_RNA", "16S_ribosomal_RNA"  (9GFT-specific)

sasa_df <- ARF::ARF_build_SASA_candidates(
  output_file    = input_sasa_file,
  rRNAs          = rRNAs,
  target_species = target_species
)
```

`sasa_df` contains per-residue SASA metrics for rRNA positions, filtered
to chains that are part of the ribosome complex.

------------------------------------------------------------------------

</div>

<div id="step-3-build-rib.col.-gene-sets" class="section level3">

### Step 3 — Build Rib.Col. gene sets

`rRNA_pairs` is optional — by default (`rRNA_pairs = NULL`) each source
rRNA is paired automatically with the highest-scoring global-alignment
target rRNA. Supply it explicitly only when the auto-detection picks the
wrong partner.

``` r
target_rRNAs_fasta <- system.file("extdata", "EscherichiaColi.fa", package = "ARF")
if (!nzchar(target_rRNAs_fasta))
  target_rRNAs_fasta <- "inst/extdata/EscherichiaColi.fa"   # dev fallback

RibCol.gsea_sets <- ARF::dricARF_build_SASA_set(
  sasa_df            = sasa_df,
  rRNAs_file         = rRNAs_file_clean,
  target_rRNAs_fasta = target_rRNAs_fasta
)
```

The result is a `data.frame` with `ont` values like `"Rib.Col."` and
`"Rand1_Rib.Col."` (randomised null sets), and `gene` values like
`"ec_23S_rRNA_145"`.

------------------------------------------------------------------------

</div>

<div id="step-4-build-col.int.-gene-sets" class="section level3">

### Step 4 — Build Col.Int. gene sets

By default (`n_copies = 2L`) the structure is treated as a disome:
chains are automatically split into two ribosome copies and
cross-ribosome distances drive the set. The structure at `PDB_file` must
therefore contain two ribosome copies. Pass `n_copies = 1L` only if you
have a monosome structure and want to fall back to the within-ribosome
RP-proximity method.

``` r
Col.gsea_set <- ARF::ARF_build_ColInt_set(
  rRNAs_file          = rRNAs_file_clean,
  PDB_file            = PDB_file,
  conversion_table    = conversion_table,
  PDBid               = sub("\\.cif$", "", basename(PDB_file)),
  out_prefix          = file.path(outdir, "Ribosome.3D"),
  rRNAs               = paste(target_species, rRNAs, sep = "_"),
  duplication_resolve = min,          # how to merge two copies per rRNA position
  target_species      = target_species,
  target_rRNAs_fasta  = target_rRNAs_fasta,
  n_copies            = 2L            # disome cross-ribosome distances (default)
)
```

`duplication_resolve` controls how distances from the two ribosome
copies are merged into one value per rRNA position. `min` (the default)
keeps the shorter of the two cross-ribosome distances, giving the most
sensitive detection of interface contacts.

------------------------------------------------------------------------

</div>

<div id="combining-and-using-the-sets" class="section level3">

### Combining and using the sets

``` r
gsea_sets_Collision <- dplyr::bind_rows(RibCol.gsea_sets, Col.gsea_set)

# Convert to named list for fgsea
gene_sets <- split(gsea_sets_Collision$gene, gsea_sets_Collision$ont)

# Run enrichment (example)
# fgsea::fgsea(pathways = gene_sets, stats = ranked_gene_scores)
```

------------------------------------------------------------------------

</div>

</div>

<div id="using-collision-sets-for-prediction" class="section level2">

## Using collision sets for prediction

To run `dricARF()`, three inputs must share the same rRNA coordinate
system — specifically the FASTA whose sequence names appear as
chromosomes in the Ribo-seq bedGraph files:

- `gsea_sets_Collision` — collision interface sets (Rib.Col. +
  Col.Int.), built from one or more disome structures
- `gsea_sets_RP` — ribosomal protein proximity sets
- `RP_proximity_df` — the RP-rRNA distance matrix

The E. coli test data (`test_data/Escherichia_coli_PRJNA1126309`) was
aligned to `EscherichiaColi.fa` (sequence names `ec_16S_rRNA`,
`ec_23S_rRNA`, `ec_5S_rRNA`). All three inputs must use this same
reference.

> **Preset organisms (hs / mm / sc):** if you are using a preset
> organism but your `rRNAs_fasta` has different sequence names from the
> built-in preset, `dricARF()` and `dripARF()` detect this automatically
> and lift the preset coordinate data to your FASTA via ClustalW
> alignment. You will see an informational message; no manual step is
> needed.

<div id="build-rp-proximity-sets" class="section level3">

### Build RP proximity sets

These are shared by both the single- and multi-structure prediction runs
below.

``` r
# Full-length canonical E. coli rRNA sequences matching the bedGraph chromosome names
# (ec_16S_rRNA, ec_23S_rRNA, ec_5S_rRNA) — the alignment reference for PRJNA1126309.
ecoli_rRNAs_fasta <- system.file("extdata", "EscherichiaColi.fa", package = "ARF")
if (!nzchar(ecoli_rRNAs_fasta))
  ecoli_rRNAs_fasta <- "inst/extdata/EscherichiaColi.fa"   # dev fallback

# rRNA entity name → FASTA sequence name for E. coli disome structures.
# Different structures use different names for 23S rRNA (e.g. 9GFT: "23S RNA",
# 9GGR: "23S ribosomal RNA"), so both variants are included.
rRNA_name_map <- c(
  "16S ribosomal RNA"  = "ec_16S_ribosomal_RNA",
  "23S RNA"            = "ec_23S_RNA",
  "23S ribosomal RNA"  = "ec_23S_ribosomal_RNA",
  "5S ribosomal RNA"   = "ec_5S_ribosomal_RNA"
)

# Build ARF_parse_PDB_ribosome nomenclature from a disome SASA TSV.
# Maps all copies of each RP chain to the same RP_new name (merged via
# duplication_resolve = min). Includes HrpA as an additional set.
build_disome_nomenclature <- function(sasa_tsv) {
  sasa <- read.table(sasa_tsv, sep = "\t", header = TRUE,
                     stringsAsFactors = FALSE) |>
    dplyr::select(auth_chain, entity_type, entity_description) |>
    dplyr::distinct() |>
    dplyr::mutate(entity_description = gsub("^'|'$", "", entity_description))

  rRNA_rows <- sasa |>
    dplyr::filter(entity_description %in% names(rRNA_name_map)) |>
    dplyr::transmute(chainID = auth_chain,
                     RP_new  = rRNA_name_map[entity_description],
                     RP_name = entity_description)

  rp_rows <- sasa |>
    dplyr::filter(grepl("ribosomal (subunit )?protein", entity_description,
                        ignore.case = TRUE)) |>
    dplyr::mutate(
      RP_new = ifelse(
        grepl("[ubae][A-Z][0-9]+", entity_description),
        sub(".*([ubae][A-Z][0-9]+).*", "\\1", entity_description),
        NA_character_
      )
    ) |>
    dplyr::filter(!is.na(RP_new)) |>
    dplyr::transmute(chainID = auth_chain, RP_new = RP_new,
                     RP_name = entity_description)

  hrpa_rows <- sasa |>
    dplyr::filter(grepl("HrpA", entity_description, ignore.case = TRUE)) |>
    dplyr::transmute(chainID = auth_chain, RP_new = "HrpA",
                     RP_name = entity_description)

  dplyr::bind_rows(rRNA_rows, rp_rows, hrpa_rows)
}

# Run or reuse cached ARF_parse_PDB_ribosome for one disome structure.
run_disome_distances <- function(pdbid, cif_file, rRNA_fasta, sasa_tsv, out_dir) {
  dist_csv <- file.path(out_dir,
    sprintf("Ribosome.3D.%s.%s.ARF.minimum_distances.csv", pdbid, pdbid))
  if (!file.exists(dist_csv)) {
    nomenclature <- build_disome_nomenclature(sasa_tsv)
    .silent(ARF::ARF_parse_PDB_ribosome(
      species                      = "ec",
      PDBid                        = pdbid,
      PDB_file                     = cif_file,
      rRNAs_file                   = rRNA_fasta,
      PDB_chains_2_RP_nomenclature = nomenclature,
      download_directory           = out_dir,
      out_prefix                   = file.path(out_dir, sprintf("Ribosome.3D.%s", pdbid)),
      duplication_resolve          = min
    ))
  }
  dist_csv
}

# Liftover one distance CSV to canonical E. coli coordinates.
liftover_distances <- function(dist_csv, rRNA_fasta) {
  .silent(ARF::ARF_convert_Ribo3D_pos(
    source_distance_file = dist_csv,
    source_rRNAs_fasta   = rRNA_fasta,
    target_species       = "ec",
    target_rRNAs_fasta   = ecoli_rRNAs_fasta,
    source_positions     = NULL, source_sets = NULL, type = "distances"
  ))
}

rp_cache_rds <- file.path(ecoli_outdir, "ecoli_rp_cache.rds")

if (file.exists(rp_cache_rds)) {
  rp_cache           <- readRDS(rp_cache_rds)
  LO.RP_proximity_df <- rp_cache$LO.RP_proximity_df
  gsea_sets_RP       <- rp_cache$gsea_sets_RP
} else {
  # Convert each liftover df to long format for the merge step.
  to_long <- function(df) {
    tidyr::pivot_longer(df, cols = -(1:2), names_to = "RP", values_to = "dist")
  }

  # ── 6XZA monosome ────────────────────────────────────────────────────────────
  dist_csv_6xza <- file.path(ecoli_outdir, "Ribosome.3D.6XZA.ARF.minimum_distances.csv")
  if (!file.exists(dist_csv_6xza))
    .silent(ARF::ARF_parse_PDB_ribosome(
      species            = "ec",
      PDBid              = "6XZA",
      download_directory = ecoli_outdir,
      out_prefix         = file.path(ecoli_outdir, "Ribosome.3D")
    ))
  LO_6XZA <- liftover_distances(
    dist_csv   = dist_csv_6xza,
    rRNA_fasta = file.path(ecoli_outdir, "6XZA.rRNAs.fasta")
  )

  # ── 9GFT disome ──────────────────────────────────────────────────────────────
  LO_9GFT <- liftover_distances(
    dist_csv   = run_disome_distances(
      pdbid      = "9GFT",
      cif_file   = file.path(outdir, "9GFT.cif"),
      rRNA_fasta = file.path(outdir, "9GFT_rRNA.fasta"),
      sasa_tsv   = file.path(outdir, "9GFT_sasa.tsv"),
      out_dir    = outdir
    ),
    rRNA_fasta = file.path(outdir, "9GFT_rRNA.fasta")
  )

  # ── 9GGR disome ──────────────────────────────────────────────────────────────
  ggr_dir <- file.path("testrun/collision_sets", "9GGR")
  LO_9GGR <- liftover_distances(
    dist_csv   = run_disome_distances(
      pdbid      = "9GGR",
      cif_file   = file.path(ggr_dir, "9GGR.cif"),
      rRNA_fasta = file.path(ggr_dir, "9GGR_rRNA.fasta"),
      sasa_tsv   = file.path(ggr_dir, "9GGR_sasa.tsv"),
      out_dir    = ggr_dir
    ),
    rRNA_fasta = file.path(ggr_dir, "9GGR_rRNA.fasta")
  )

  # ── Merge: min distance per (rRNA, resno, RP) across all three structures ────
  LO.RP_proximity_df <- dplyr::bind_rows(
      to_long(LO_6XZA),
      to_long(LO_9GFT),
      to_long(LO_9GGR)
    ) |>
    dplyr::group_by(rRNA, resno, RP) |>
    dplyr::summarise(
      dist = if (all(is.na(dist))) NA_real_ else min(dist, na.rm = TRUE),
      .groups = "drop"
    ) |>
    tidyr::pivot_wider(names_from = RP, values_from = dist) |>
    as.data.frame()

  gsea_sets_RP <- ARF::dripARF_get_RP_proximity_sets(
    RP_proximity_df = LO.RP_proximity_df,
    rRNAs_fasta     = ecoli_rRNAs_fasta
  )

  saveRDS(list(LO.RP_proximity_df = LO.RP_proximity_df,
               gsea_sets_RP       = gsea_sets_RP),
          rp_cache_rds)
}
```

------------------------------------------------------------------------

</div>

<div id="single-structure-1" class="section level3">

### Single structure

The Quick Start built sets targeting `EscherichiaColi.fa` (sequence
names `ec_16S_rRNA`, `ec_23S_rRNA`, `ec_5S_rRNA`), which matches the
bedGraph chromosome names for PRJNA1126309. The SASA step is skipped
automatically (`overwrite = FALSE` reuses the existing TSV). No
`set_name` is supplied, so the output uses the plain `Rib.Col.` /
`Col.Int.` names that `dricARF()` expects.

``` r
single_rds <- "testrun/collision_sets/9GFT/gsea_sets_Collision_single.rds"
if (file.exists(single_rds)) {
  gsea_sets_Collision_single <- readRDS(single_rds)
} else {
  collision_sets_single      <- ARF::ARF_build_collision_sets(
    PDBid              = "9GFT",
    target_species     = "ec",
    target_rRNAs_fasta = ecoli_rRNAs_fasta,
    output_dir         = "testrun/collision_sets/9GFT",
    overwrite          = FALSE
  )
  gsea_sets_Collision_single <- collision_sets_single$gsea_sets_Collision
  saveRDS(gsea_sets_Collision_single, single_rds)
}
unique(gsea_sets_Collision_single$ont)
```

    ##   [1] "Rib.Col."        "Rand1_Rib.Col."  "Rand2_Rib.Col."  "Rand3_Rib.Col." 
    ##   [5] "Rand4_Rib.Col."  "Rand5_Rib.Col."  "Rand6_Rib.Col."  "Rand7_Rib.Col." 
    ##   [9] "Rand8_Rib.Col."  "Rand9_Rib.Col."  "Rand10_Rib.Col." "Rand11_Rib.Col."
    ##  [13] "Rand12_Rib.Col." "Rand13_Rib.Col." "Rand14_Rib.Col." "Rand15_Rib.Col."
    ##  [17] "Rand16_Rib.Col." "Rand17_Rib.Col." "Rand18_Rib.Col." "Rand19_Rib.Col."
    ##  [21] "Rand20_Rib.Col." "Rand21_Rib.Col." "Rand22_Rib.Col." "Rand23_Rib.Col."
    ##  [25] "Rand24_Rib.Col." "Rand25_Rib.Col." "Rand26_Rib.Col." "Rand27_Rib.Col."
    ##  [29] "Rand28_Rib.Col." "Rand29_Rib.Col." "Rand30_Rib.Col." "Rand31_Rib.Col."
    ##  [33] "Rand32_Rib.Col." "Rand33_Rib.Col." "Rand34_Rib.Col." "Rand35_Rib.Col."
    ##  [37] "Rand36_Rib.Col." "Rand37_Rib.Col." "Rand38_Rib.Col." "Rand39_Rib.Col."
    ##  [41] "Rand40_Rib.Col." "Rand41_Rib.Col." "Rand42_Rib.Col." "Rand43_Rib.Col."
    ##  [45] "Rand44_Rib.Col." "Rand45_Rib.Col." "Rand46_Rib.Col." "Rand47_Rib.Col."
    ##  [49] "Rand48_Rib.Col." "Rand49_Rib.Col." "Rand50_Rib.Col." "Rand51_Rib.Col."
    ##  [53] "Rand52_Rib.Col." "Rand53_Rib.Col." "Rand54_Rib.Col." "Rand55_Rib.Col."
    ##  [57] "Rand56_Rib.Col." "Rand57_Rib.Col." "Rand58_Rib.Col." "Rand59_Rib.Col."
    ##  [61] "Rand60_Rib.Col." "Rand61_Rib.Col." "Rand62_Rib.Col." "Rand63_Rib.Col."
    ##  [65] "Rand64_Rib.Col." "Rand65_Rib.Col." "Rand66_Rib.Col." "Rand67_Rib.Col."
    ##  [69] "Rand68_Rib.Col." "Rand69_Rib.Col." "Rand70_Rib.Col." "Rand71_Rib.Col."
    ##  [73] "Rand72_Rib.Col." "Rand73_Rib.Col." "Rand74_Rib.Col." "Rand75_Rib.Col."
    ##  [77] "Rand76_Rib.Col." "Rand77_Rib.Col." "Rand78_Rib.Col." "Rand79_Rib.Col."
    ##  [81] "Rand80_Rib.Col." "Rand81_Rib.Col." "Rand82_Rib.Col." "Rand83_Rib.Col."
    ##  [85] "Rand84_Rib.Col." "Rand85_Rib.Col." "Rand86_Rib.Col." "Rand87_Rib.Col."
    ##  [89] "Rand88_Rib.Col." "Rand89_Rib.Col." "Rand90_Rib.Col." "Rand91_Rib.Col."
    ##  [93] "Rand92_Rib.Col." "Rand93_Rib.Col." "Rand94_Rib.Col." "Rand95_Rib.Col."
    ##  [97] "Rand96_Rib.Col." "Rand97_Rib.Col." "Rand98_Rib.Col." "Rand99_Rib.Col."
    ## [101] "Col.Int."        "Rand1_Col.Int."  "Rand2_Col.Int."  "Rand3_Col.Int." 
    ## [105] "Rand4_Col.Int."  "Rand5_Col.Int."  "Rand6_Col.Int."  "Rand7_Col.Int." 
    ## [109] "Rand8_Col.Int."  "Rand9_Col.Int."  "Rand10_Col.Int." "Rand11_Col.Int."
    ## [113] "Rand12_Col.Int." "Rand13_Col.Int." "Rand14_Col.Int." "Rand15_Col.Int."
    ## [117] "Rand16_Col.Int." "Rand17_Col.Int." "Rand18_Col.Int." "Rand19_Col.Int."
    ## [121] "Rand20_Col.Int." "Rand21_Col.Int." "Rand22_Col.Int." "Rand23_Col.Int."
    ## [125] "Rand24_Col.Int." "Rand25_Col.Int." "Rand26_Col.Int." "Rand27_Col.Int."
    ## [129] "Rand28_Col.Int." "Rand29_Col.Int." "Rand30_Col.Int." "Rand31_Col.Int."
    ## [133] "Rand32_Col.Int." "Rand33_Col.Int." "Rand34_Col.Int." "Rand35_Col.Int."
    ## [137] "Rand36_Col.Int." "Rand37_Col.Int." "Rand38_Col.Int." "Rand39_Col.Int."
    ## [141] "Rand40_Col.Int." "Rand41_Col.Int." "Rand42_Col.Int." "Rand43_Col.Int."
    ## [145] "Rand44_Col.Int." "Rand45_Col.Int." "Rand46_Col.Int." "Rand47_Col.Int."
    ## [149] "Rand48_Col.Int." "Rand49_Col.Int." "Rand50_Col.Int." "Rand51_Col.Int."
    ## [153] "Rand52_Col.Int." "Rand53_Col.Int." "Rand54_Col.Int." "Rand55_Col.Int."
    ## [157] "Rand56_Col.Int." "Rand57_Col.Int." "Rand58_Col.Int." "Rand59_Col.Int."
    ## [161] "Rand60_Col.Int." "Rand61_Col.Int." "Rand62_Col.Int." "Rand63_Col.Int."
    ## [165] "Rand64_Col.Int." "Rand65_Col.Int." "Rand66_Col.Int." "Rand67_Col.Int."
    ## [169] "Rand68_Col.Int." "Rand69_Col.Int." "Rand70_Col.Int." "Rand71_Col.Int."
    ## [173] "Rand72_Col.Int." "Rand73_Col.Int." "Rand74_Col.Int." "Rand75_Col.Int."
    ## [177] "Rand76_Col.Int." "Rand77_Col.Int." "Rand78_Col.Int." "Rand79_Col.Int."
    ## [181] "Rand80_Col.Int." "Rand81_Col.Int." "Rand82_Col.Int." "Rand83_Col.Int."
    ## [185] "Rand84_Col.Int." "Rand85_Col.Int." "Rand86_Col.Int." "Rand87_Col.Int."
    ## [189] "Rand88_Col.Int." "Rand89_Col.Int." "Rand90_Col.Int." "Rand91_Col.Int."
    ## [193] "Rand92_Col.Int." "Rand93_Col.Int." "Rand94_Col.Int." "Rand95_Col.Int."
    ## [197] "Rand96_Col.Int." "Rand97_Col.Int." "Rand98_Col.Int." "Rand99_Col.Int."

``` r
dricarf_single_outdir <- "testrun/dricARF_single"
dir.create(dricarf_single_outdir, showWarnings = FALSE, recursive = TRUE)

single_dricarf_rds <- file.path(dricarf_single_outdir, "dricARF_single.rds")
if (file.exists(single_dricarf_rds)) {
  dricARF_single <- readRDS(single_dricarf_rds)
} else {
  dricARF_single <- .silent(ARF::dricARF(
    samplesFile         = "test_data/Escherichia_coli_PRJNA1126309/riboseq/samples.tsv",
    rRNAs_fasta         = ecoli_rRNAs_fasta,
    organism            = NULL,
    gsea_sets_Collision = gsea_sets_Collision_single,
    gsea_sets_RP        = gsea_sets_RP,
    RP_proximity_df     = LO.RP_proximity_df,
    targetDir           = dricarf_single_outdir
  ))
  saveRDS(dricARF_single, single_dricarf_rds)
}
```

``` r
# Collision enrichment rows for the two interface set types
dricARF_single |>
  dplyr::filter(Description %in% c("Rib.Col.", "Col.Int.")) |>
  dplyr::select(Description, comp, RPSEA.NES, RPSEA.NES_randZ, RPSEA.padj) |>
  dplyr::arrange(Description, comp)
```

    ##   Description              comp RPSEA.NES RPSEA.NES_randZ   RPSEA.padj
    ## 1    Col.Int.        WT_vs_hrpA 1.2472603       1.3802316 0.2497502498
    ## 2    Col.Int.   WT_vs_hrpA_smrB 1.4424507       2.7437953 0.0002611024
    ## 3    Col.Int. hrpA_vs_hrpA_smrB 0.9040439      -0.1470649 1.0000000000
    ## 4    Rib.Col.        WT_vs_hrpA 1.0999605       0.7610528 0.2380952381
    ## 5    Rib.Col.   WT_vs_hrpA_smrB 1.1313962       0.8500463 0.0060511902
    ## 6    Rib.Col. hrpA_vs_hrpA_smrB 0.9658289      -0.5081943 1.0000000000

------------------------------------------------------------------------

</div>

<div id="multiple-structures-1" class="section level3">

### Multiple structures

Using two disome structures (9GFT and 9GGR) produces joint `Rib.Col.`
and `Col.Int.` sets whose positions are the union across both
structures, with fresh Rand null sets. This is more robust than a single
structure because positions present in only one structure due to
resolution artefacts or model uncertainty are still captured.

``` r
pred_rds <- "testrun/collision_sets/gsea_sets_Collision_pred.rds"
if (file.exists(pred_rds)) {
  gsea_sets_Collision_pred <- readRDS(pred_rds)
} else {
  collision_sets_pred      <- ARF::ARF_build_collision_sets(
    PDBid              = c("9GFT", "9GGR"),
    target_species     = "ec",
    target_rRNAs_fasta = ecoli_rRNAs_fasta,
    output_dir         = "testrun/collision_sets",
    set_name           = c("ec_9gft_disome", "ec_9ggr_disome"),
    overwrite          = FALSE
  )
  gsea_sets_Collision_pred <- collision_sets_pred$gsea_sets_Collision
  saveRDS(gsea_sets_Collision_pred, pred_rds)
}

# Joint sets (plain names) are what dricARF() uses; per-structure sets are also present
gsea_sets_Collision_pred |>
  dplyr::filter(!grepl("^Rand", ont)) |>
  dplyr::count(ont)
```

    ##                       ont   n
    ## 1                Col.Int.  33
    ## 2                Rib.Col. 376
    ## 3 ec_9gft_disome_Col.Int.  32
    ## 4 ec_9gft_disome_Rib.Col. 321
    ## 5 ec_9ggr_disome_Col.Int.  30
    ## 6 ec_9ggr_disome_Rib.Col. 320

``` r
hrpa_rds <- "testrun/collision_sets/gsea_sets_HrpA.rds"

if (file.exists(hrpa_rds)) {
  gsea_sets_HrpA <- readRDS(hrpa_rds)
} else {
  # Build per-structure HrpA proximity sets from the existing distance CSVs.
  # Lifts structure rRNA coordinates → canonical ec positions, keeps only the
  # HrpA column, and delegates threshold selection to dripARF_get_RP_proximity_sets.
  build_hrpa_set <- function(dist_csv, rRNA_fasta, set_name) {
    LO <- .silent(ARF::ARF_convert_Ribo3D_pos(
      source_distance_file = dist_csv,
      source_rRNAs_fasta   = rRNA_fasta,
      target_species       = "ec",
      target_rRNAs_fasta   = ecoli_rRNAs_fasta,
      source_positions     = NULL, source_sets = NULL, type = "distances"
    ))
    if (!"HrpA" %in% colnames(LO)) {
      message("No HrpA column in ", basename(dist_csv), " — skipping")
      return(NULL)
    }
    sets <- ARF::dripARF_get_RP_proximity_sets(
      RP_proximity_df = LO[, c("rRNA", "resno", "HrpA")],
      rRNAs_fasta     = ecoli_rRNAs_fasta
    )
    sets |> dplyr::mutate(
      ont = sub("^(Rand[0-9]+_)?HrpA$", paste0("\\1", set_name), ont)
    )
  }

  sets_9GFT <- build_hrpa_set(
    dist_csv   = file.path(outdir, "Ribosome.3D.9GFT.9GFT.ARF.minimum_distances.csv"),
    rRNA_fasta = file.path(outdir, "9GFT_rRNA.fasta"),
    set_name   = "ec_9gft_disome_HrpA"
  )
  sets_9GGR <- build_hrpa_set(
    dist_csv   = "testrun/collision_sets/9GGR/Ribosome.3D.9GGR.9GGR.ARF.minimum_distances.csv",
    rRNA_fasta = "testrun/collision_sets/9GGR/9GGR_rRNA.fasta",
    set_name   = "ec_9ggr_disome_HrpA"
  )

  # Joint HrpA set: already computed in gsea_sets_RP as the min-distance merge
  # across 9GFT + 9GGR (6XZA has no HrpA chains). Extract it directly.
  joint_hrpa <- gsea_sets_RP |>
    dplyr::filter(grepl("^(Rand[0-9]+_)?HrpA$", ont))

  gsea_sets_HrpA <- dplyr::bind_rows(sets_9GFT, sets_9GGR, joint_hrpa)
  saveRDS(gsea_sets_HrpA, hrpa_rds)
}

# Combined collision sets: Rib.Col. / Col.Int. + per-structure and joint HrpA
gsea_sets_Collision_pred_hrpa <- dplyr::bind_rows(gsea_sets_Collision_pred, gsea_sets_HrpA)

# Foreground set counts including HrpA
gsea_sets_Collision_pred_hrpa |>
  dplyr::filter(!grepl("^Rand", ont)) |>
  dplyr::count(ont)
```

    ##                       ont   n
    ## 1                Col.Int.  33
    ## 2                    HrpA 155
    ## 3                Rib.Col. 376
    ## 4 ec_9gft_disome_Col.Int.  32
    ## 5     ec_9gft_disome_HrpA 228
    ## 6 ec_9gft_disome_Rib.Col. 321
    ## 7 ec_9ggr_disome_Col.Int.  30
    ## 8     ec_9ggr_disome_HrpA 228
    ## 9 ec_9ggr_disome_Rib.Col. 320

``` r
dricarf_outdir <- "testrun/dricARF"
dir.create(dricarf_outdir, showWarnings = FALSE, recursive = TRUE)

dricarf_rds <- file.path(dricarf_outdir, "dricARF_results.rds")
if (file.exists(dricarf_rds)) {
  dricARF_results <- readRDS(dricarf_rds)
} else {
  dricARF_results <- .silent(ARF::dricARF(
    samplesFile         = "test_data/Escherichia_coli_PRJNA1126309/riboseq/samples.tsv",
    rRNAs_fasta         = ecoli_rRNAs_fasta,
    organism            = NULL,
    gsea_sets_Collision = gsea_sets_Collision_pred_hrpa,
    gsea_sets_RP        = gsea_sets_RP,
    RP_proximity_df     = LO.RP_proximity_df,
    targetDir           = dricarf_outdir
  ))
  saveRDS(dricARF_results, dricarf_rds)
}
```

``` r
# Collision enrichment rows for the two interface set types
dricARF_results |>
  dplyr::filter(Description %in% c("Rib.Col.", "Col.Int.")) |>
  dplyr::select(Description, comp, RPSEA.NES, RPSEA.NES_randZ, RPSEA.padj) |>
  dplyr::arrange(Description, comp)
```

    ##   Description              comp RPSEA.NES RPSEA.NES_randZ   RPSEA.padj
    ## 1    Col.Int.        WT_vs_hrpA 1.2523655       0.9639607 1.828172e-01
    ## 2    Col.Int.   WT_vs_hrpA_smrB 1.4439905       2.0411498 3.414142e-04
    ## 3    Col.Int. hrpA_vs_hrpA_smrB 0.9099887      -0.1334778 1.000000e+00
    ## 4    Rib.Col.        WT_vs_hrpA 1.2362515       1.8319687 4.305975e-05
    ## 5    Rib.Col.   WT_vs_hrpA_smrB 1.1284659       0.8905083 4.722791e-03
    ## 6    Rib.Col. hrpA_vs_hrpA_smrB 0.9736477      -0.4418094 1.000000e+00

``` r
# dricARF right-panel style (ES2 vs -log10(padj), quadrant backgrounds).
# No ORA encoding. Collision sets overlaid as shape=10 (circle+cross).
# RP sets with ES2>1 and padj<0.05 in WT comparisons labelled at 5pt.
# Sized for 90% A4 width × ~12.5% A4 height; all comparisons side-by-side.

target_comps <- unique(dricARF_results$comp)
plot_df      <- dricARF_results
simple_df    <- ARF::dripARF_simplify_results(plot_df)

set_colors <- c(
  "Rib.Col."                 = "#d73027",
  "Col.Int."                 = "#4575b4",
  "ec_9gft_disome_Rib.Col."  = "#fc8d59",
  "ec_9gft_disome_Col.Int."  = "#74add1",
  "ec_9ggr_disome_Rib.Col."  = "#fdae61",
  "ec_9ggr_disome_Col.Int."  = "#abd9e9",
  "HrpA"                     = "#7b3294",
  "ec_9gft_disome_HrpA"      = "#c2a5cf",
  "ec_9ggr_disome_HrpA"      = "#a6dba0"
)

rp_df   <- simple_df |> dplyr::filter(!Description %in% names(set_colors))
high_df <- simple_df |> dplyr::filter( Description %in% names(set_colors))

# [CUT: RP labels — commented out pending review of which RPs to highlight]
# wt_comps <- target_comps[grepl("^WT_", target_comps)]
# label_df <- rp_df |> dplyr::filter(comp %in% wt_comps, ES2 > 1, RPSEA.padj < 0.05)

drip_cols <- c("#ECCBAE", "#046C9A", "#D69C4E", "#ABDDDE", "#000000")
y_thr     <- -log10(0.05)
rect_df   <- data.frame(comp = target_comps)

# Split collision-set overlay by shape group
rib_df  <- high_df |> dplyr::filter(grepl("Rib\\.Col\\.", Description))
col_df  <- high_df |> dplyr::filter(grepl("Col\\.Int\\.", Description))
hrpa_df <- high_df |> dplyr::filter(grepl("HrpA",         Description))

g_hrpa <- ggplot2::ggplot(rp_df, ggplot2::aes(x = ES2, y = -log10(RPSEA.padj))) +
  # Quadrant background colours (matches dricARF right panel)
  ggplot2::geom_rect(data = rect_df, inherit.aes = FALSE,
    ggplot2::aes(xmin =    1, xmax =  Inf, ymin = y_thr, ymax =  Inf), alpha = 0.10, fill = "green") +
  ggplot2::geom_rect(data = rect_df, inherit.aes = FALSE,
    ggplot2::aes(xmin = -Inf, xmax =    1, ymin = y_thr, ymax =  Inf), alpha = 0.10, fill = "red") +
  ggplot2::geom_rect(data = rect_df, inherit.aes = FALSE,
    ggplot2::aes(xmin = -Inf, xmax =    1, ymin = -Inf,  ymax = y_thr), alpha = 0.30, fill = "firebrick") +
  ggplot2::geom_rect(data = rect_df, inherit.aes = FALSE,
    ggplot2::aes(xmin =    1, xmax =  Inf, ymin = -Inf,  ymax = y_thr), alpha = 0.30, fill = "darkolivegreen3") +
  # Reference lines
  ggplot2::geom_hline(yintercept = y_thr, linetype = "dashed", col = drip_cols[5]) +
  ggplot2::geom_vline(xintercept = 1,     linetype = "dashed", col = drip_cols[5]) +
  ggplot2::geom_vline(xintercept = 0,                          col = drip_cols[5]) +
  ggplot2::facet_grid(. ~ comp, scales = "free",
    labeller = ggplot2::labeller(comp = ggplot2::label_wrap_gen(25))) +
  # All RP sets as diamonds (single colour, no ORA)
  ggplot2::geom_point(shape = 18, col = drip_cols[2], size = 1, alpha = 0.5) +
  # Rib.Col.: circle dot (20) + circle+plus (10) — dricARF default
  ggplot2::geom_point(data = rib_df,
    ggplot2::aes(x = ES2, y = -log10(RPSEA.padj), col = Description),
    inherit.aes = FALSE, alpha = 0.5, size = 1, shape = 20) +
  ggplot2::geom_point(data = rib_df,
    ggplot2::aes(x = ES2, y = -log10(RPSEA.padj), col = Description),
    inherit.aes = FALSE, size = 2, shape = 10) +
  # Col.Int.: small diamond (18) + diamond+plus (9)
  ggplot2::geom_point(data = col_df,
    ggplot2::aes(x = ES2, y = -log10(RPSEA.padj), col = Description),
    inherit.aes = FALSE, alpha = 0.5, size = 1, shape = 18) +
  ggplot2::geom_point(data = col_df,
    ggplot2::aes(x = ES2, y = -log10(RPSEA.padj), col = Description),
    inherit.aes = FALSE, size = 2, shape = 9) +
  # HrpA: filled triangle (17) + Star-of-David (11)
  ggplot2::geom_point(data = hrpa_df,
    ggplot2::aes(x = ES2, y = -log10(RPSEA.padj), col = Description),
    inherit.aes = FALSE, alpha = 0.5, size = 1, shape = 17) +
  ggplot2::geom_point(data = hrpa_df,
    ggplot2::aes(x = ES2, y = -log10(RPSEA.padj), col = Description),
    inherit.aes = FALSE, size = 2, shape = 11) +
  # [CUT: RP labels — commented out pending review of which RPs to highlight]
  # ggrepel::geom_text_repel(
  #   data        = label_df,
  #   ggplot2::aes(label = Description),
  #   inherit.aes = TRUE, col = "black",
  #   size = 1.76, force = 3, max.overlaps = 100, min.segment.length = 0
  # ) +
  ggplot2::scale_color_manual(values = set_colors, name = NULL) +
  ggplot2::guides(col = ggplot2::guide_legend(ncol = 1)) +
  ggplot2::theme_bw() +
  ggplot2::theme(
    text              = ggplot2::element_text(size = 6),
    axis.text         = ggplot2::element_text(size = 6),
    axis.title        = ggplot2::element_text(size = 6),
    strip.text        = ggplot2::element_text(size = 6),
    legend.text       = ggplot2::element_text(size = 6),
    legend.position   = "right",
    legend.key.width  = ggplot2::unit(3, "pt"),
    legend.key.height = ggplot2::unit(10, "pt"),
    legend.margin     = ggplot2::margin(0, 0, 0, 0),
    plot.margin       = ggplot2::margin(0.05, 0.1, 0.05, 0.05, "cm")
  ) +
  ggplot2::xlab("Enrichment Score 2 (NES->Z-score within random sets)") +
  ggplot2::ylab(expression(-log[10](RPSEA~padj))) +
  ggplot2::ggtitle("dricARF: E. coli HrpA and SmrB depletion")

print(g_hrpa)
```

<img
src="figures/ARF_collision_sets/78dcca8a24fe9aafe26eba3f48ec3bab1c9b6e6d.png"
width="720" />

``` r
ggplot2::ggsave(
  filename = file.path(dricarf_outdir, "dricARF_ecoli_hrpA_plot.pdf"),
  plot     = g_hrpa,
  width    = 7.5, height = 1.875
)
```

------------------------------------------------------------------------

</div>

</div>

<div id="preparing-your-inputs" class="section level2">

## Preparing your inputs

<div id="choosing-a-pdb-structure" class="section level3">

### Choosing a PDB structure

The structure should be a **near-complete ribosome complex** in `.cif`
format. Search [RCSB PDB](https://www.rcsb.org/) for `70S ribosome` or
`80S ribosome` with your organism of interest. Structures with
resolution \< 3 Å are preferred for the 3D-proximity step.

Pass the four-letter PDB ID to `ARF_build_collision_sets()` or
`ARF_run_SASA()` and files are downloaded automatically. To reuse a
local file, pass its path as `PDB_file`.

</div>

<div id="rrna-pairing-auto-detect-vs.-manual" class="section level3">

### rRNA pairing (auto-detect vs. manual)

By default (`rRNA_pairs = NULL`) the pipeline calls `auto_pair_rRNAs()`
to pair structure rRNAs with reference rRNAs automatically: each source
sequence is globally aligned against every target sequence and the
best-scoring match is selected. This works reliably when the rRNAs
differ in length (5S ≈ 120 nt, 16S/18S ≈ 1500 nt, 23S/25S/28S ≈ 2900
nt), because global alignment score is an unambiguous discriminator.

To override, supply `rRNA_pairs` explicitly as a list of two-element
character vectors:

    list(
      c("<name in structure FASTA after prefixing>", "<name in reference FASTA>"),
      ...
    )

The first element must match (after `target_species`-prefixing) a
`names(rRNA_seqs)` entry from `ARF_parse_structure_fasta()`. The second
element must match a sequence header in `target_rRNAs_fasta`.

</div>

<div id="the-conversion-table" class="section level3">

### The conversion table

The conversion table maps auth chain IDs to RP names. It is derived from
the PDB FASTA automatically by `ARF_parse_structure_fasta()`. Its
columns are:

| Column     | Description                                             |
|------------|---------------------------------------------------------|
| `names`    | Full FASTA header                                       |
| `ID`       | First pipe-delimited field (e.g. `9GFT_A`)              |
| `chainID`  | Auth chain ID (comma-separated for multi-chain entries) |
| `RP_name`  | Raw protein name from the header                        |
| `RP_new`   | Cleaned RP name (spaces replaced with underscores)      |
| `organism` | Organism string from the header                         |

If your structure has non-standard FASTA headers, you may need to supply
the conversion table manually instead of using
`ARF_parse_structure_fasta()`.

------------------------------------------------------------------------

</div>

</div>

<div id="function-reference" class="section level2">

## Function reference

<div id="arf_build_collision_sets" class="section level3">

### `ARF_build_collision_sets()`

One-call wrapper for the full pipeline. Downloads the structure,
computes SASA, parses the FASTA, builds SASA candidates, and generates
both Rib.Col. and Col.Int. gene sets. Returns a named list;
`$gsea_sets_Collision` is the combined set ready for `dricARF()`.

``` r
ARF_build_collision_sets(
  PDBid,
  target_species,
  target_rRNAs_fasta,
  rRNA_pairs           = NULL,
  PDB_file             = NULL,
  fasta_file           = NULL,
  output_dir           = getwd(),
  set_name             = NULL,
  overwrite            = FALSE,
  algorithm            = "LeeRichards",
  probe_radius         = 10,
  n_slices             = 20L,
  n_points             = 1000L,
  n_threads            = 1L,
  model                = NULL,
  polymer_type         = "ALL",
  include_hydrogen     = FALSE,
  zero_tolerance       = 1e-8,
  precision            = 4L,
  select_fn            = function(x) as.numeric(scale(x)) > 1.64,  # see ARF_build_SASA_candidates()
  duplication_resolve  = min,
  n_copies             = 2L,   # 2L = disome cross-ribosome distances; 1L = monosome RP-proximity
  envname              = getOption("ARF.python.envname", "sasa-python"),
  env_type             = getOption("ARF.python.env_type", "virtualenv"),
  python_version       = "3.11",
  force                = FALSE
)
```

------------------------------------------------------------------------

</div>

<div id="arf_download_structure_files" class="section level3">

### `ARF_download_structure_files()`

Downloads the PDB mmCIF and FASTA files for a given PDB entry. Returns a
named list with `PDB_file` and `fasta_file` (resolved paths). If paths
are already supplied, validates they exist without downloading.

``` r
ARF_download_structure_files(
  PDBid,
  PDB_file           = NULL,      # path to existing .cif, or NULL to download
  fasta_file         = NULL,      # path to existing .fasta, or NULL to download
  download_directory = getwd()    # where to save downloaded files
)
```

------------------------------------------------------------------------

</div>

<div id="arf_run_sasa" class="section level3">

### `ARF_run_SASA()`

Calls `ARF_download_structure_files()` internally, then configures the
Python environment and runs the SASA calculation. Returns a list with
`annotations` (data.frame of residue-level SASA), `PDB_file`, and
`fasta_file`.

``` r
ARF_run_SASA(
  PDBid,
  PDB_file           = NULL,
  rRNAs_file         = NULL,
  download_directory = getwd(),
  output_file        = NULL,        # path for the SASA .tsv; NULL → tempfile
  overwrite          = FALSE,
  algorithm          = "LeeRichards",
  probe_radius       = 10,          # Å; large value for interface detection
  n_slices           = 20L,
  n_points           = 1000L,
  n_threads          = 1L,
  model              = NULL,        # NULL → first model
  polymer_type       = "ALL",
  include_hydrogen   = FALSE,
  zero_tolerance     = 1e-8,
  precision          = 4L,
  envname            = getOption("ARF.python.envname", "sasa-python"),
  env_type           = getOption("ARF.python.env_type", "virtualenv"),
  python_version     = "3.11",
  force              = FALSE        # TRUE to rebuild the Python env
)
```

------------------------------------------------------------------------

</div>

<div id="arf_parse_structure_fasta" class="section level3">

### `ARF_parse_structure_fasta()`

Parses a RCSB-format PDB FASTA file into a conversion table and rRNA
`BStringSet`. Optionally writes the rRNA sequences to a FASTA file.

``` r
ARF_parse_structure_fasta(
  fasta_file,
  target_species,
  rRNAs_output_file = NULL    # path to write rRNA FASTA; NULL to skip
)
```

------------------------------------------------------------------------

</div>

<div id="arf_build_sasa_candidates" class="section level3">

### `ARF_build_SASA_candidates()`

Reads the cleaned SASA `.tsv`, filters to rRNA chains, computes
per-residue differential SASA (max − min across chains), and applies
`select_fn` to decide which positions are retained as Rib.Col.
candidates. Returns a `data.frame` used by the set-building functions.

``` r
ARF_build_SASA_candidates(
  output_file,       # path to cleaned SASA .tsv
  rRNAs,             # character vector of rRNA names without species prefix
  target_species,    # two-letter species prefix
  # select_fn: function(x) → logical vector. x is the sasa_A2_diff vector
  # (all non-NA positions). Return TRUE to keep a position. Examples:
  select_fn = function(x) as.numeric(scale(x)) > 1.64,       # default: z-score > 1.64
  # select_fn = function(x) x > quantile(x, 0.90, na.rm = TRUE),  # top 10%
  # select_fn = function(x) {                                       # log z-score, zeros excluded
  #   pos <- x > 0; z <- rep(NA_real_, length(x))
  #   z[pos] <- as.numeric(scale(log(x[pos]))); !is.na(z) & z > 1.64
  # }
)
```

------------------------------------------------------------------------

</div>

<div id="dricarf_build_sasa_set" class="section level3">

### `dricARF_build_SASA_set()`

Generates **Rib.Col.** gene sets from SASA burial data, aligned to
reference rRNA coordinates using the rRNA pairs and FASTA files.

``` r
dricARF_build_SASA_set(
  sasa_df,                    # output of ARF_build_SASA_candidates()
  rRNAs_file,                 # path to the rRNA FASTA (from Step 1)
  target_rRNAs_fasta,         # path to reference genome rRNA FASTA
  rRNA_pairs = NULL           # auto-detected; supply to override
)
```

------------------------------------------------------------------------

</div>

<div id="arf_build_colint_set" class="section level3">

### `ARF_build_ColInt_set()`

Generates **Col.Int.** gene sets from 3D proximity data. Writes
intermediate distance files to `out_prefix_*.csv`.

``` r
ARF_build_ColInt_set(
  rRNAs_file,
  PDB_file,
  conversion_table,
  PDBid,
  out_prefix,               # file-path prefix for intermediate outputs
  rRNAs,                    # character vector: paste(target_species, rRNAs, sep="_")
  duplication_resolve,      # function: min / max / mean
  target_species,
  target_rRNAs_fasta,
  rRNA_pairs = NULL,        # auto-detected; supply to override
  n_copies   = 2L           # 2L = disome cross-ribosome distances; 1L = monosome RP-proximity
)
```

------------------------------------------------------------------------

</div>

</div>

<div id="output-format" class="section level2">

## Output format

All set-building functions return (or contribute to) a `data.frame` with
two columns:

| Column | Type      | Example             | Description        |
|--------|-----------|---------------------|--------------------|
| `ont`  | character | `"Rib.Col."`        | Gene set name      |
| `gene` | character | `"ec_23S_rRNA_145"` | Residue identifier |

**Set name prefixes:**

| Prefix | Type | Meaning |
|----|----|----|
| `Rib.Col.` | Real | SASA-burial interface |
| `Col.Int.` | Real | 3D-proximity interface |
| `Rand1_Rib.Col.`, `Rand2_Rib.Col.`, … | Null | Randomised Rib.Col. sets |
| `Rand1_Col.Int.`, `Rand2_Col.Int.`, … | Null | Randomised Col.Int. sets |
| `{name}_Rib.Col.`, `{name}_Col.Int.` | Real | Per-structure sets when `set_name` is supplied |
| `Rand1_{name}_Rib.Col.`, … | Null | Per-structure randomised sets |

**Gene identifiers** follow the pattern
`{target_species}_{rRNA_molecule}_{position}`, e.g. `ec_23S_rRNA_145`.
Positions are expressed in reference rRNA coordinates (aligned via the
rRNA pairs).

------------------------------------------------------------------------

</div>

<div id="key-parameters" class="section level2">

## Key parameters

<div id="n_copies" class="section level3">

### `n_copies`

Controls whether Col.Int. is computed from a disome (`2L`, default) or a
monosome (`1L`).

With `n_copies = 2L` the pipeline expects the structure to contain two
ribosome copies. Chains are separated automatically by k-means
clustering of chain centroids; no manual annotation is needed.
Cross-ribosome distances (rRNA N1 → RP Cα + rRNA N1 of the other copy)
are used, calibrated against within-copy RP distances. This is the
methodologically correct approach for Col.Int.

With `n_copies = 1L` the pipeline treats the structure as a monosome and
measures distances between rRNA nucleotides and ribosomal proteins
within the same complex. This is an approximation and is provided for
cases where only a monosome structure is available.

------------------------------------------------------------------------

</div>

<div id="probe_radius" class="section level3">

### `probe_radius`

Controls the SASA probe size. The default of **10 Å** is intentionally
large — it detects the gross interface footprint rather than the
water-accessible surface. Use `1.4` (water probe) only if you want
classical SASA values for comparison.

</div>

<div id="polymer_type" class="section level3">

### `polymer_type`

`"ALL"` (default) includes protein and RNA chains. Use `"DNA"` or
`"RNA"` to restrict, but for interface analysis you almost always want
`"ALL"`.

</div>

<div id="duplication_resolve" class="section level3">

### `duplication_resolve`

When an RP has multiple chains in the structure, this function merges
the per-chain distances into a single value. `min` (the default) reports
the closest contact, which gives the most sensitive detection. Use
`mean` for a more conservative estimate.

------------------------------------------------------------------------

</div>

</div>

<div id="tips-and-troubleshooting" class="section level2">

## Tips and troubleshooting

<div id="python-environment-issues" class="section level3">

### Python environment issues

If the SASA calculation fails with a Python import error, verify the
environment:

``` r
ARF::check_sasa_python()
```

To rebuild the environment from scratch (re-downloads Python and
reinstalls packages):

``` r
ARF::configure_sasa_python(force = TRUE)
```

</div>

<div id="fasta-header-parsing" class="section level3">

### FASTA header parsing

`ARF_parse_structure_fasta()` assumes RCSB-standard FASTA headers in the
format:

    >PDBid_ChainID|Chain(s) auth A|ribosomal protein L1|Escherichia coli

Non-standard headers (from AlphaFold structures, for example) may
require building the conversion table manually.

</div>

<div id="slow-sasa-calculation" class="section level3">

### Slow SASA calculation

The main bottleneck is the FreeSASA Python call. For a full 70S ribosome
with `probe_radius = 10`, this can take several minutes. Reduce
`n_points` to `100`–`500` for a quick exploratory run; the default of
`1000` gives publication-quality values.

</div>

<div id="empty-gene-sets" class="section level3">

### Empty gene sets

If `dricARF_build_SASA_set()` returns an empty table:

1.  If using auto-detection, check the pairing messages printed by
    `auto_pair_rRNAs()`. If a pair is wrong, supply `rRNA_pairs`
    explicitly. If supplying manually, check that names match
    `names(rRNA_seqs)` and headers in `target_rRNAs_fasta` exactly
    (case-sensitive).
2.  Verify that the SASA `.tsv` contains rows for the expected chain
    IDs.
3.  Run `ARF_build_SASA_candidates()` and inspect `sasa_df` before
    proceeding.

</div>

<div id="reproducibility" class="section level3">

### Reproducibility

SASA values can vary slightly between runs with different `n_points` or
`n_slices`. For publication-quality results, fix these and set
`overwrite = FALSE` so the same `.tsv` is reused on subsequent runs.

------------------------------------------------------------------------

</div>

</div>

<div id="session-info" class="section level2">

## Session info

    ## R version 4.2.3 (2023-03-15)
    ## Platform: x86_64-apple-darwin13.4.0 (64-bit)
    ## Running under: macOS 26.6.2
    ## 
    ## Matrix products: default
    ## BLAS/LAPACK: /Users/f.alkan-2/micromamba/envs/r4.2/lib/libmkl_rt.2.dylib
    ## 
    ## locale:
    ## [1] en_GB.UTF-8/en_GB.UTF-8/en_GB.UTF-8/C/en_GB.UTF-8/en_GB.UTF-8
    ## 
    ## attached base packages:
    ## [1] stats     graphics  grDevices utils     datasets  methods   base     
    ## 
    ## other attached packages:
    ## [1] ARF_3.0.0        testthat_3.2.1.1
    ## 
    ## loaded via a namespace (and not attached):
    ##   [1] reticulate_1.38.0           tidyselect_1.2.1           
    ##   [3] RSQLite_2.3.4               AnnotationDbi_1.60.0       
    ##   [5] htmlwidgets_1.6.4           grid_4.2.3                 
    ##   [7] BiocParallel_1.32.5         devtools_2.4.5             
    ##   [9] scatterpie_0.2.3            ScaledMatrix_1.6.0         
    ##  [11] ragg_1.3.2                  codetools_0.2-20           
    ##  [13] miniUI_0.1.1.1              withr_3.0.3                
    ##  [15] colorspace_2.1-0            GOSemSim_2.24.0            
    ##  [17] Biobase_2.58.0              highr_0.11                 
    ##  [19] knitr_1.47                  rstudioapi_0.16.0          
    ##  [21] stats4_4.2.3                SingleCellExperiment_1.20.0
    ##  [23] DOSE_3.24.0                 labeling_0.4.3             
    ##  [25] MatrixGenerics_1.10.0       GenomeInfoDbData_1.2.9     
    ##  [27] polyclip_1.10-6             bit64_4.0.5                
    ##  [29] farver_2.1.2                rhdf5_2.42.0               
    ##  [31] rprojroot_2.1.1             downloader_0.4             
    ##  [33] vctrs_0.6.5                 treeio_1.22.0              
    ##  [35] generics_0.1.4              gson_0.1.0                 
    ##  [37] xfun_0.45                   R6_2.6.1                   
    ##  [39] doParallel_1.0.17           GenomeInfoDb_1.34.9        
    ##  [41] clue_0.3-66                 graphlayouts_1.1.0         
    ##  [43] rsvd_1.0.5                  locfit_1.5-9.9             
    ##  [45] rhdf5filters_1.10.0         bitops_1.0-7               
    ##  [47] cachem_1.1.0                fgsea_1.24.0               
    ##  [49] gridGraphics_0.5-1          DelayedArray_0.24.0        
    ##  [51] vroom_1.6.5                 promises_1.3.0             
    ##  [53] scales_1.4.0                ggraph_2.1.0               
    ##  [55] enrichplot_1.18.0           gtable_0.3.6               
    ##  [57] beachmat_2.14.0             tidygraph_1.3.0            
    ##  [59] S7_0.2.2                    rlang_1.1.4                
    ##  [61] genefilter_1.80.0           systemfonts_1.1.0          
    ##  [63] GlobalOptions_0.1.2         splines_4.2.3              
    ##  [65] lazyeval_0.2.2              dichromat_2.0-1            
    ##  [67] yaml_2.3.8                  reshape2_1.4.4             
    ##  [69] httpuv_1.6.15               qvalue_2.30.0              
    ##  [71] clusterProfiler_4.6.0       tools_4.2.3                
    ##  [73] usethis_2.2.3               ggplotify_0.1.2            
    ##  [75] ggplot2_4.0.4               ellipsis_0.3.2             
    ##  [77] jquerylib_0.1.4             RColorBrewer_1.1-3         
    ##  [79] BiocGenerics_0.44.0         sessioninfo_1.2.2          
    ##  [81] Rcpp_1.0.12                 bio3d_2.4-4                
    ##  [83] plyr_1.8.9                  sparseMatrixStats_1.10.0   
    ##  [85] zlibbioc_1.44.0             purrr_1.0.2                
    ##  [87] RCurl_1.98-1.14             GetoptLong_1.1.1           
    ##  [89] viridis_0.6.5               cowplot_1.2.0              
    ##  [91] urlchecker_1.0.1            S4Vectors_0.36.0           
    ##  [93] SummarizedExperiment_1.28.0 ggrepel_0.9.5              
    ##  [95] cluster_2.1.6               fs_1.6.4                   
    ##  [97] magrittr_2.0.3              data.table_1.15.4          
    ##  [99] circlize_0.4.18             matrixStats_1.3.0          
    ## [101] pkgload_1.3.4               hms_1.1.4                  
    ## [103] patchwork_1.2.0             mime_0.12                  
    ## [105] evaluate_0.24.0             GSVA_1.46.0                
    ## [107] xtable_1.8-4                HDO.db_0.99.1              
    ## [109] XML_3.99-0.17               IRanges_2.32.0             
    ## [111] gridExtra_2.3               shape_1.4.6.1              
    ## [113] compiler_4.2.3              tibble_3.2.1               
    ## [115] crayon_1.5.3                shadowtext_0.1.3           
    ## [117] htmltools_0.5.8.1           ggfun_0.1.5                
    ## [119] later_1.3.2                 tzdb_0.4.0                 
    ## [121] tidyr_1.3.1                 geneplotter_1.76.0         
    ## [123] aplot_0.2.3                 DBI_1.2.3                  
    ## [125] tweenr_2.0.3                ComplexHeatmap_2.14.0      
    ## [127] MASS_7.3-60.0.1             Matrix_1.6-5               
    ## [129] readr_2.1.5                 wesanderson_0.3.7          
    ## [131] brio_1.1.5                  cli_3.6.3                  
    ## [133] parallel_4.2.3              igraph_2.0.3               
    ## [135] GenomicRanges_1.50.0        pkgconfig_2.0.3            
    ## [137] msa_1.30.0                  foreach_1.5.2              
    ## [139] ggtree_3.6.0                annotate_1.76.0            
    ## [141] bslib_0.7.0                 XVector_0.38.0             
    ## [143] yulab.utils_0.1.4           stringr_1.6.0              
    ## [145] digest_0.6.36               graph_1.76.0               
    ## [147] Biostrings_2.66.0           rmarkdown_2.27             
    ## [149] fastmatch_1.1-4             tidytree_0.4.6             
    ## [151] DelayedMatrixStats_1.20.0   GSEABase_1.60.0            
    ## [153] shiny_1.8.1.1               rjson_0.2.21               
    ## [155] lifecycle_1.0.5             nlme_3.1-165               
    ## [157] jsonlite_1.8.8              Rhdf5lib_1.20.0            
    ## [159] limma_3.54.0                desc_1.4.3                 
    ## [161] viridisLite_0.4.3           pillar_1.11.1              
    ## [163] lattice_0.22-6              KEGGREST_1.38.0            
    ## [165] fastmap_1.2.0               httr_1.4.7                 
    ## [167] pkgbuild_1.4.4              survival_3.7-0             
    ## [169] GO.db_3.16.0                glue_1.7.0                 
    ## [171] remotes_2.5.0               png_0.1-8                  
    ## [173] iterators_1.0.14            bit_4.0.5                  
    ## [175] HDF5Array_1.26.0            ggforce_0.4.2              
    ## [177] stringi_1.8.4               sass_0.4.9                 
    ## [179] profvis_0.3.8               blob_1.2.4                 
    ## [181] textshaping_0.4.0           BiocSingular_1.14.0        
    ## [183] DESeq2_1.38.0               memoise_2.0.1              
    ## [185] dplyr_1.1.4                 irlba_2.3.5.1              
    ## [187] ape_5.8

</div>

</div>

</div>

</div>
