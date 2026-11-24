<div class="container-fluid main-container">

<div class="row">

<div class="col-xs-12 col-sm-4 col-md-3">

<div id="TOC" class="tocify">

</div>

</div>

<div class="toc-content col-xs-12 col-sm-8 col-md-9">

<div id="header">

# Analysis of Ribosomal rRNA Fragments (ARF) — Use Cases

</div>

``` r
# Load ARF from the cloned repository (working directory = repo root)
if (requireNamespace("devtools", quietly = TRUE)) {
  devtools::load_all(".")
} else {
  library(ARF)
}

.silent <- function(x) { .val <- NULL; invisible(capture.output(.val <- x)); .val }
```

``` r
for (d in c(
  "testrun/mouse_drip",
  "testrun/mouse_dric",
  "testrun/ecoli",
  "testrun/ecoli/dricARF",
  "testrun/arabidopsis",
  "testrun/arabidopsis/dripARF",
  "testrun/arabidopsis/dricARF"
)) dir.create(d, showWarnings = FALSE, recursive = TRUE)
```

This notebook provides working use-case examples for the **ARF**
pipeline. All paths are relative to the repository root.

------------------------------------------------------------------------

<div id="path-1-built-in-organism-mouse" class="section level1">

# Path 1 — Built-in organism (mouse)

The repository includes mouse Ribo-seq test data aligned to the built-in
mouse rRNA sequences. No PDB download or custom structural setup is
needed.

> **Custom FASTA with a preset organism:** if you supply
> `organism = "mm"` (or `"hs"` / `"sc"`) but your `rRNAs_fasta` has
> sequence names that differ from the bundled preset — for example a
> custom ENSEMBL-derived FASTA — ARF detects the mismatch and lifts the
> preset coordinate data to your FASTA automatically via ClustalW
> alignment. An informational message is printed; no extra parameters
> are required. Supply `rRNA_pairs` only if you want to override the
> automatic pairing.

``` r
dripARF_results <- .silent(ARF::dripARF(
  samplesFile    = "test_data/Rpl10aRps25Rpl22_samples_mouse.tsv",
  rRNAs_fasta    = "rRNAs/mouse_rRNAs.fa",
  organism       = "mm",
  compare        = "group",
  comparisons    = list(c("uL1_FLAG", "uL1_Total")),
  QCplot         = TRUE,
  ssRPSEAplots   = FALSE,
  targetDir      = "testrun/mouse_drip"
))
```

<img
src="figures/ARF_use_cases/8f0c96f997305d9607fa8aabb8adc2a2b2a23ed9.png"
width="672" /><img
src="figures/ARF_use_cases/ade715a7cfa44b80a9dfb9d37c455503898c6292.png"
width="672" /><img
src="figures/ARF_use_cases/27b77f2be081f0f590bcfa3ae1c96a0ca153c779.png"
width="672" /><img
src="figures/ARF_use_cases/66ec9db2350ad744a5f049b7f259f67998092539.png"
width="672" />

``` r
head(dripARF_results[, c("comp","Description","RPSEA.NES","RPSEA.NES_randZ","RPSEA.padj","ORA.padj")])
```

    ##                    comp Description RPSEA.NES RPSEA.NES_randZ   RPSEA.padj
    ## 1 uL1_FLAG_vs_uL1_Total        uL11  1.643371        1.860226 1.333333e-09
    ## 2 uL1_FLAG_vs_uL1_Total        uL10  1.601426        2.043410 1.333333e-09
    ## 3 uL1_FLAG_vs_uL1_Total         uL1  1.505594        1.691145 1.333333e-09
    ## 4 uL1_FLAG_vs_uL1_Total        eL15  1.427292        2.680698 1.333333e-09
    ## 5 uL1_FLAG_vs_uL1_Total        eL40  1.426789        2.218882 1.333333e-09
    ## 6 uL1_FLAG_vs_uL1_Total   uL16.like  1.363976        2.608559 1.333333e-09
    ##       ORA.padj
    ## 1 1.580057e-07
    ## 2 5.247218e-17
    ## 3 2.935204e-04
    ## 4 1.940707e-01
    ## 5 2.848962e-05
    ## 6 1.000000e+00

``` r
dricARF_results <- .silent(ARF::dricARF(
  samplesFile  = "test_data/Rpl10aRps25Rpl22_samples_mouse.tsv",
  rRNAs_fasta  = "rRNAs/mouse_rRNAs.fa",
  organism     = "mm",
  compare      = "group",
  comparisons  = list(c("uL1_FLAG", "uL1_Total")),
  QCplot       = FALSE,
  ssRPSEAplots = FALSE,
  targetDir    = "testrun/mouse_dric"
))
```

<img
src="figures/ARF_use_cases/d93de793b863135748972fd1b15e6fb90c88cb0a.png"
width="672" /><img
src="figures/ARF_use_cases/00349a67c54a0ba5e026ce77f292fda8ebde6d47.png"
width="672" />

``` r
head(dricARF_results[, c("comp","Description","RPSEA.NES","RPSEA.NES_randZ","RPSEA.padj","ORA.padj")])
```

    ##                    comp Description RPSEA.NES RPSEA.NES_randZ   RPSEA.padj
    ## 1 uL1_FLAG_vs_uL1_Total        uL11  1.647435        1.860226 1.483333e-09
    ## 2 uL1_FLAG_vs_uL1_Total        uL10  1.602323        2.043410 1.483333e-09
    ## 3 uL1_FLAG_vs_uL1_Total         uL1  1.505497        1.691145 1.483333e-09
    ## 4 uL1_FLAG_vs_uL1_Total        eL40  1.428544        2.218882 1.483333e-09
    ## 5 uL1_FLAG_vs_uL1_Total        eL15  1.427992        2.680698 1.483333e-09
    ## 6 uL1_FLAG_vs_uL1_Total   uL16.like  1.364645        2.608559 1.483333e-09
    ##       ORA.padj
    ## 1 1.757814e-07
    ## 2 5.837530e-17
    ## 3 3.265415e-04
    ## 4 3.169470e-05
    ## 5 2.159036e-01
    ## 6 1.000000e+00

------------------------------------------------------------------------

</div>

<div id="path-2-preset-organism-custom-rrna-fasta"
class="section level1">

# Path 2 — Preset organism, custom rRNA FASTA

If your Ribo-seq reads were aligned to a custom rRNA FASTA (e.g. an
ENSEMBL-derived file with different sequence names from the built-in
preset), pass it via `rRNAs_fasta`. ARF detects the name mismatch
automatically and lifts all structural coordinates to your FASTA via
ClustalW alignment — no extra parameters are needed.

``` r
# Replace with the path to your own rRNA FASTA
my_rRNAs_fasta <- "path/to/my_custom_rRNAs.fa"

dripARF_results <- ARF::dripARF(
  samplesFile  = "test_data/Rpl10aRps25Rpl22_samples_mouse.tsv",
  rRNAs_fasta  = my_rRNAs_fasta,
  organism     = "mm",
  compare      = "group",
  comparisons  = list(c("uL1_FLAG", "uL1_Total")),
  QCplot       = FALSE,
  ssRPSEAplots = FALSE,
  targetDir    = "testrun/mouse_drip_custom_fasta"
)
```

The same applies to `dricARF()` — supply the same custom FASTA and the
preset collision sets are lifted automatically.

------------------------------------------------------------------------

> To check whether a PDB structure is in the ARF database, call
> `ARF_check_organism()` with any non-preset code
> (e.g. `ARF_check_organism("other")`): it prints all supported PDB IDs
> grouped by species. If your structure is listed, follow Path 3a —
> otherwise follow Path 3b.

</div>

<div id="path-3a-custom-organism-pdb-in-arf-database-e.-coli"
class="section level1">

# Path 3a — Custom organism, PDB in ARF database (E. coli)

When the PDB ID is already in the ARF structural database (e.g. 6XZA for
*E. coli*), no manual chain mapping is needed. The steps below download
the PDB file (~50 MB), compute RP–rRNA distances, and generate GSEA sets
ready for analysis.

``` r
ecoli_outdir <- "testrun/ecoli"
dir.create(ecoli_outdir, showWarnings = FALSE, recursive = TRUE)
```

<div id="computing-rprrna-distances-arf_parse_pdb_ribosome"
class="section level2">

## Computing RP–rRNA distances: `ARF_parse_PDB_ribosome`

``` r
RP_proximity_df <- .silent(ARF::ARF_parse_PDB_ribosome(
  species            = "ec",
  PDBid              = "6XZA",
  download_directory = ecoli_outdir,
  out_prefix         = file.path(ecoli_outdir, "Ribosome.3D")
))

head(RP_proximity_df[, 1:8])
```

    ##                rRNA resno     bL17     bL19     bL20     bL21     bL25     bL27
    ## rRNA_16S_1 rRNA_16S     1 124.6766 84.05763 167.6931 166.7970 157.9360 141.4937
    ## rRNA_16S_2 rRNA_16S     2 121.3063 81.04034 164.6928 164.0205 156.0743 139.3862
    ## rRNA_16S_3 rRNA_16S     3 118.5931 79.10021 162.2417 161.6628 154.9880 137.4868
    ## rRNA_16S_4 rRNA_16S     4 115.8100 76.37127 154.7506 152.8312 146.7143 126.4935
    ## rRNA_16S_5 rRNA_16S     5 123.7808 83.46115 161.1521 158.3869 149.4530 129.7835
    ## rRNA_16S_6 rRNA_16S     6 123.8482 83.87247 159.3839 156.0171 146.2595 126.0625

``` r
# Full-length canonical E. coli rRNA sequences used as the bedGraph alignment
# reference. Names (rRNA_16S, rRNA_23S, rRNA_5S) match the bedGraph chromosomes.
ecoli_rRNAs_fasta <- "test_data/Escherichia_PRJNA906596/EscherichiaColi_rRNAs.fasta"
```

</div>

<div id="liftover-distances-to-study-organism-arf_convert_ribo3d_pos"
class="section level2">

## Liftover distances to study organism: `ARF_convert_Ribo3D_pos`

The source FASTA is the structure-derived sequence (1534/2897 nt
resolved); the target is the full-length canonical reference that
matches the bedGraph alignment.

``` r
LO.RP_proximity_df <- .silent(ARF::ARF_convert_Ribo3D_pos(
  source_distance_file = file.path(ecoli_outdir, "Ribosome.3D.6XZA.ARF.minimum_distances.csv"),
  source_rRNAs_fasta   = file.path(ecoli_outdir, "6XZA.rRNAs.fasta"),
  target_species       = "ec",
  target_rRNAs_fasta   = ecoli_rRNAs_fasta,
  source_positions     = NULL,
  source_sets          = NULL,
  type                 = "distances"
))

head(LO.RP_proximity_df[, 1:8])
```

    ##                rRNA resno     bL17     bL19     bL20     bL21     bL25     bL27
    ## rRNA_16S_1 rRNA_16S     1 124.6766 84.05763 167.6931 166.7970 157.9360 141.4937
    ## rRNA_16S_2 rRNA_16S     2 121.3063 81.04034 164.6928 164.0205 156.0743 139.3862
    ## rRNA_16S_3 rRNA_16S     3 118.5931 79.10021 162.2417 161.6628 154.9880 137.4868
    ## rRNA_16S_4 rRNA_16S     4 115.8100 76.37127 154.7506 152.8312 146.7143 126.4935
    ## rRNA_16S_5 rRNA_16S     5 123.7808 83.46115 161.1521 158.3869 149.4530 129.7835
    ## rRNA_16S_6 rRNA_16S     6 123.8482 83.87247 159.3839 156.0171 146.2595 126.0625

</div>

<div id="generating-rp-proximity-sets-driparf_get_rp_proximity_sets"
class="section level2">

## Generating RP proximity sets: `dripARF_get_RP_proximity_sets`

``` r
gsea_sets_RP <- ARF::dripARF_get_RP_proximity_sets(
  RP_proximity_df   = LO.RP_proximity_df,
  additional_RPcols = c(),
  rRNAs_fasta       = ecoli_rRNAs_fasta,
  thresholds        = NULL,
  cap_added_RPcols  = FALSE
)

head(gsea_sets_RP)
```

    ##    ont          gene
    ## 1 bL17  rRNA_23S_489
    ## 2 bL17  rRNA_23S_491
    ## 3 bL17  rRNA_23S_492
    ## 4 bL17 rRNA_23S_1266
    ## 5 bL17 rRNA_23S_1267
    ## 6 bL17 rRNA_23S_1268

</div>

<div id="generating-collision-sets-dricarf_liftover_collision_sets"
class="section level2">

## Generating collision sets: `dricARF_liftover_collision_sets`

The pair list maps built-in collision-set rRNA keys (“16S”, “28S”, “5S”)
to the target organism’s rRNA names as they appear in the study FASTA.
Here the built-in human sets are lifted to E. coli coordinates via
global alignment.

> **Note:** since E. coli disome structures are available (e.g. 9GFT,
> 9GGR), building species-specific collision sets with
> `ARF_build_collision_sets()` is preferred over this cross-kingdom
> liftover. See `ARF_collision_sets.Rmd` for the end-to-end pipeline.
> The liftover approach shown here remains useful when no disome
> structure exists for the organism of interest.

``` r
gsea_sets_Collision <- ARF::dricARF_liftover_collision_sets(
  target_species     = "ec",
  target_rRNAs_fasta = ecoli_rRNAs_fasta,
  rRNA_pairs         = list(
    c("16S", "rRNA_16S"),
    c("28S", "rRNA_23S"),
    c("5S",  "rRNA_5S")
  ),
  RP_proximity_df    = LO.RP_proximity_df
)
```

    ## use default substitution matrix
    ## use default substitution matrix
    ## use default substitution matrix
    ## use default substitution matrix
    ## use default substitution matrix
    ## use default substitution matrix

``` r
tail(gsea_sets_Collision)
```

    ##                    ont          gene
    ## 183595 Rand99_Rib.Col. rRNA_23S_2762
    ## 183596 Rand99_Rib.Col. rRNA_23S_2763
    ## 183597 Rand99_Rib.Col. rRNA_23S_2764
    ## 183598 Rand99_Rib.Col. rRNA_23S_2786
    ## 183599 Rand99_Rib.Col.    rRNA_5S_24
    ## 183600 Rand99_Rib.Col.    rRNA_5S_25

</div>

<div id="running-driparf-dricarf" class="section level2">

## Running dripARF / dricARF

The structural objects (`LO.RP_proximity_df`, `gsea_sets_RP`,
`gsea_sets_Collision`) are ready. Running the analysis requires Ribo-seq
bedGraph files aligned to the canonical E. coli rRNA sequences
(`EscherichiaColi_rRNAs.fasta`) — these are not included in the
repository.

The samples file should look like:

| sampleName   | bedGraphFile                 | group      |
|--------------|------------------------------|------------|
| RIBO_pH7.6_1 | path/to/SRR22447291.bedGraph | RIBO_pH7.6 |
| RIBO_pH5.8_1 | path/to/SRR22447288.bedGraph | RIBO_pH5.8 |
| RIBO_pH4.4_1 | path/to/SRR22447286.bedGraph | RIBO_pH4.4 |

``` r
dricARF_results <- .silent(ARF::dricARF(
  samplesFile         = "test_data/Escherichia_PRJNA906596/riboseq/samples.tsv",
  rRNAs_fasta         = ecoli_rRNAs_fasta,
  samples_df          = NULL,
  organism            = NULL,
  compare             = "group",
  QCplot              = TRUE,
  targetDir           = file.path(ecoli_outdir, "dricARF"),
  comparisons         = NULL,
  exclude             = NULL,
  ssRPSEAplots        = TRUE,
  gsea_sets_RP        = gsea_sets_RP,
  RP_proximity_df     = LO.RP_proximity_df,
  gsea_sets_Collision = gsea_sets_Collision
))
```

<img
src="figures/ARF_use_cases/11b9e41b045d5afbbd7b64c56ca54492e5797c1d.png"
width="672" /><img
src="figures/ARF_use_cases/024fbef07522d1d5b6eea00ed86f2d2a2ca12149.png"
width="672" /><img
src="figures/ARF_use_cases/efd9970f6fe546bb171b12658bde1624c048cbca.png"
width="672" /><img
src="figures/ARF_use_cases/01c49d4d3dbb696dc45a95fe5391e5afc1ae9514.png"
width="672" /><img
src="figures/ARF_use_cases/3d8d571d02005686d453568f07c7d8f82a77b5fb.png"
width="672" />

``` r
head(dricARF_results)
```

    ##                       comp      Description ORA.overlap ORA.setSize
    ## 1 RIBO_pH7.6_vs_RIBO_pH5.8 hs_7QVP_Col.Int.          15         104
    ## 2 RIBO_pH7.6_vs_RIBO_pH5.8         Col.Int.          16         194
    ## 3 RIBO_pH7.6_vs_RIBO_pH5.8      sc_6SV4_SAS          16         189
    ## 4 RIBO_pH7.6_vs_RIBO_pH5.8 sc_6T83_Col.Int.           1         112
    ## 5 RIBO_pH7.6_vs_RIBO_pH5.8             bS20          21         228
    ## 6 RIBO_pH7.6_vs_RIBO_pH5.8             uL24           0         158
    ##       ORA.padj        ORA.p RPSEA.NES RPSEA.NES_randZ   RPSEA.padj   RPSEA.pval
    ## 1 1.776641e-09 9.189522e-11  1.392841        1.698025 5.238937e-08 1.806530e-09
    ## 2 9.908919e-07 8.542171e-08  1.369649        1.591463 5.800000e-09 1.000000e-10
    ## 3 8.557593e-07 5.901788e-08  1.298094        2.190908 1.099544e-07 5.687298e-09
    ## 4 1.000000e+00 8.548354e-01  1.289136        1.221529 4.936621e-05 6.532622e-06
    ## 5 1.776641e-09 6.258918e-11  1.274432        1.053751 1.507636e-07 1.039749e-08
    ## 6 1.000000e+00 1.000000e+00  1.266877        1.045299 4.936621e-05 5.288326e-06
    ##        RPSEA.q ssRPSEA.weight weighted.RPSEA.NES_randZ C1.avg.read.c
    ## 1 1.813070e-08    0.250485959               0.42533134      74429.61
    ## 2 1.268791e-09    0.008191226               0.01303604      24613.24
    ## 3 5.236848e-08    0.008074964               0.01769150     276186.71
    ## 4 3.210195e-05    0.402538734               0.49171285      12146.36
    ## 5 9.237654e-08    0.429588232               0.45267898      14036.49
    ## 6 2.650230e-05    0.298164203               0.31167086      24356.87
    ##   C2.avg.read.c
    ## 1      61795.36
    ## 2      23375.94
    ## 3     155690.37
    ## 4      11581.57
    ## 5      10437.13
    ## 6      15434.71

------------------------------------------------------------------------

</div>

</div>

<div id="path-3b-custom-organism-pdb-not-in-arf-database-arabidopsis"
class="section level1">

# Path 3b — Custom organism, PDB not in ARF database (Arabidopsis)

When the PDB ID is not in the ARF structural database (e.g. 9H3G for *A.
thaliana*), chain names must be mapped manually via a conversion table
before distances can be computed.

> **NB:** Protein chain mapping is not automated due to inconsistencies
> across PDB files. Chain names and IDs differ from structure to
> structure.

<div id="rrna-reference-fasta" class="section level2">

## rRNA reference FASTA

The canonical *A. thaliana* rRNA sequences, used as the bedGraph
alignment reference, are included in `test_data/`. Sequence names follow
the plain `rRNA_XS` convention (rRNA_18S, rRNA_25S, rRNA_5.8S, rRNA_5S)
so they match the bedGraph chromosome names and serve as the liftover
target coordinate space throughout.

``` r
at_outdir <- "testrun/arabidopsis"
dir.create(at_outdir, showWarnings = FALSE, recursive = TRUE)

# Full-length canonical A. thaliana rRNA sequences used as the bedGraph alignment
# reference. Sequence names use the plain rRNA_XS convention (rRNA_18S, rRNA_25S,
# rRNA_5.8S, rRNA_5S) so they match the bedGraph chromosome names and serve as the
# liftover target coordinate space throughout.
at_rRNAs_fasta <- "test_data/Arabidopsis_PRJNA925168/ArabidopsisThaliana_rRNAs.fasta"

names(Biostrings::readBStringSet(at_rRNAs_fasta))
```

    ## [1] "rRNA_18S"  "rRNA_5S"   "rRNA_25S"  "rRNA_5.8S"

</div>

<div id="generating-collision-sets-dricarf_liftover_collision_sets-1"
class="section level2">

## Generating collision sets: `dricARF_liftover_collision_sets`

With the rRNA FASTA available, collision-set liftover from human/yeast
to the target organism runs without requiring the full structural
pipeline.

``` r
# A minimal RP_proximity_df stub is used here because this chunk runs before
# the full structural pipeline (at-parse). The stub only needs the target rRNA
# names to size the randomised-control sets.
at_rRNA_names <- names(Biostrings::readBStringSet(at_rRNAs_fasta))
at_stub_RP_proximity_df <- data.frame(
  rRNA  = rep(at_rRNA_names, each = 10),
  resno = rep(seq_len(10), length(at_rRNA_names)),
  stringsAsFactors = FALSE
)

at_gsea_sets_Collision <- ARF::dricARF_liftover_collision_sets(
  target_species     = "AT",
  target_rRNAs_fasta = at_rRNAs_fasta,
  rRNA_pairs         = list(
    c("18S", "rRNA_18S"),
    c("25S", "rRNA_25S"),
    c("5S",  "rRNA_5S")
  ),
  RP_proximity_df    = at_stub_RP_proximity_df
)
```

    ## use default substitution matrix
    ## use default substitution matrix
    ## use default substitution matrix
    ## use default substitution matrix
    ## use default substitution matrix
    ## use default substitution matrix

``` r
tail(at_gsea_sets_Collision)
```

    ## NULL

------------------------------------------------------------------------

</div>

<div id="combining-proximity-sets-from-multiple-structures"
class="section level2">

## Combining proximity sets from multiple structures

*Arabidopsis thaliana* (taxID 3702) is not present in the ARF
nomenclature database (`data-raw/ALL_PDB_RPS_edited.csv`), so the
conversion table must be built directly from the PDB FASTA. Four
high-resolution *A. thaliana* 80S structures are used here: 9H3G
(wild-type, P/E-site tRNAs + mRNA), 9H6I (WT + thermospermine), 9HES
(OVAC mutant + thermospermine), and 9HMW (OVAC mutant). Combining all
four captures contacts across different ligand and mutant states,
reducing the chance that any single RP–rRNA proximity is a
structure-specific artefact.

> **Note on nomenclature generation.** The conversion tables below are
> specific to these four structures and must be verified manually before
> use. See the README for a full discussion of what to check.

<div id="autogenerated-nomenclature-quality" class="section level3">

### Autogenerated nomenclature quality

`ARF_parse_structure_fasta()` reads an RCSB FASTA file where each header
has the form `>ID|chain_info|description|organism`. It processes chains
in two passes:

**rRNA chains** are identified by a case-insensitive match for
“ribosomal RNA” in the description field. The function names them by
extracting the last word of the description (e.g. “18S”) and prepending
“Ribosomal_RNA\_” (e.g. “Ribosomal_RNA_18S”). Because
`ARF_parse_PDB_ribosome` detects rRNA by looking for the substring
“rRNA” in `RP_new`, this output must be converted to the standard
“rRNA_18S” form before the distance calculation step (handled by
`clean_rp` below).

**Protein chains** are assigned a name using the description field. When
the description contains “protein”, “factor”, or “initiator”, the
function takes the last whitespace- delimited token. Otherwise it takes
the first token. The rationale is that RCSB conventions place the RP
name at the end for standard entries (“60S ribosomal subunit protein
**eL18**”) and at the start for non-standard ones (“**RACK1** 40S
ribosomal protein”). Spaces are replaced with underscores after
extraction.

This heuristic works for most entries but breaks in four cases specific
to *A. thaliana* (and plant ribosomes generally):

| Category | Example description | Auto result | Correct |
|----|----|----|----|
| Slash-separated paralogs | `uS14z/uS14y/uS14x Small ribosomal subunit protein uS14z` | `uS14z` | `uS14` |
| Ubiquitin fusion | `60S ribosomal protein eL40z fusion protein` | `eL40z_fusion_protein` | `eL40` |
| Family proteins | `L18ae/LX family protein` | \``(empty) |`eL18`| | Old nomenclature |`60S ribosomal protein L29`|`L29`|`eL29\` |  |

All four structures share the same chain descriptions (only ligand and
tRNA/mRNA minor annotations differ), so a single cleaning pass covers
all of them. The plant-specific paralog suffix letters (z, y, x, w,
etc.) are kept here as they appear in the FASTA; strip them
(e.g. `gsub("[zyx wuv]+$", "", rp)`) if downstream analysis needs the
base universal name.

</div>

<div id="parsing-and-cleaning-the-conversion-table"
class="section level3">

### Parsing and cleaning the conversion table

``` r
at_pdbs   <- c("9H3G", "9H6I", "9HES", "9HMW")
at_outdir <- "testrun/arabidopsis"
dir.create(at_outdir, recursive = TRUE, showWarnings = FALSE)

# Parse FASTA for one structure; all four share the same chain descriptions
fasta_9H3G <- file.path(at_outdir, "9H3G.fasta")
if (!file.exists(fasta_9H3G))
  utils::download.file("https://www.rcsb.org/fasta/entry/9H3G", fasta_9H3G, quiet = TRUE)

parsed_9H3G <- ARF::ARF_parse_structure_fasta(
  fasta_file        = fasta_9H3G,
  target_species    = "AT",
  rRNAs_output_file = file.path(at_outdir, "9H3G_rRNA.fasta")
)

# Inspect the raw table — check RP_new for the issues described above
conv_raw <- parsed_9H3G$conversion_table
print(conv_raw[, c("ID", "RP_name", "RP_new", "chainID")])
```

    ##         ID                             RP_name
    ## 1   9H3G_1                  Ribosomal RNA 5.8S
    ## 2   9H3G_4                    Ribosomal RNA 5S
    ## 3   9H3G_8                                 L29
    ## 4  9H3G_11                           uL6z/uL6y
    ## 5  9H3G_17                                    
    ## 6  9H3G_19                               eS24y
    ## 7  9H3G_26                               eL14y
    ## 8  9H3G_28                               eL32z
    ## 9  9H3G_31                                uL2z
    ## 10 9H3G_33                               uS15y
    ## 11 9H3G_36                   eS30z/eS30y/eS30x
    ## 12 9H3G_38                               uL23y
    ## 13 9H3G_39                                eL8y
    ## 14 9H3G_40                               eL34z
    ## 15 9H3G_45                                eS1y
    ## 16 9H3G_50                               eS27y
    ## 17 9H3G_53                                uS3z
    ## 18 9H3G_57                                uS9z
    ## 19 9H3G_59                                eS6y
    ## 20 9H3G_62                                uS2z
    ## 21 9H3G_63                               eL28z
    ## 22 9H3G_64                               eS28x
    ## 23 9H3G_65                               uS11y
    ## 24 9H3G_69                                eS7x
    ## 25 9H3G_70                               eS19x
    ## 26 9H3G_72                                eS8z
    ## 27 9H3G_74                   uS14z/uS14y/uS14x
    ## 28 9H3G_75                   Ribosomal RNA 18S
    ## 29 9H3G_78                               eS10z
    ## 30  9H3G_9                               eL31y
    ## 31 9H3G_79        Nascent polypeptide (poly-A)
    ## 32 9H3G_77                               uS10y
    ## 33 9H3G_76              Messenger RNA (poly-U)
    ## 34 9H3G_73                               eL37z
    ## 35 9H3G_71                               eS25w
    ## 36  9H3G_7                               uL24z
    ## 37 9H3G_68                               eL22z
    ## 38 9H3G_67                               eS17w
    ## 39 9H3G_66                               uS19y
    ## 40 9H3G_61                               eL43y
    ## 41 9H3G_60                         eL38z/eL38y
    ## 42  9H3G_6                               uL22z
    ## 43 9H3G_58                   uS13z/uS13y/uS13x
    ## 44 9H3G_56                         eL39z/eL39x
    ## 45 9H3G_55                                    
    ## 46 9H3G_54                               eL13z
    ## 47 9H3G_52                                eL6y
    ## 48 9H3G_51                                uS4y
    ## 49  9H3G_5  eS32 eS32z/eS32y/eS32x/eS32w/eS32v
    ## 50 9H3G_49                               eL19x
    ## 51 9H3G_48                               eS21y
    ## 52 9H3G_47                               eL24z
    ## 53 9H3G_46                               uL16y
    ## 54 9H3G_44                               uS17z
    ## 55 9H3G_43                                    
    ## 56 9H3G_42                                uL5z
    ## 57 9H3G_41                               uL15x
    ## 58 9H3G_37                               uL29x
    ## 59 9H3G_35                               eL30y
    ## 60 9H3G_34                               uL18z
    ## 61 9H3G_32                               uL13y
    ## 62 9H3G_30                               eL18x
    ## 63  9H3G_3                    Transfer RNA Phe
    ## 64 9H3G_29                                uS7y
    ## 65 9H3G_27                                uL4z
    ## 66 9H3G_25                   uL14x/uL14z/uL14y
    ## 67 9H3G_24                      uS5y/uS5u/uS5v
    ## 68 9H3G_23                         eL21z/eL21y
    ## 69 9H3G_22                                uL3z
    ## 70 9H3G_21                         eL42z/eL42y
    ## 71 9H3G_20                               eL33y
    ## 72  9H3G_2                   Ribosomal RNA 25S
    ## 73 9H3G_18                               uS12y
    ## 74 9H3G_16                               eL15z
    ## 75 9H3G_15                                eS4x
    ## 76 9H3G_14                               eL27x
    ## 77 9H3G_13                               eL36y
    ## 78 9H3G_12                           uS8z/uS8w
    ## 79 9H3G_10                               eS26y
    ##                                RP_new chainID
    ## 1                  Ribosomal_RNA_5.8S       3
    ## 2                    Ribosomal_RNA_5S      C3
    ## 3                                 L29      AR
    ## 4                           uL6z/uL6y      Ia
    ## 5                                          AL
    ## 6                               eS24y      Ka
    ## 7                               eL14y      AH
    ## 8                               eL32z      AV
    ## 9                                uL2z      BQ
    ## 10                              uS15y      Da
    ## 11                  eS30z/eS30y/eS30x      Pa
    ## 12                              uL23y      BN
    ## 13                               eL8y      BG
    ## 14                              eL34z      Fa
    ## 15                               eS1y      BV
    ## 16                              eS27y      Na
    ## 17                               uS3z      AA
    ## 18                               uS9z      AF
    ## 19                               eS6y      Ta
    ## 20                               uS2z      Za
    ## 21                              eL28z      AQ
    ## 22                              eS28x      Oa
    ## 23                              uS11y      Ua
    ## 24                               eS7x      Ra
    ## 25                              eS19x      BL
    ## 26                               eS8z      Aa
    ## 27                  uS14z/uS14y/uS14x      Ca
    ## 28                  Ribosomal_RNA_18S      h1
    ## 29                              eS10z      AI
    ## 30                              eL31y      AU
    ## 31       Nascent_polypeptide_(poly-A)      L3
    ## 32                              uS10y      Ba
    ## 33             Messenger_RNA_(poly-U)      B1
    ## 34                              eL37z      AY
    ## 35                              eS25w      La
    ## 36                              uL24z      BO
    ## 37                              eL22z      AN
    ## 38                              eS17w      BB
    ## 39                              uS19y      Ya
    ## 40                              eL43y      BE
    ## 41                        eL38z/eL38y      AZ
    ## 42                              uL22z      BM
    ## 43                  uS13z/uS13y/uS13x      Wa
    ## 44                        eL39z/eL39x      BA
    ## 45                                         Ga
    ## 46                              eL13z      AG
    ## 47                               eL6y      BF
    ## 48                               uS4y      AB
    ## 49 eS32_eS32z/eS32y/eS32x/eS32w/eS32v      BC
    ## 50                              eL19x      AK
    ## 51                              eS21y      BW
    ## 52                              eL24z      AO
    ## 53                              uL16y      BJ
    ## 54                              uS17z      Xa
    ## 55                                         BR
    ## 56                               uL5z      BU
    ## 57                              uL15x      Ha
    ## 58                              uL29x      BP
    ## 59                              eL30y      AT
    ## 60                              uL18z      BK
    ## 61                              uL13y      BH
    ## 62                              eL18x      AJ
    ## 63                   Transfer_RNA_Phe   W2,i2
    ## 64                               uS7y      AD
    ## 65                               uL4z      BT
    ## 66                  uL14x/uL14z/uL14y      BI
    ## 67                     uS5y/uS5u/uS5v      AC
    ## 68                        eL21z/eL21y      AM
    ## 69                               uL3z      BS
    ## 70                        eL42z/eL42y      BD
    ## 71                              eL33y      AW
    ## 72                  Ribosomal_RNA_25S       A
    ## 73                              uS12y      Va
    ## 74                              eL15z      Ea
    ## 75                               eS4x      Ja
    ## 76                              eL27x      AP
    ## 77                              eL36y      AX
    ## 78                          uS8z/uS8w      AE
    ## 79                              eS26y      Ma

``` r
# Clean plant-specific naming issues.
# ARF_parse_structure_fasta names rRNA chains "Ribosomal_RNA_18S" etc.; ARF_parse_PDB_ribosome
# identifies rRNA by looking for "rRNA" in RP_new, so convert to the standard "rRNA_XS" form.
clean_rp <- function(x) {
  x <- sub("/.*", "", x)                                          # first token of slash-separated paralogs
  x <- sub("_fusion_protein$", "", x)                            # remove fusion suffix
  x <- sub("^L29$", "eL29", x)                                   # one old-nomenclature entry
  x <- gsub("^[Rr]ibosomal_RNA_", "rRNA_", x)                   # rRNA chains: standard naming
  x <- ifelse(x == "", NA_character_, x)                         # family-protein entries left for manual fill
  x
}

conv_clean <- conv_raw |>
  dplyr::mutate(RP_new = clean_rp(RP_new))

# Rows with NA require manual assignment (family proteins)
conv_clean[is.na(conv_clean$RP_new), c("ID", "RP_name", "chainID")]
```

    ##         ID RP_name chainID
    ## 5  9H3G_17              AL
    ## 45 9H3G_55              Ga
    ## 55 9H3G_43              BR

``` r
# Assign manually:
conv_clean$RP_new[conv_clean$RP_name == " L18ae/LX family protein"] <- "eL18"
conv_clean$RP_new[conv_clean$RP_name == " L30/L7 family protein"]   <- "uL30"

# Re-write the rRNA FASTA with corrected sequence names so ARF_convert_Ribo3D_pos
# sees consistent names (AT_rRNA_18S not AT_Ribosomal_RNA_18S).
rRNA_seqs_clean        <- parsed_9H3G$rRNA_seqs
names(rRNA_seqs_clean) <- gsub("[Rr]ibosomal_RNA_", "rRNA_", names(rRNA_seqs_clean))
Biostrings::writeXStringSet(rRNA_seqs_clean, file.path(at_outdir, "9H3G_rRNA.fasta"))

# This single cleaned table is reused for all four structures
# (only the ID prefix differs; chainIDs are the same across 9H3G/9H6I/9HES/9HMW)
```

</div>

<div id="computing-distances-for-each-structure" class="section level3">

### Computing distances for each structure

``` r
force_download  <- FALSE   # set TRUE to re-download CIF/FASTA files

LO_list <- lapply(at_pdbs, function(pdb) {
  pdb_dir  <- file.path(at_outdir, pdb)
  dir.create(pdb_dir, recursive = TRUE, showWarnings = FALSE)

  # Build a per-PDB conversion table (same chains, different ID prefix)
  fasta_path <- file.path(pdb_dir, paste0(pdb, ".fasta"))
  if (force_download || !file.exists(fasta_path))
    utils::download.file(paste0("https://www.rcsb.org/fasta/entry/", pdb),
                         fasta_path, quiet = TRUE)

  pdb_parsed <- ARF::ARF_parse_structure_fasta(fasta_file = fasta_path,
                                               target_species = "AT")
  conv_pdb <- pdb_parsed$conversion_table |>
    dplyr::mutate(RP_new = clean_rp(RP_new))
  conv_pdb$RP_new[conv_pdb$RP_name == " L18ae/LX family protein"] <- "eL18"
  conv_pdb$RP_new[conv_pdb$RP_name == " L30/L7 family protein"]   <- "uL30"

  cif_path  <- file.path(pdb_dir, paste0(pdb, ".cif"))
  rrna_path <- file.path(pdb_dir, paste0(pdb, ".rRNAs.fasta"))
  RP_proximity_df <- .silent(ARF::ARF_parse_PDB_ribosome(
    species                      = "AT",
    PDBid                        = pdb,
    PDB_file                     = if (!force_download && file.exists(cif_path))  cif_path  else NULL,
    rRNAs_file                   = if (!force_download && file.exists(rrna_path)) rrna_path else NULL,
    download_directory           = pdb_dir,
    out_prefix                   = file.path(pdb_dir, "Ribosome.3D"),
    PDB_chains_2_RP_nomenclature = conv_pdb
  ))

  dist_file <- file.path(pdb_dir, paste0("Ribosome.3D.", pdb, ".ARF.minimum_distances.csv"))

  .silent(ARF::ARF_convert_Ribo3D_pos(
    source_distance_file = dist_file,
    source_rRNAs_fasta   = file.path(pdb_dir, paste0(pdb, ".rRNAs.fasta")),
    target_species       = "AT",
    target_rRNAs_fasta   = at_rRNAs_fasta,
    source_positions     = NULL,
    source_sets          = NULL,
    type                 = "distances"
  ))
})
names(LO_list) <- at_pdbs
```

</div>

<div id="combining-proximity-sets-across-structural-states"
class="section level3">

### Combining proximity sets across structural states

After liftover all four distance tables share the same rRNA coordinate
space. Taking the element-wise minimum across structures gives the
closest contact any RP makes to each position in any of the four states
— the most inclusive basis for proximity set construction.

``` r
# Columns that identify each row (not RP distance columns)
meta_cols <- c("rRNA", "resno")

# Union of RP distance columns across all liftover tables (some RPs may be
# absent from individual structures due to unresolved chains in that state)
rp_cols <- unique(unlist(lapply(LO_list, function(df) setdiff(names(df), meta_cols))))

# Element-wise minimum across tables; columns absent in a given table are
# treated as NA so the other states' distances are used
LO_combined <- LO_list[[1]]
for (col in setdiff(rp_cols, names(LO_combined)))
  LO_combined[[col]] <- NA_real_

for (df in LO_list[-1]) {
  for (col in rp_cols) {
    v <- if (!is.null(df[[col]])) df[[col]] else NA_real_
    LO_combined[[col]] <- pmin(LO_combined[[col]], v, na.rm = TRUE)
  }
}

gsea_sets_RP <- ARF::dripARF_get_RP_proximity_sets(
  RP_proximity_df   = LO_combined,
  additional_RPcols = c(),
  rRNAs_fasta       = at_rRNAs_fasta,
  thresholds        = NULL,
  cap_added_RPcols  = FALSE
)
```

</div>

<div id="running-driparf" class="section level3">

### Running dripARF

``` r
dripARF_results <- .silent(ARF::dripARF(
  samplesFile     = "test_data/Arabidopsis_PRJNA925168/riboseq/samples.tsv",
  rRNAs_fasta     = at_rRNAs_fasta,
  organism        = "AT",
  compare         = "group",
  QCplot          = TRUE,
  targetDir       = file.path(at_outdir, "dripARF"),
  ssRPSEAplots    = TRUE,
  gsea_sets_RP    = gsea_sets_RP,
  RP_proximity_df = LO_combined
))
```

<img
src="figures/ARF_use_cases/023996db936192f8960f74404cb01581ae307654.png"
width="672" /><img
src="figures/ARF_use_cases/ae85dfef0ab7d4d4969776162abed09f13f5a595.png"
width="672" /><img
src="figures/ARF_use_cases/9f780d6ab83b7dcce831d5fe99df421105b90039.png"
width="672" /><img
src="figures/ARF_use_cases/d7ac1e77485d31916f15c8148d15d8777f6aa852.png"
width="672" />

``` r
head(dripARF_results)
```

    ##                  comp Description ORA.overlap ORA.setSize     ORA.padj
    ## 1 WT_Ribo_vs_h32_Ribo        uL5z          30         119 1.000000e+00
    ## 2 WT_Ribo_vs_h32_Ribo        uL3z         105         167 2.556079e-08
    ## 3 WT_Ribo_vs_h32_Ribo       uL23y         104         173 6.488981e-07
    ## 4 WT_Ribo_vs_h32_Ribo        eL8y          58         156 1.000000e+00
    ## 5 WT_Ribo_vs_h32_Ribo       eL38z          39          57 8.984176e-05
    ## 6 WT_Ribo_vs_h32_Ribo       eL31y          95         135 1.611384e-11
    ##          ORA.p RPSEA.NES RPSEA.NES_randZ   RPSEA.padj   RPSEA.pval      RPSEA.q
    ## 1 9.998636e-01  1.457002        2.230656 2.366667e-09 1.000000e-10 1.899872e-09
    ## 2 2.160067e-09  1.327899        1.946746 2.366667e-09 1.000000e-10 1.899872e-09
    ## 3 8.225469e-08  1.299522        2.148379 2.366667e-09 1.000000e-10 1.899872e-09
    ## 4 8.261132e-01  1.298299        2.125383 2.417134e-09 1.361766e-10 2.438491e-09
    ## 5 1.644990e-05  1.268429        1.082146 7.252824e-04 9.193721e-05 3.426519e-04
    ## 6 9.078221e-13  1.240923        1.314654 6.347459e-06 4.470042e-07 3.036564e-06
    ##   ssRPSEA.weight weighted.RPSEA.NES_randZ C1.avg.read.c C2.avg.read.c
    ## 1      0.7473294                1.6670346      6132.186     12042.513
    ## 2      0.6694962                1.3033388      2681.308     10482.004
    ## 3      0.6635388                1.4255326      3698.659      6974.720
    ## 4      0.7069190                1.5024734     74825.399     83022.236
    ## 5      0.5595581                0.6055235      4780.233      9287.195
    ## 6      0.6092204                0.8009143    502000.179    319919.038

------------------------------------------------------------------------

</div>

</div>

</div>

<div id="session-info" class="section level1">

# Session info

``` r
sessionInfo()
```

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
    ##  [97] magrittr_2.0.3              magick_2.9.1               
    ##  [99] data.table_1.15.4           circlize_0.4.18            
    ## [101] matrixStats_1.3.0           pkgload_1.3.4              
    ## [103] hms_1.1.4                   patchwork_1.2.0            
    ## [105] mime_0.12                   evaluate_0.24.0            
    ## [107] GSVA_1.46.0                 xtable_1.8-4               
    ## [109] HDO.db_0.99.1               XML_3.99-0.17              
    ## [111] IRanges_2.32.0              gridExtra_2.3              
    ## [113] shape_1.4.6.1               compiler_4.2.3             
    ## [115] tibble_3.2.1                crayon_1.5.3               
    ## [117] shadowtext_0.1.3            htmltools_0.5.8.1          
    ## [119] ggfun_0.1.5                 later_1.3.2                
    ## [121] tzdb_0.4.0                  tidyr_1.3.1                
    ## [123] geneplotter_1.76.0          aplot_0.2.3                
    ## [125] DBI_1.2.3                   tweenr_2.0.3               
    ## [127] ComplexHeatmap_2.14.0       MASS_7.3-60.0.1            
    ## [129] Matrix_1.6-5                readr_2.1.5                
    ## [131] wesanderson_0.3.7           brio_1.1.5                 
    ## [133] cli_3.6.3                   parallel_4.2.3             
    ## [135] igraph_2.0.3                GenomicRanges_1.50.0       
    ## [137] pkgconfig_2.0.3             msa_1.30.0                 
    ## [139] foreach_1.5.2               ggtree_3.6.0               
    ## [141] annotate_1.76.0             bslib_0.7.0                
    ## [143] XVector_0.38.0              yulab.utils_0.1.4          
    ## [145] stringr_1.6.0               digest_0.6.36              
    ## [147] graph_1.76.0                Biostrings_2.66.0          
    ## [149] rmarkdown_2.27              fastmatch_1.1-4            
    ## [151] tidytree_0.4.6              DelayedMatrixStats_1.20.0  
    ## [153] GSEABase_1.60.0             shiny_1.8.1.1              
    ## [155] rjson_0.2.21                lifecycle_1.0.5            
    ## [157] nlme_3.1-165                jsonlite_1.8.8             
    ## [159] Rhdf5lib_1.20.0             limma_3.54.0               
    ## [161] desc_1.4.3                  viridisLite_0.4.3          
    ## [163] pillar_1.11.1               lattice_0.22-6             
    ## [165] KEGGREST_1.38.0             fastmap_1.2.0              
    ## [167] httr_1.4.7                  pkgbuild_1.4.4             
    ## [169] survival_3.7-0              GO.db_3.16.0               
    ## [171] glue_1.7.0                  remotes_2.5.0              
    ## [173] png_0.1-8                   iterators_1.0.14           
    ## [175] bit_4.0.5                   HDF5Array_1.26.0           
    ## [177] ggforce_0.4.2               stringi_1.8.4              
    ## [179] sass_0.4.9                  profvis_0.3.8              
    ## [181] blob_1.2.4                  textshaping_0.4.0          
    ## [183] BiocSingular_1.14.0         DESeq2_1.38.0              
    ## [185] memoise_2.0.1               dplyr_1.1.4                
    ## [187] irlba_2.3.5.1               ape_5.8

</div>

</div>

</div>

</div>
