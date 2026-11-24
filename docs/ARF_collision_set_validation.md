<div class="container-fluid main-container">

<div class="row">

<div class="col-xs-12 col-sm-4 col-md-3">

<div id="TOC" class="tocify">

</div>

</div>

<div class="toc-content col-xs-12 col-sm-8 col-md-9">

<div id="header">

# ARF — Collision Set Validation

</div>

This notebook validates the SASA-based collision set pipeline by
comparing Rib.Col. and Col.Int. sets built de novo against the reference
sets bundled in the ARF package, for four validated disome/trisome
structures.

**Rib.Col.** sets are compared against the SASA reference presets
(`hs_7QVP_SAS`, `sc_6I7O_SAS`, `sc_6T83_SAS`, `sc_6SV4_SAS`).
**Col.Int.** sets are compared against `hs_7QVP_Col.Int.`,
`sc_6I7O_Col.Int.`, `sc_6T83_Col.Int.` (no Col.Int. reference exists for
6SV4).

------------------------------------------------------------------------

<div id="build-or-load-validation-results" class="section level1">

# Build or load validation results

RDS files in `testrun/collision_set_validation/` are reused when present
(`overwrite = FALSE` is passed to `ARF_build_collision_sets()`). If they
are absent the full pipeline runs: structure files are downloaded, SASA
is computed via FreeSASA, and the sets are built and compared against
the ARF package presets.

``` r
base_dir <- "testrun/collision_set_validation"
dir.create(base_dir, showWarnings = FALSE, recursive = TRUE)

rds_sasa   <- file.path(base_dir, "sasa_validation_results.rds")
rds_colint <- file.path(base_dir, "colint_validation_results.rds")

if (file.exists(rds_sasa) && file.exists(rds_colint)) {

  sasa_results   <- readRDS(rds_sasa)
  colint_results <- readRDS(rds_colint)

} else {

  # rRNA FASTAs used as coordinate references (shipped with ARF)
  human_fa <- system.file("extdata", "4V6X_human_rRNAs.fa", package = "ARF")
  yeast_fa <- system.file("extdata", "6T7I_yeast_rRNAs.fa", package = "ARF")
  if (!nzchar(human_fa)) human_fa <- "inst/extdata/4V6X_human_rRNAs.fa"
  if (!nzchar(yeast_fa)) yeast_fa <- "inst/extdata/6T7I_yeast_rRNAs.fa"

  structs <- list(
    list(pdb = "7QVP", species = "hs", rna_fasta = human_fa,
         sas_ref = "hs_7QVP_SAS",   int_ref = "hs_7QVP_Col.Int.",
         preset  = human_gsea_sets_Collision),
    list(pdb = "6I7O", species = "sc", rna_fasta = yeast_fa,
         sas_ref = "sc_6I7O_SAS",   int_ref = "sc_6I7O_Col.Int.",
         preset  = yeast_gsea_sets_Collision),
    list(pdb = "6T83", species = "sc", rna_fasta = yeast_fa,
         sas_ref = "sc_6T83_SAS",   int_ref = "sc_6T83_Col.Int.",
         preset  = yeast_gsea_sets_Collision),
    list(pdb = "6SV4", species = "sc", rna_fasta = yeast_fa,
         sas_ref = "sc_6SV4_SAS",   int_ref = NA,
         preset  = yeast_gsea_sets_Collision)
  )

  compare_sets <- function(ref_genes, our_genes) {
    ref_genes <- unique(ref_genes)
    our_genes <- unique(our_genes)
    shared    <- length(intersect(ref_genes, our_genes))
    total     <- length(union(ref_genes,     our_genes))
    list(
      jaccard     = shared / total,
      recall      = shared / length(ref_genes),
      precision   = shared / length(our_genes),
      n_ref       = length(ref_genes),
      n_ours      = length(our_genes),
      n_shared    = shared,
      n_ref_only  = length(setdiff(ref_genes, our_genes)),
      n_ours_only = length(setdiff(our_genes, ref_genes))
    )
  }

  sasa_results   <- list()
  colint_results <- list()

  for (s in structs) {
    pdb    <- s$pdb
    outdir <- file.path(base_dir, pdb)
    dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

    sets <- ARF::ARF_build_collision_sets(
      PDBid              = pdb,
      target_species     = s$species,
      target_rRNAs_fasta = s$rna_fasta,
      output_dir         = outdir,
      set_name           = paste0(s$species, "_", tolower(pdb)),
      algorithm          = "LeeRichards",
      probe_radius       = 10,
      n_threads          = 1L,
      overwrite          = FALSE
    )

    gs <- sets$gsea_sets_Collision

    # Rib.Col.
    our_sas <- gs$gene[grepl("Rib\\.Col\\.$", gs$ont) & !grepl("^Rand", gs$ont)]
    ref_sas <- s$preset$gene[s$preset$ont == s$sas_ref]
    v        <- compare_sets(ref_sas, our_sas)
    v$pdbid  <- pdb
    sasa_results[[pdb]] <- v

    # Col.Int. (not available for 6SV4)
    if (!is.na(s$int_ref)) {
      our_int <- gs$gene[grepl("Col\\.Int\\.$", gs$ont) & !grepl("^Rand", gs$ont)]
      ref_int <- s$preset$gene[s$preset$ont == s$int_ref]
      vi       <- compare_sets(ref_int, our_int)
      vi$pdbid <- pdb
      colint_results[[pdb]] <- vi
    }
  }

  saveRDS(sasa_results,   rds_sasa)
  saveRDS(colint_results, rds_colint)
}
```

------------------------------------------------------------------------

</div>

<div id="build-metrics-table" class="section level1">

# Build metrics table

``` r
to_df <- function(lst, set_type) {
  dplyr::bind_rows(lapply(lst, function(x) {
    data.frame(
      pdb         = x$pdbid,
      set_type    = set_type,
      Jaccard     = x$jaccard,
      Recall      = x$recall,
      Precision   = x$precision,
      n_ref       = x$n_ref,
      n_ours      = x$n_ours,
      n_shared    = x$n_shared,
      n_ref_only  = x$n_ref_only,
      n_ours_only = x$n_ours_only,
      stringsAsFactors = FALSE
    )
  }))
}

metrics_df <- dplyr::bind_rows(
  to_df(sasa_results,   "Rib.Col."),
  to_df(colint_results, "Col.Int.")
) |>
  dplyr::mutate(
    pdb      = factor(pdb,      levels = c("7QVP", "6I7O", "6T83", "6SV4")),
    set_type = factor(set_type, levels = c("Rib.Col.", "Col.Int."))
  )

metrics_df |>
  dplyr::select(pdb, set_type, Jaccard, Recall, Precision, n_ref, n_ours, n_shared) |>
  as.data.frame()
```

    ##    pdb set_type   Jaccard    Recall Precision n_ref n_ours n_shared
    ## 1 7QVP Rib.Col. 0.9186352 0.9668508 0.9485095   362    369      350
    ## 2 6I7O Rib.Col. 0.8543689 0.9361702 0.9072165   188    194      176
    ## 3 6T83 Rib.Col. 0.9129129 0.9529781 0.9559748   319    318      304
    ## 4 6SV4 Rib.Col. 0.8676471 0.9711934 0.8905660   243    265      236
    ## 5 7QVP Col.Int. 1.0000000 1.0000000 1.0000000   136    136      136
    ## 6 6I7O Col.Int. 1.0000000 1.0000000 1.0000000   134    134      134
    ## 7 6T83 Col.Int. 1.0000000 1.0000000 1.0000000   105    105      105

------------------------------------------------------------------------

</div>

<div id="validation-plots" class="section level1">

# Validation plots

``` r
# ── Panel 1: Jaccard / Recall / Precision bar chart ──────────────────────────
score_df <- metrics_df |>
  tidyr::pivot_longer(cols = c(Jaccard, Recall, Precision),
                      names_to = "metric", values_to = "value") |>
  dplyr::mutate(metric = factor(metric, levels = c("Recall", "Precision", "Jaccard")))

p_bar <- ggplot(score_df, aes(x = pdb, y = value, fill = metric)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.65) +
  geom_text(aes(label = sprintf("%.2f", value)),
            position = position_dodge(width = 0.72),
            vjust = -0.4, size = 2.6) +
  scale_fill_manual(values = c(Recall    = "#4A90D9",
                                Precision = "#E8A838",
                                Jaccard   = "#6BBF59")) +
  scale_y_continuous(limits = c(0, 1.12), breaks = seq(0, 1, 0.2)) +
  facet_wrap(~ set_type) +
  labs(title    = "Agreement with reference collision sets",
       subtitle = "Reference: ARF package presets  |  New: de novo pipeline",
       x = "Structure", y = "Score", fill = NULL) +
  theme_bw(base_size = 10) +
  theme(legend.position  = "top",
        panel.grid.minor = element_blank(),
        plot.title       = element_text(face = "bold"))

# ── Panel 2: Set size breakdown ───────────────────────────────────────────────
size_df <- metrics_df |>
  tidyr::pivot_longer(cols = c(n_ref_only, n_shared, n_ours_only),
                      names_to = "category", values_to = "n") |>
  dplyr::mutate(category = factor(
    dplyr::recode(category,
      n_ref_only  = "Ref only",
      n_shared    = "Shared",
      n_ours_only = "Ours only"),
    levels = c("Ref only", "Shared", "Ours only")
  ))

p_size <- ggplot(size_df, aes(x = pdb, y = n, fill = category)) +
  geom_col(position = position_stack(), width = 0.6) +
  geom_text(aes(label = ifelse(n > 0, n, "")),
            position = position_stack(vjust = 0.5),
            size = 2.8, colour = "#1a1a1a", fontface = "bold") +
  scale_fill_manual(values = c("Ref only"  = "#D45F5F",
                                "Shared"    = "#6BBF59",
                                "Ours only" = "#4A90D9")) +
  facet_wrap(~ set_type) +
  labs(title = "Set size breakdown",
       x = "Structure", y = "Number of positions", fill = NULL) +
  theme_bw(base_size = 10) +
  theme(legend.position  = "top",
        panel.grid.minor = element_blank(),
        plot.title       = element_text(face = "bold"))

p_bar / p_size +
  plot_annotation(
    title = "Collision set validation: de novo pipeline vs. ARF package presets",
    theme = theme(plot.title = element_text(size = 13, face = "bold"))
  )
```

<img
src="figures/ARF_collision_set_validation/54965c751a49ef646f1d2909d35bec3fcd3a31c4.png"
width="864" />

------------------------------------------------------------------------

</div>

<div id="save-pdf" class="section level1">

# Save PDF

``` r
out_pdf <- file.path(base_dir, "collision_set_validation.pdf")

pdf(out_pdf, width = 9, height = 8)
print(
  p_bar / p_size +
    plot_annotation(
      title = "Collision set validation: de novo pipeline vs. ARF package presets",
      theme = theme(plot.title = element_text(size = 13, face = "bold"))
    )
)
invisible(dev.off())
cat("Saved:", out_pdf, "\n")
```

    ## Saved: testrun/collision_set_validation/collision_set_validation.pdf

</div>

</div>

</div>

</div>
