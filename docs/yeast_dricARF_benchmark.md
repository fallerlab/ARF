<div class="container-fluid main-container">

<div class="row">

<div class="col-xs-12 col-sm-4 col-md-3">

<div id="TOC" class="tocify">

</div>

</div>

<div class="toc-content col-xs-12 col-sm-8 col-md-9">

<div id="header">

# Yeast dricARF Benchmark — 5 Ribo-seq datasets

</div>

``` r
if (requireNamespace("devtools", quietly = TRUE)) devtools::load_all(".") else library(ARF)
library(dplyr)
library(ggplot2)
```

This notebook benchmarks dricARF across five published yeast Ribo-seq
datasets, covering both collision-enriched conditions (anisomycin
treatment, Hel2 IP, amino-acid starvation, CGA-codon stalls) and
negative controls (high dose CHX arrest, non-stall mRNA fractions, eS7
background comparisons). It uses four disome/trisome cryo-EM structures
(6I7O, 9F9S, 6T83, 6SV4) and the 6I7O monosome for RP proximity sets.

------------------------------------------------------------------------

<div id="settings" class="section level1">

# Settings

``` r
yeast_fasta <- system.file("extdata", "6T7I_yeast_rRNAs.fa", package = "ARF")

# ── TSV samplesheets ──────────────────────────────────────────────────────────
tsv <- list(
  SRP043036 = "test_data/yeast_collision/SRP043036_Lareau_Brown_2014.tsv",
  SRP188933 = "test_data/yeast_collision/SRP188933_Matsuki_Inada_eS7_yeast.tsv",
  SRP278190 = "test_data/yeast_collision/SRP278190_Matsuo_Inada_Hel2_RQC_yeast.tsv",
  SRP285384 = "test_data/yeast_collision/SRP285384_Zhao_Chen_hardstall_yeast.tsv",
  SRP347428 = "test_data/yeast_collision/SRP347428_Veltri_Green_mRNAQC_yeast.tsv"
)

# ── Benchmark comparison labels ───────────────────────────────────────────────
# Ext.Benchmark: comparisons where collision enrichment is expected
# Control: comparisons where collision enrichment is NOT expected
ext_benchmark_comps <- c(
  "Mono_Ctrl vs Mono_3AT",
  "CTRL vs ANI",
  "CTRL vs M10_3AT",
  "CTRL vs M60_3AT",
  "Input.cytosolic vs Hel2_IPed.cytosolic",
  "SRP72p.Input.cytosolic vs SRP72p.Hel2_IPed.cytosolic",
  "GIT1p.Input.cytosolic vs GIT1p.Hel2_IPed.cytosolic",
  "wt_opt_mono vs wt_cga_mono",
  "wt_opt_mono vs hel2_cga_mono",
  "wt_opt_mono vs syh1_cga_mono",
  "wt_cga_mono vs hel2_cga_mono",
  "wt_cga_mono vs syh1_cga_mono",
  "hel2_cga_mono vs syh1_cga_mono"
)
control_comps <- c(
  "WT.0hr vs eS7_WT.0hr",
  "CTRL vs CHX",
  "wt_opt_mono vs wt_non_mono"
)

base_dir <- "testrun/yeast_benchmark"
dir.create(base_dir, showWarnings = FALSE, recursive = TRUE)
```

------------------------------------------------------------------------

</div>

<div id="collision-sets" class="section level1">

# Collision sets

Builds sets for all four disome structures (6I7O, 9F9S, 6T83, 6SV4).
With `set_name` supplied, `ARF_build_collision_sets` automatically
produces merged Rib.Col. and Col.Int. sets (union foreground + fresh
circular-shift Rands) via `.build_joint_sets`.

``` r
rds_all <- file.path(base_dir, "collision_sets_all.rds")

if (file.exists(rds_all)) {
  sets_all <- readRDS(rds_all)
} else {
  sets_all <- ARF::ARF_build_collision_sets(
    PDBid              = c("6I7O", "9F9S", "6T83", "6SV4"),
    target_species     = "sc",
    target_rRNAs_fasta = yeast_fasta,
    output_dir         = file.path(base_dir, "structures"),
    set_name           = c("sc_6I7O", "sc_9F9S", "sc_6T83", "sc_6SV4"),
    overwrite          = FALSE
  )
  saveRDS(sets_all, rds_all)
}

gsea_sets_Collision_ext <- sets_all$gsea_sets_Collision
```

------------------------------------------------------------------------

</div>

<div id="rp-proximity-sets-6i7o-monosome" class="section level1">

# RP proximity sets (6I7O monosome)

The preset `RP_proximity_yeast_df` and `yeast_gsea_sets_RP` are derived
from the 6I7O monosome. We use them directly via `organism = "sc"`.

------------------------------------------------------------------------

</div>

<div id="dricarf-runs-one-per-dataset" class="section level1">

# dricARF runs — one per dataset

Each run is cached to an RDS file. Re-knitting skips already-completed
runs.

``` r
# Restrict each dataset to only the benchmark-relevant comparisons.
# Avoids running uninformative pairs and fixes SRP188933 single-sample crash.
srp_comparisons <- list(
  SRP043036 = list(
    c("CTRL", "ANI"),
    c("CTRL", "M10_3AT"),
    c("CTRL", "M60_3AT"),
    c("CTRL", "CHX")
  ),
  SRP188933 = list(
    c("WT.0hr", "eS7_WT.0hr")
  ),
  SRP278190 = list(
    c("Input.cytosolic",        "Hel2_IPed.cytosolic"),
    c("SRP72p.Input.cytosolic", "SRP72p.Hel2_IPed.cytosolic"),
    c("GIT1p.Input.cytosolic",  "GIT1p.Hel2_IPed.cytosolic")
  ),
  SRP285384 = list(
    c("Mono_Ctrl", "Mono_3AT")
  ),
  SRP347428 = list(
    c("wt_opt_mono",  "wt_non_mono"),
    c("wt_opt_mono",  "wt_cga_mono"),
    c("wt_opt_mono",  "hel2_cga_mono"),
    c("wt_opt_mono",  "syh1_cga_mono"),
    c("wt_cga_mono",  "hel2_cga_mono"),
    c("wt_cga_mono",  "syh1_cga_mono"),
    c("hel2_cga_mono","syh1_cga_mono")
  )
)

results_list <- list()

for (srp in names(tsv)) {
  rds_out <- file.path(base_dir, paste0(srp, "_results.rds"))

  if (file.exists(rds_out)) {
    results_list[[srp]] <- readRDS(rds_out)
    message(srp, ": loaded from cache.")
    next
  }

  message("\n── Running dricARF: ", srp, " ──")
  dir.create(file.path(base_dir, srp), showWarnings = FALSE, recursive = TRUE)
  res <- tryCatch({
    ARF::dricARF(
      samplesFile         = tsv[[srp]],
      rRNAs_fasta         = yeast_fasta,
      organism            = "sc",
      compare             = "group",
      comparisons         = srp_comparisons[[srp]],
      QCplot              = FALSE,
      ssRPSEAplots        = FALSE,
      targetDir           = file.path(base_dir, srp),
      gsea_sets_Collision = gsea_sets_Collision_ext
    )
  }, error = function(e) {
    message(srp, ": FAILED — ", conditionMessage(e))
    NULL
  })

  saveRDS(res, rds_out)
  results_list[[srp]] <- res
  if (!is.null(res)) message(srp, ": done (", nrow(res), " rows).") else message(srp, ": skipped.")
}
```

------------------------------------------------------------------------

</div>

<div id="combine-and-annotate" class="section level1">

# Combine and annotate

``` r
# Pool all results, normalise comparison direction (A vs B = B vs A)
pool_df <- dplyr::bind_rows(lapply(names(results_list), function(srp) {
  res <- results_list[[srp]]
  if (is.null(res) || nrow(res) == 0) return(NULL)
  dplyr::mutate(res, dataset = srp)
}))

if (nrow(pool_df) == 0 || !"comp" %in% names(pool_df))
  stop("pool_df is empty or missing 'comp' column — check dricARF run errors above.")

# Classify comparison type
# comp is stored as "A vs B" (space-separated); also check reverse direction
classify_comp <- function(comp_vec) {
  rev_vec <- sapply(strsplit(comp_vec, " vs ", fixed = TRUE), function(x) {
    if (length(x) == 2) paste(x[2], "vs", x[1]) else comp_vec[1]
  })
  dplyr::case_when(
    comp_vec %in% ext_benchmark_comps | rev_vec %in% ext_benchmark_comps ~ "Ext.Benchmark",
    comp_vec %in% control_comps       | rev_vec %in% control_comps       ~ "Control",
    TRUE ~ "Other"
  )
}

pool_df <- pool_df |>
  dplyr::mutate(
    comp      = gsub("_vs_", " vs ", comp, fixed = TRUE),
    comp_type = classify_comp(comp)
  )

cat("Comparison type counts:\n")
```

    ## Comparison type counts:

``` r
print(table(pool_df$comp_type[!duplicated(pool_df[, c("dataset", "comp", "comp_type")])]
            [pool_df$comp_type[!duplicated(pool_df[, c("dataset", "comp", "comp_type")])] != "Other"]))
```

    ## 
    ##       Control Ext.Benchmark 
    ##             3            13

------------------------------------------------------------------------

</div>

<div id="es2-distributions" class="section level1">

# ES2 distributions

Violin + box plot of RPSEA NES z-score (ES2) across comparison types for
the two merged collision interface sets (Rib.Col. and Col.Int.).

``` r
collision_sets <- c("Rib.Col.", "Col.Int.")

# Rib.Col. and Col.Int. rows, benchmark comparisons only
coll_df <- pool_df |>
  dplyr::filter(Description %in% collision_sets,
                comp_type %in% c("Ext.Benchmark", "Control")) |>
  dplyr::select(dataset, comp, comp_type, set = Description, ES2 = RPSEA.NES_randZ)

# "Others": all RP proximity sets (not collision sets, not Rand*), benchmark comparisons only
others_df <- pool_df |>
  dplyr::filter(
    !Description %in% collision_sets,
    !grepl("^Rand\\d+_", Description),
    !grepl("Col\\.Int\\.|Rib\\.Col\\.|_SAS$", Description),
    comp_type %in% c("Ext.Benchmark", "Control")
  ) |>
  dplyr::select(dataset, comp, comp_type, ES2 = RPSEA.NES_randZ) |>
  dplyr::mutate(set = "Others")

violin_df <- dplyr::bind_rows(coll_df, others_df)
violin_df$set       <- factor(violin_df$set, levels = c("Rib.Col.", "Col.Int.", "Others"))
violin_df$comp_type <- factor(violin_df$comp_type, levels = c("Ext.Benchmark", "Control"))

set_colors <- c("Rib.Col." = "#d73027", "Col.Int." = "#4575b4", "Others" = "grey70")

# Two Wilcoxon comparisons, both one-sided (greater):
#   1. Rib.Col.@EB vs Others@EB   — is Rib.Col. higher than background within Ext.Benchmark?
#   2. Rib.Col.@EB vs Rib.Col.@Control — does the benchmark separation hold?
n_s     <- nlevels(violin_df$set)   # 3: Rib.Col., Col.Int., Others
dodge_w <- 0.9
rc_off  <- (1 - (n_s + 1) / 2) * (dodge_w / n_s)   # Rib.Col. dodge offset  = -0.3
oth_off <- (3 - (n_s + 1) / 2) * (dodge_w / n_s)   # Others   dodge offset  = +0.3

rc_eb   <- violin_df$ES2[violin_df$set == "Rib.Col." & violin_df$comp_type == "Ext.Benchmark"]
oth_eb  <- violin_df$ES2[violin_df$set == "Others"   & violin_df$comp_type == "Ext.Benchmark"]
rc_ctrl <- violin_df$ES2[violin_df$set == "Rib.Col." & violin_df$comp_type == "Control"]

# stars_fn <- function(p) dplyr::case_when(p < 0.001 ~ "***", p < 0.01 ~ "**",
#                                           p < 0.05  ~ "*",   TRUE     ~ "ns")
# pval1  <- wilcox.test(rc_eb, oth_eb,  alternative = "greater")$p.value
# pval2  <- wilcox.test(rc_eb, rc_ctrl, alternative = "greater")$p.value
#
# y_global <- max(c(rc_eb, oth_eb, rc_ctrl), na.rm = TRUE)
#
# sig_df <- dplyr::tibble(
#   stars   = c(stars_fn(pval1), stars_fn(pval2)),
#   x_left  = c(1 + rc_off,  1 + rc_off),
#   x_right = c(1 + oth_off, 2 + rc_off),
#   x_mid   = c((1 + rc_off + 1 + oth_off) / 2, (1 + rc_off + 2 + rc_off) / 2),
#   y_top   = c(y_global + 0.4, y_global + 0.9)
# )

n_df <- violin_df |>
  dplyr::count(comp_type, set) |>
  dplyr::mutate(label = paste0("n=", n))

g_es2 <- ggplot(violin_df, aes(x = comp_type, y = ES2, fill = set)) +
  geom_violin(trim = TRUE, alpha = 0.6, linewidth = 0.4, scale = "width", width = 0.85,
              position = position_dodge(dodge_w)) +
  geom_boxplot(width = 0.1, outlier.shape = NA, alpha = 0.7,
               position = position_dodge(dodge_w)) +
  geom_hline(yintercept = 1,  linetype = "dashed", colour = "grey40", linewidth = 0.6) +
  geom_hline(yintercept = 0,  colour   = "grey30",  linewidth = 0.6) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = 1,
           fill = "#d73027", alpha = 0.06) +
  geom_text(data = n_df,
            aes(x = comp_type, y = -Inf, label = label, group = set),
            position = position_dodge(dodge_w),
            vjust = -0.4, size = 2.8, colour = "grey50") +
  # geom_segment(data = sig_df,
  #              aes(x = x_left, xend = x_right, y = y_top, yend = y_top),
  #              colour = "grey30", linewidth = 0.4, inherit.aes = FALSE) +
  # geom_text(data = sig_df,
  #           aes(x = x_mid, y = y_top, label = stars),
  #           vjust = -0.3, size = 4, fontface = "bold", colour = "grey20",
  #           inherit.aes = FALSE) +
  scale_fill_manual(values = set_colors, name = "Gene set") +
  labs(x = NULL, y = "ES2 (RPSEA NES z-score)",
       title = "dricARF: Yeast benchmark, 5 datasets\n4 structures (6I7O + 6SV4 + 6T83 + 9F9S)",
       subtitle = "Ext.Benchmark: collision expected; Control: no collision expected") +
  theme_bw(base_size = 11) +
  theme(panel.grid.major.x = element_blank(),
        axis.text.x = element_text(face = "bold", size = 11),
        legend.position = "right")

print(g_es2)
```

<img
src="figures/yeast_dricARF_benchmark/3757dc2f32ae609d24a2ddd5e9a2282b23b137b8.png"
width="768" />

``` r
ggplot2::ggsave(file.path(base_dir, "ES2_distribution_yeast_benchmark.pdf"),
                plot = g_es2, width = 7, height = 5, device = "pdf")
```

``` r
# # Rib.Col. only: Ext.Benchmark vs Control bracket
# sig_facet <- dplyr::tibble(
#   set   = factor("Rib.Col.", levels = c("Rib.Col.", "Col.Int.")),
#   stars = stars_fn(pval2),
#   y_top = max(c(rc_eb, rc_ctrl), na.rm = TRUE) + 0.4
# )

# Supplemental: facet by gene set, x-axis = comparison type, coloured by dataset
g_facet <- ggplot(violin_df |> dplyr::filter(set != "Others"),
                  aes(x = comp_type, y = ES2, colour = dataset)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey40", linewidth = 0.5) +
  geom_hline(yintercept = 0, colour = "grey30", linewidth = 0.5) +
  # geom_segment(data = sig_facet,
  #              aes(x = 1, xend = 2, y = y_top, yend = y_top),
  #              colour = "grey30", linewidth = 0.4, inherit.aes = FALSE) +
  # geom_text(data = sig_facet,
  #           aes(x = 1.5, y = y_top, label = stars),
  #           vjust = -0.3, size = 4, fontface = "bold", colour = "grey20",
  #           inherit.aes = FALSE) +
  facet_wrap(~set, ncol = 2) +
  labs(x = NULL, y = "ES2", colour = "Dataset",
       title = "Per-comparison ES2 by dataset and set type") +
  theme_bw(base_size = 10) +
  theme(panel.grid.major.x = element_blank(),
        strip.background = element_rect(fill = "grey92"))

print(g_facet)
```

<img
src="figures/yeast_dricARF_benchmark/482b37c3af56e3fd95aef0ba1e069b7e56552844.png"
width="960" />

``` r
ggplot2::ggsave(file.path(base_dir, "ES2_per_comparison_yeast_benchmark.pdf"),
                plot = g_facet, width = 8, height = 4, device = "pdf")
```

------------------------------------------------------------------------

</div>

<div id="structure-specific-sets" class="section level1">

# Structure-specific sets

One panel per structure; Rib.Col. and Col.Int. set specific to each
disome/trisome. P-value bracket: Rib.Col. Ext.Benchmark vs Control
(one-sided Wilcoxon).

``` r
struct_df <- pool_df |>
  dplyr::filter(
    grepl("^sc_(6I7O|6SV4|6T83|9F9S)_(Rib\\.Col\\.|Col\\.Int\\.)$", Description),
    comp_type %in% c("Ext.Benchmark", "Control")
  ) |>
  dplyr::mutate(
    structure = sub("^sc_([^_]+)_.*$",  "\\1", Description),
    set       = sub("^sc_[^_]+_(.+)$",  "\\1", Description)
  ) |>
  dplyr::select(dataset, comp, comp_type, structure, set, ES2 = RPSEA.NES_randZ)

struct_lvls <- c("6I7O", "9F9S", "6T83", "6SV4", "Merged")
set_lvls <- c("Rib.Col.", "Col.Int.", "Others")
struct_df$structure <- factor(struct_df$structure, levels = struct_lvls)
struct_df$set       <- factor(struct_df$set,       levels = set_lvls)
struct_df$comp_type <- factor(struct_df$comp_type, levels = c("Ext.Benchmark", "Control"))

# Merged panel: Rib.Col. + Col.Int. + Others (RP sets)
merged_panel <- dplyr::bind_rows(coll_df, others_df) |>
  dplyr::mutate(structure = factor("Merged", levels = struct_lvls))
merged_panel$set       <- factor(merged_panel$set,       levels = set_lvls)
merged_panel$comp_type <- factor(merged_panel$comp_type, levels = c("Ext.Benchmark", "Control"))

combined_df <- dplyr::bind_rows(struct_df, merged_panel)
combined_df$structure <- factor(combined_df$structure, levels = struct_lvls)

dodge_w_s <- 0.7

# # Per-panel Wilcoxon: Rib.Col. Ext.Benchmark vs Control
# n_s_str  <- 2L
# rc_off_s <- (1 - (n_s_str + 1) / 2) * (dodge_w_s / n_s_str)   # = -0.175
# sig_struct <- dplyr::bind_rows(lapply(struct_lvls, function(s) {
#   x_eb   <- combined_df$ES2[combined_df$structure == s & combined_df$set == "Rib.Col." &
#                              combined_df$comp_type == "Ext.Benchmark"]
#   x_ctrl <- combined_df$ES2[combined_df$structure == s & combined_df$set == "Rib.Col." &
#                              combined_df$comp_type == "Control"]
#   if (length(x_eb) < 2 || length(x_ctrl) < 2) return(NULL)
#   pval <- wilcox.test(x_eb, x_ctrl, alternative = "greater")$p.value
#   dplyr::tibble(structure = factor(s, levels = struct_lvls),
#                 stars   = stars_fn(pval),
#                 y_top   = max(c(x_eb, x_ctrl), na.rm = TRUE) + 0.4,
#                 x_left  = 1 + rc_off_s,
#                 x_right = 2 + rc_off_s,
#                 x_mid   = 1.5 + rc_off_s)
# }))

# n per comp_type per panel (comparisons, not observations)
n_df_struct <- combined_df |>
  dplyr::distinct(structure, comp_type, comp) |>
  dplyr::count(structure, comp_type) |>
  dplyr::mutate(label = paste0("n=", n))

g_struct <- ggplot(combined_df, aes(x = comp_type, y = ES2, fill = set)) +
  geom_violin(trim = TRUE, alpha = 0.6, linewidth = 0.4, scale = "width", width = 0.75,
              position = position_dodge(dodge_w_s)) +
  geom_boxplot(width = 0.1, outlier.shape = NA, alpha = 0.7,
               position = position_dodge(dodge_w_s)) +
  geom_hline(yintercept = 1,  linetype = "dashed", colour = "grey40", linewidth = 0.5) +
  geom_hline(yintercept = 0,  colour   = "grey30",  linewidth = 0.5) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = 1,
           fill = "#d73027", alpha = 0.06) +
  geom_text(data = n_df_struct,
            aes(x = comp_type, y = -Inf, label = label),
            vjust = -0.4, size = 2.5, colour = "grey50",
            inherit.aes = FALSE) +
  # geom_segment(data = sig_struct,
  #              aes(x = x_left, xend = x_right, y = y_top, yend = y_top),
  #              colour = "grey30", linewidth = 0.4, inherit.aes = FALSE) +
  # geom_text(data = sig_struct,
  #           aes(x = x_mid, y = y_top, label = stars),
  #           vjust = -0.3, size = 4, fontface = "bold", colour = "grey20",
  #           inherit.aes = FALSE) +
  scale_x_discrete(labels = c("Ext.Benchmark" = "Ext.Bench.", "Control" = "Control")) +
  scale_fill_manual(values = c("Rib.Col." = "#d73027", "Col.Int." = "#4575b4",
                               "Others"   = "grey70"),
                    name = "Gene set") +
  facet_wrap(~ structure, ncol = 5) +
  labs(x = NULL, y = "ES2 (RPSEA NES z-score)",
       title = "dricARF: Yeast benchmark, structure-specific sets (6I7O + 6SV4 + 6T83 + 9F9S) + Merged",
       subtitle = "Ext.Benchmark: collision expected; Control: no collision expected") +
  theme_bw(base_size = 8) +
  theme(panel.grid.major.x = element_blank(),
        axis.text.x = element_text(face = "bold", size = 8),
        legend.position = "bottom",
        strip.background = element_rect(fill = "grey92"),
        strip.text = element_text(face = "bold", size = 8))

print(g_struct)
```

<img
src="figures/yeast_dricARF_benchmark/dad44189dab3acb2bacaa013f607327a0aaeb730.png"
width="1152" />

``` r
ggplot2::ggsave(file.path(base_dir, "ES2_distribution_yeast_struct_benchmark.pdf"),
                plot = g_struct, width = 157.5, height = 70, units = "mm", device = "pdf")
```

------------------------------------------------------------------------

</div>

<div id="summary-table" class="section level1">

# Summary table

``` r
summary_df <- coll_df |>
  dplyr::group_by(set, comp_type) |>
  dplyr::summarise(
    n       = dplyr::n(),
    median_ES2 = median(ES2, na.rm = TRUE),
    pct_gt1    = mean(ES2 >= 1, na.rm = TRUE) * 100,
    .groups = "drop"
  )

knitr::kable(summary_df, digits = 2,
             caption = "ES2 summary: median and % comparisons with ES2 ≥ 1 by set and comparison type")
```

| set      | comp_type     |   n | median_ES2 | pct_gt1 |
|:---------|:--------------|----:|-----------:|--------:|
| Col.Int. | Control       |   3 |       0.81 |    0.00 |
| Col.Int. | Ext.Benchmark |  13 |       0.53 |   30.77 |
| Rib.Col. | Control       |   3 |       0.02 |    0.00 |
| Rib.Col. | Ext.Benchmark |  13 |       1.33 |   61.54 |

ES2 summary: median and % comparisons with ES2 ≥ 1 by set and comparison
type

</div>

</div>

</div>

</div>
