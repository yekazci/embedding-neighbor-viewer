# 05_prepare_gbonilla_10k_pcs.R
#
# Project-specific step: Garcia-Bonilla et al. 2023 mouse-brain Seurat object -> sample-stratified
# subsample (834 cells x 12 samples = 10,008 cells) -> the SAME preprocessing as analysis/01 (pbmc3k):
# NormalizeData, 2,000 vst variable features, ScaleData, RunPCA(30 PCs) -> PC matrix used as the
# high-dimensional REFERENCE space for the KnnSleepwalk distortion analysis.
#
# Choices (researcher-approved): subset FIRST, stratified by `sample`; no batch integration (samples
# are the batches and are confounded with treatment/replicate); parameters are the Seurat tutorial
# conventions, not tuned. The input object is read in place from temp/ and is never modified.
#
# Run from the project root:
#   unset R_LIBS_USER R_LIBS_SITE R_LIBS
#   TMPDIR=$PWD/temp/scratch/rtmp /path/to/r_env/bin/Rscript \
#       --vanilla analysis/05_prepare_gbonilla_10k_pcs.R
#
# Outputs are STAGED under temp/gbonilla_10k/ (not final).
# Deliberate near-duplicate of analysis/03 (225 cells per sample): the analysis scripts are the
# per-dataset computational record; only the parameters below differ.

.libPaths("/path/to/r_env_rlibs")

params <- list(
  input_rds = "temp/GBonilla_seurat.RDS",
  stratum_column = "sample",
  cells_per_stratum = 834L,
  n_variable_features = 2000L,
  n_pcs_computed = 30L,
  seed = 1L,
  out_dir = "temp/gbonilla_10k"
)

stopifnot(
  "input object not found" = file.exists(params$input_rds),
  "staged files already exist; refusing to overwrite" = !file.exists(file.path(params$out_dir, "pcs.rds"))
)
dir.create(params$out_dir, recursive = TRUE, showWarnings = FALSE)

full <- readRDS(params$input_rds)
stopifnot("expected the 14,316 x 43,269 object" = identical(as.integer(dim(full)), c(14316L, 43269L)))

# ---- stratified subsample: fixed seed, `cells_per_stratum` random cells from each sample -----------
set.seed(params$seed)
meta <- full@meta.data |> tibble::as_tibble(rownames = "cell")
picked <- meta |>
  dplyr::group_by(.data[[params$stratum_column]]) |>
  dplyr::slice_sample(n = params$cells_per_stratum) |>
  dplyr::ungroup()
n_strata <- dplyr::n_distinct(meta[[params$stratum_column]])
stopifnot(
  "subsample size is not strata x cells_per_stratum" = nrow(picked) == n_strata * params$cells_per_stratum,
  "cell ids must be unique" = !anyDuplicated(picked$cell),
  "every stratum must contribute exactly cells_per_stratum cells" =
    all(dplyr::count(picked, .data[[params$stratum_column]])$n == params$cells_per_stratum)
)

obj <- subset(full, cells = picked$cell)
rm(full); invisible(gc())

# ---- same calls as analysis/01_prepare_pbmc3k_pcs.R -----------------------------------------------
obj <- obj |>
  Seurat::NormalizeData(verbose = FALSE) |>
  Seurat::FindVariableFeatures(selection.method = "vst", nfeatures = params$n_variable_features, verbose = FALSE) |>
  Seurat::ScaleData(verbose = FALSE) |>
  Seurat::RunPCA(npcs = params$n_pcs_computed, seed.use = params$seed, verbose = FALSE)

pcs <- SeuratObject::Embeddings(obj, "pca")
stopifnot(
  "PC matrix must be cells x PCs" = all(as.integer(dim(pcs)) == c(nrow(picked), params$n_pcs_computed)),
  "PC row names must equal the cell ids" = setequal(rownames(pcs), picked$cell),
  "PC matrix must be finite" = all(is.finite(pcs))
)
pcs <- pcs[picked$cell, , drop = FALSE]   # same order as the annotation table

annotations <- picked |>
  dplyr::select(cell, sample, treatment, Replicate, main_cell_types, sub.celltype, nCount_RNA, nFeature_RNA)
stopifnot("annotation order must match the PC matrix" = identical(annotations$cell, rownames(pcs)))

saveRDS(pcs, file.path(params$out_dir, "pcs.rds"))
readr::write_csv(annotations, file.path(params$out_dir, "cell_annotations.csv"))

annotations |> dplyr::count(treatment, sample) |> print(n = 20)
annotations |> dplyr::count(main_cell_types, name = "n_cells") |> dplyr::arrange(dplyr::desc(n_cells)) |> print(n = 20)
pcs |>
  tibble::as_tibble(rownames = "cell") |>
  tidyr::pivot_longer(-cell, names_to = "pc", values_to = "value") |>
  dplyr::group_by(pc) |>
  dplyr::summarise(sd = stats::sd(value), .groups = "drop") |>
  dplyr::arrange(dplyr::desc(sd)) |>
  dplyr::slice_head(n = 5) |>
  print()
cat("staged:", file.path(params$out_dir, c("pcs.rds", "cell_annotations.csv")), "\n")
cat("cells:", nrow(pcs), " PCs:", ncol(pcs), "\n")

sessionInfo()

# ─────────────────────────────────────────────────────────────────────────────
# sessionInfo() captured 2026-11-01 from the run that produced these outputs.
# Pasted back because the console record does not persist in the file.
#
# R version 4.5.3 (2026-03-11)
# Platform: x86_64-conda-linux-gnu
# Running under: Red Hat Enterprise Linux 9.6 (Plow)
#
# Matrix products: default
# BLAS/LAPACK: /path/to/r_env/lib/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0
#
# locale:
#  [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8
#  [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8
#  [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C
# [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C
#
# time zone: Europe/Berlin
# tzcode source: system (glibc)
#
# attached base packages:
# [1] stats     graphics  grDevices utils     datasets  methods   base
#
# loaded via a namespace (and not attached):
#   [1] deldir_2.0-4           pbapply_1.7-5          gridExtra_2.3.1
#   [4] rlang_1.3.0            magrittr_2.0.5         RcppAnnoy_0.0.23
#   [7] otel_0.2.0             matrixStats_1.5.0      ggridges_0.5.7
#  [10] compiler_4.5.3         spatstat.geom_3.8-3    png_0.1-9
#  [13] vctrs_0.7.3            reshape2_1.4.5         stringr_1.6.0
#  [16] crayon_1.5.3           pkgconfig_2.0.3        fastmap_1.2.0
#  [19] utf8_1.2.6             promises_1.5.0         tzdb_0.5.0
#  [22] bit_4.6.0              purrr_1.2.2            jsonlite_2.0.0
#  [25] goftest_1.2-3          later_1.4.8            spatstat.utils_3.2-5
#  [28] irlba_2.4.1            parallel_4.5.3         cluster_2.1.8.2
#  [31] R6_2.6.1               ica_1.0-3              stringi_1.8.9
#  [34] RColorBrewer_1.1-3     spatstat.data_3.1-9    reticulate_1.47.0
#  [37] parallelly_1.50.0      spatstat.univar_3.2-0  lmtest_0.9-40
#  [40] scattermore_1.2        Rcpp_1.1.2             tensor_1.5.1
#  [43] future.apply_1.21.0    zoo_1.9-1              readr_2.2.0
#  [46] sctransform_0.4.3      httpuv_1.6.17          Matrix_1.7-5
#  [49] splines_4.5.3          igraph_2.3.4           tidyselect_1.2.1
#  [52] dichromat_2.0-1        abind_1.4-8            codetools_0.2-20
#  [55] spatstat.random_3.5-2  miniUI_0.1.2           spatstat.explore_3.8-3
#  [58] listenv_1.1.0          lattice_0.22-9         tibble_3.3.1
#  [61] plyr_1.8.9             withr_3.0.3            shiny_1.14.0
#  [64] S7_0.2.2               ROCR_1.0-12            Rtsne_0.17
#  [67] future_1.80.0          fastDummies_1.7.6      survival_3.8-6
#  [70] polyclip_1.10-7        fitdistrplus_1.2-6     pillar_1.11.1
#  [73] Seurat_5.6.0           KernSmooth_2.23-26     plotly_4.12.1
#  [76] generics_0.1.4         vroom_1.7.1            RcppHNSW_0.7.0
#  [79] sp_2.2-4               hms_1.1.4              ggplot2_4.0.3
#  [82] scales_1.4.0           globals_0.20.0         xtable_1.8-8
#  [85] glue_1.8.1             tools_4.5.3            data.table_1.18.6.1
#  [88] RSpectra_0.16-2        RANN_2.6.3             dotCall64_1.2
#  [91] cowplot_1.2.0          grid_4.5.3             tidyr_1.3.2
#  [94] nlme_3.1-169           patchwork_1.3.2        cli_3.6.6
#  [97] spatstat.sparse_3.2-0  spam_2.11-4            viridisLite_0.4.3
# [100] dplyr_1.2.1            uwot_0.2.5             gtable_0.3.6
# [103] digest_0.6.39          progressr_1.1.0        ggrepel_0.9.8
# [106] htmlwidgets_1.6.4      SeuratObject_5.4.0     farver_2.1.2
# [109] htmltools_0.5.9        lifecycle_1.0.5        httr_1.4.9
# [112] mime_0.13              bit64_4.8.6            MASS_7.3-65
#
# Execution:
#   unset R_LIBS_USER R_LIBS_SITE R_LIBS
#   TMPDIR=$PWD/temp/scratch/rtmp /path/to/r_env/bin/Rscript --vanilla analysis/05_prepare_gbonilla_10k_pcs.R
# ─────────────────────────────────────────────────────────────────────────────
