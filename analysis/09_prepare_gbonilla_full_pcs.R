# 09_prepare_gbonilla_full_pcs.R
#
# Garcia-Bonilla et al. 2023 mouse-brain Seurat object, ALL 43,269 cells (no subsampling): the SAME preprocessing as
# analysis/03 and 05 (NormalizeData, 2,000 vst variable features, ScaleData, RunPCA with 30 PCs, seed 1) -> PC matrix
# used as the REFERENCE space for the full-dataset hover viewer, plus the annotation columns shown in the viewer.
# No batch integration (samples are the batches; confounded with treatment and replicate), as in the earlier analyses.
# The input object is read in place from r_objects/ (copy of the supplied object, md5-verified) and never modified. Outputs are STAGED under temp/gbonilla_full/.
#
#   unset R_LIBS_USER R_LIBS_SITE R_LIBS
#   TMPDIR=$PWD/temp/scratch/rtmp /path/to/r_env/bin/Rscript \
#       --vanilla analysis/09_prepare_gbonilla_full_pcs.R

.libPaths("/path/to/r_env_rlibs")

params <- list(
  input_rds = "r_objects/GBonilla_seurat.RDS",
  n_variable_features = 2000L,
  n_pcs_computed = 30L,
  seed = 1L,
  annotation_columns = c("main_cell_types", "sub.celltype", "treatment", "sample", "Replicate"),
  out_dir = "temp/gbonilla_full"
)
stopifnot(
  "input object not found" = file.exists(params$input_rds),
  "staged files already exist; refusing to overwrite" = !file.exists(file.path(params$out_dir, "pcs.rds"))
)
dir.create(params$out_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(params$seed)
tick <- Sys.time()
stamp_fn <- function(what) cat(sprintf("[%5.1f min] %s\n", as.numeric(difftime(Sys.time(), tick, units = "mins")), what))

obj <- readRDS(params$input_rds)
stopifnot("expected the 14,316 x 43,269 object" = identical(as.integer(dim(obj)), c(14316L, 43269L)))
stamp_fn("object loaded")

obj <- obj |>
  Seurat::NormalizeData(verbose = FALSE) |>
  Seurat::FindVariableFeatures(selection.method = "vst", nfeatures = params$n_variable_features, verbose = FALSE)
stamp_fn("normalised, variable features found")
obj <- obj |>
  Seurat::ScaleData(verbose = FALSE) |>
  Seurat::RunPCA(npcs = params$n_pcs_computed, seed.use = params$seed, verbose = FALSE)
stamp_fn("scaled, PCA done")

pcs <- SeuratObject::Embeddings(obj, "pca")
annotations <- obj@meta.data |>
  tibble::as_tibble(rownames = "cell") |>
  dplyr::select(cell, dplyr::all_of(params$annotation_columns))
stopifnot(
  "PC matrix must be cells x PCs" = all(as.integer(dim(pcs)) == c(43269L, params$n_pcs_computed)),
  "PC row names must equal the cell ids" = identical(rownames(pcs), colnames(obj)),
  "PC matrix must be finite" = all(is.finite(pcs)),
  "annotation rows must follow the PC rows" = identical(annotations$cell, rownames(pcs)),
  "cell ids must be unique" = !anyDuplicated(rownames(pcs))
)
saveRDS(pcs, file.path(params$out_dir, "pcs.rds"))
readr::write_csv(annotations, file.path(params$out_dir, "cell_annotations.csv"))
annotations |> dplyr::count(treatment, name = "cells") |> print()
cat("distinct PC rows (first 10 PCs):", nrow(dplyr::distinct(tibble::as_tibble(pcs[, 1:10]))), "of", nrow(pcs), "\n")
stamp_fn("staged pcs.rds and cell_annotations.csv")

sessionInfo()

# -----------------------------------------------------------------------------
# sessionInfo() captured 2026-11-03 from the run that produced these outputs (27 s, 3.2 GB peak).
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
#  [52] dichromat_2.0-1        abind_1.4-8            spatstat.random_3.5-2
#  [55] codetools_0.2-20       miniUI_0.1.2           spatstat.explore_3.8-3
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
#   TMPDIR=$PWD/temp/scratch/rtmp /path/to/r_env/bin/Rscript --vanilla analysis/09_prepare_gbonilla_full_pcs.R
# -----------------------------------------------------------------------------
