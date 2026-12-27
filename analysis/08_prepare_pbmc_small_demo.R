# 08_prepare_pbmc_small_demo.R
#
# Stages the 80-cell Seurat example dataset (SeuratObject::pbmc_small) as inputs for a side-by-side comparison of the
# OLD KnnSleepwalk pages and the NEW hover viewers: with only 80 cells every highlighted neighbour can be compared by eye.
#   temp/pbmc_small/pcs.rds              80 x 19 PC matrix (cell ids as row names), the object's own PCA
#   temp/pbmc_small/tsne.rds             80 x 2 t-SNE stored in the object (Seurat's, not recomputed)
#   temp/pbmc_small/cell_annotations.csv cell + the object's annotation columns
# UMAP is computed later by the CLI (uwot, first 10 PCs, seed 1). Nothing is modified; outputs are STAGED, not final.
#
#   unset R_LIBS_USER R_LIBS_SITE R_LIBS
#   TMPDIR=$PWD/temp/scratch/rtmp /path/to/r_env/bin/Rscript \
#       --vanilla analysis/08_prepare_pbmc_small_demo.R

.libPaths("/path/to/r_env_rlibs")

out_dir <- "temp/pbmc_small"
stopifnot("staged files already exist; refusing to overwrite" = !file.exists(file.path(out_dir, "pcs.rds")))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

pbmc <- SeuratObject::pbmc_small
pcs  <- SeuratObject::Embeddings(pbmc, "pca")
tsne <- SeuratObject::Embeddings(pbmc, "tsne")
stopifnot(
  "expected 80 cells" = ncol(pbmc) == 80L,
  "PC rows must be the cell ids" = identical(rownames(pcs), colnames(pbmc)),
  "t-SNE rows must be the cell ids in the same order" = identical(rownames(tsne), colnames(pbmc))
)

annotations <- pbmc@meta.data |>
  tibble::as_tibble(rownames = "cell") |>
  dplyr::transmute(cell,
                   groups = as.character(groups),
                   letter_idents = as.character(letter.idents),
                   cluster_res0.8 = paste0("c", as.character(RNA_snn_res.0.8)),
                   cluster_res1 = paste0("c", as.character(RNA_snn_res.1)))
stopifnot("annotation rows must follow the cell order" = identical(annotations$cell, colnames(pbmc)))

saveRDS(pcs, file.path(out_dir, "pcs.rds"))
saveRDS(tsne, file.path(out_dir, "tsne.rds"))
readr::write_csv(annotations, file.path(out_dir, "cell_annotations.csv"))
annotations |> dplyr::count(groups, cluster_res1) |> print()
cat("staged:", file.path(out_dir, c("pcs.rds", "tsne.rds", "cell_annotations.csv")), "\n")

sessionInfo()

# -----------------------------------------------------------------------------
# sessionInfo() captured 2026-11-03 from the run that produced these outputs.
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
#  [1] crayon_1.5.3        vctrs_0.7.3         cli_3.6.6
#  [4] progressr_1.1.0     rlang_1.3.0         generics_0.1.4
#  [7] dotCall64_1.2       bit_4.6.0           glue_1.8.1
# [10] future.apply_1.21.0 listenv_1.1.0       hms_1.1.4
# [13] sp_2.2-4            grid_4.5.3          tibble_3.3.1
# [16] tzdb_0.5.0          SeuratObject_5.4.0  lifecycle_1.0.5
# [19] compiler_4.5.3      dplyr_1.2.1         codetools_0.2-20
# [22] Rcpp_1.1.2          pkgconfig_2.0.3     future_1.80.0
# [25] lattice_0.22-9      digest_0.6.39       R6_2.6.1
# [28] utf8_1.2.6          readr_2.2.0         tidyselect_1.2.1
# [31] vroom_1.7.1         pillar_1.11.1       parallelly_1.50.0
# [34] parallel_4.5.3      spam_2.11-4         magrittr_2.0.5
# [37] Matrix_1.7-5        bit64_4.8.6         tools_4.5.3
# [40] globals_0.20.0
#
# Execution:
#   unset R_LIBS_USER R_LIBS_SITE R_LIBS
#   TMPDIR=$PWD/temp/scratch/rtmp /path/to/r_env/bin/Rscript --vanilla analysis/08_prepare_pbmc_small_demo.R
# -----------------------------------------------------------------------------
