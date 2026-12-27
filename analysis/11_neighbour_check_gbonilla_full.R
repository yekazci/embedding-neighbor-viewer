# 11_neighbour_check_gbonilla_full.R
#
# Independent reference for the FULL Garcia-Bonilla hover viewer (43,269 cells): neighbour sets from a kd-tree search
# (RANN::nn2, exact Euclidean) in both spaces (the 2D picture and the first 10 PCs) for k = 10 and k = 100, for ALL cells.
# Per cell: neighbours in each space, shared neighbours (the cell itself removed), and flags for exact ties at the k-th
# distance (where RANN picks arbitrarily among tied cells). The dense N x N matrices of the KnnSleepwalk pages are impossible at
# this size, so this is the largest-scale cross-check available; tests/test_knn_hover_viewer_full_gbonilla.py compares it with
# the viewer's own rule (brute force, applied to the data inside the built pages).
# Output (STAGED): temp/gbonilla_full/per_cell_rann.csv
#
#   unset R_LIBS_USER R_LIBS_SITE R_LIBS
#   TMPDIR=$PWD/temp/scratch/rtmp /path/to/r_env/bin/Rscript \
#       --vanilla analysis/11_neighbour_check_gbonilla_full.R

.libPaths("/path/to/r_env_rlibs")

params <- list(pcs = "temp/gbonilla_full/pcs.rds", embeddings = "temp/gbonilla_full/embeddings.rds",
               n_pcs = 10L, ks = c(10L, 100L), out = "temp/gbonilla_full/per_cell_rann.csv")
stopifnot("inputs not found" = all(file.exists(c(params$pcs, params$embeddings))),
          "output exists; refusing to overwrite" = !file.exists(params$out))
tick <- Sys.time()
stamp_fn <- function(what) cat(sprintf("[%5.1f min] %s\n", as.numeric(difftime(Sys.time(), tick, units = "mins")), what), flush = TRUE)

pcs <- readRDS(params$pcs)[, seq_len(params$n_pcs), drop = FALSE]
embeddings <- readRDS(params$embeddings)
stopifnot("embedding rows must follow the PC rows" = all(purrr::map_lgl(embeddings, \(e) identical(rownames(e), rownames(pcs)))))

# neighbour index lists (cell itself first) and tie flags from one kd-tree query per matrix and k
knn_fn <- function(mat, k) {
  res <- RANN::nn2(mat, k = k + 1L)                         # k + 1 columns: the (k+1)-th distance exposes a tie at the k-th place
  list(idx = res$nn.idx[, seq_len(k), drop = FALSE],
       tie = res$nn.dists[, k] == res$nn.dists[, k + 1L])
}

per_cell <- purrr::map(params$ks, \(k) {
  ref <- knn_fn(pcs, k)
  purrr::imap(embeddings, \(emb, name) {
    pic <- knn_fn(emb, k)
    tibble::tibble(
      embedding = name, k = k, cell = rownames(pcs),
      n_embedding = k - 1L, n_reference = k - 1L,
      n_shared = purrr::map_int(seq_len(nrow(pcs)), \(i) length(intersect(pic$idx[i, ], ref$idx[i, ])) - 1L),
      tie_picture = pic$tie, tie_reference = ref$tie)
  }) |> dplyr::bind_rows()
}) |> dplyr::bind_rows()
stamp_fn("kd-tree neighbours done")

stopifnot("expected 2 k x 2 embeddings x 43,269 rows" = nrow(per_cell) == 2L * 2L * 43269L)
readr::write_csv(per_cell, params$out)
per_cell |>
  dplyr::group_by(embedding, k) |>
  dplyr::summarise(cells = dplyr::n(), mean_frac_kept = mean(n_shared / n_reference),
                   tie_cells_picture = sum(tie_picture), tie_cells_reference = sum(tie_reference), .groups = "drop") |>
  print()
stamp_fn("saved per_cell_rann.csv")

sessionInfo()

# -----------------------------------------------------------------------------
# sessionInfo() captured 2026-11-03 from the run that produced these outputs (17 s).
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
#  [1] utf8_1.2.6       R6_2.6.1         bit_4.6.0        tidyselect_1.2.1
#  [5] tzdb_0.5.0       magrittr_2.0.5   glue_1.8.1       tibble_3.3.1
#  [9] parallel_4.5.3   pkgconfig_2.0.3  bit64_4.8.6      dplyr_1.2.1
# [13] generics_0.1.4   lifecycle_1.0.5  readr_2.2.0      cli_3.6.6
# [17] vctrs_0.7.3      RANN_2.6.3       compiler_4.5.3   tools_4.5.3
# [21] purrr_1.2.2      hms_1.1.4        pillar_1.11.1    crayon_1.5.3
# [25] rlang_1.3.0      vroom_1.7.1
#
# Execution:
#   unset R_LIBS_USER R_LIBS_SITE R_LIBS
#   TMPDIR=$PWD/temp/scratch/rtmp /path/to/r_env/bin/Rscript --vanilla analysis/11_neighbour_check_gbonilla_full.R
# -----------------------------------------------------------------------------
