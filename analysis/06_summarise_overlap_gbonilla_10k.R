# 06_summarise_overlap_gbonilla_10k.R
#
# Descriptive summary of how well each embedding (UMAP, t-SNE) preserves the PC-space k nearest
# neighbours of the Garcia-Bonilla 10,008-cell subsample, split by biology: all cells, main cell type,
# treatment and sample, for k = 10 and k = 100.
#
# Inputs (staged by analysis/03 and the CLI runs):
#   temp/gbonilla_10k/cell_annotations.csv
#   temp/gbonilla_10k/run_k10/gbonilla10k_overlap.csv,
#   temp/gbonilla_10k/run_k100/gbonilla10k_k100_overlap.csv
# Output (STAGED, not final): temp/gbonilla_10k/overlap_by_group.csv
# Near-duplicate of analysis/04 on purpose (per-dataset computational record); only paths and the
# expected cell count differ.
#
# Descriptive only: groups with fewer than `small_n` cells are flagged, never dropped.
#
# Run from the project root:
#   unset R_LIBS_USER R_LIBS_SITE R_LIBS
#   TMPDIR=$PWD/temp/scratch/rtmp /path/to/r_env/bin/Rscript \
#       --vanilla analysis/06_summarise_overlap_gbonilla_10k.R

.libPaths("/path/to/r_env_rlibs")

params <- list(
  annotations = "temp/gbonilla_10k/cell_annotations.csv",
  overlap_files = c(`10` = "temp/gbonilla_10k/run_k10/gbonilla10k_overlap.csv",
                    `100` = "temp/gbonilla_10k/run_k100/gbonilla10k_k100_overlap.csv"),
  grouping_columns = c("main_cell_types", "treatment", "sample"),
  small_n = 30L,
  out_file = "temp/gbonilla_10k/overlap_by_group.csv"
)
stopifnot(
  "input files must exist" = all(file.exists(c(params$annotations, params$overlap_files))),
  "output exists; refusing to overwrite" = !file.exists(params$out_file)
)

annotations <- readr::read_csv(params$annotations, show_col_types = FALSE)
stopifnot("annotation cell ids must be unique" = !anyDuplicated(annotations$cell))

overlap <- purrr::imap(params$overlap_files, \(path, k) {
  readr::read_csv(path, show_col_types = FALSE) |> dplyr::mutate(k = as.integer(k), .before = 1)
}) |> dplyr::bind_rows()

# cardinality is stated: one overlap row per (k, embedding, cell) maps to exactly one annotation row
joined <- dplyr::left_join(overlap, annotations, by = "cell", relationship = "many-to-one")
stopifnot(
  "the join changed the row count" = nrow(joined) == nrow(overlap),
  "every overlap row must find its annotation" = !anyNA(joined$sample),
  "expected 2 k x 2 embeddings x all annotated cells (10,008)" = nrow(joined) == 2L * 2L * nrow(annotations)
)

long <- joined |>
  dplyr::mutate(all_cells = "all") |>
  tidyr::pivot_longer(c(all_cells, dplyr::all_of(params$grouping_columns)),
                      names_to = "grouping", values_to = "group")
stopifnot("pivot_longer must give 4 rows per input row" = nrow(long) == 4L * nrow(joined))

summary_tbl <- long |>
  dplyr::group_by(k, embedding, grouping, group) |>
  dplyr::summarise(n_cells = dplyr::n(),
                   mean_frac_preserved = mean(frac_reference_preserved),
                   median_frac_preserved = stats::median(frac_reference_preserved),
                   mean_jaccard = mean(jaccard),
                   .groups = "drop") |>
  dplyr::mutate(small_group = n_cells < params$small_n) |>
  dplyr::arrange(k, embedding, grouping, dplyr::desc(n_cells))

readr::write_csv(summary_tbl, params$out_file)

cat("rows:", nrow(summary_tbl), "| small groups (n <", params$small_n, "):", sum(summary_tbl$small_group), "\n\n")
cat("overall and by treatment (mean fraction of PC neighbours preserved):\n")
summary_tbl |>
  dplyr::filter(grouping %in% c("all_cells", "treatment")) |>
  dplyr::select(k, embedding, group, n_cells, mean_frac_preserved) |>
  tidyr::pivot_wider(names_from = embedding, values_from = mean_frac_preserved) |> print(n = 20)
cat("\nby main cell type, k = 10:\n")
summary_tbl |>
  dplyr::filter(grouping == "main_cell_types", k == 10L) |>
  dplyr::select(embedding, group, n_cells, mean_frac_preserved, small_group) |>
  tidyr::pivot_wider(names_from = embedding, values_from = mean_frac_preserved) |> print(n = 20)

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
#  [1] utf8_1.2.6       tidyr_1.3.2      R6_2.6.1         tidyselect_1.2.1
#  [5] bit_4.6.0        tzdb_0.5.0       magrittr_2.0.5   glue_1.8.1
#  [9] tibble_3.3.1     parallel_4.5.3   pkgconfig_2.0.3  generics_0.1.4
# [13] dplyr_1.2.1      bit64_4.8.6      lifecycle_1.0.5  readr_2.2.0
# [17] cli_3.6.6        vctrs_0.7.3      withr_3.0.3      compiler_4.5.3
# [21] purrr_1.2.2      tools_4.5.3      hms_1.1.4        pillar_1.11.1
# [25] rlang_1.3.0      crayon_1.5.3     vroom_1.7.1
#
# Execution:
#   unset R_LIBS_USER R_LIBS_SITE R_LIBS
#   TMPDIR=$PWD/temp/scratch/rtmp /path/to/r_env/bin/Rscript --vanilla analysis/06_summarise_overlap_gbonilla_10k.R
# ─────────────────────────────────────────────────────────────────────────────
