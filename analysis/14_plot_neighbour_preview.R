# Static preview of what the KnnSleepwalk HTML shows when you hover one cell.
# Garcia-Bonilla 2,700-cell UMAP, k = 10 (the cell itself + 9 neighbours), reference = first 10 PCs.
# The cell is a TYPICAL one chosen by rule, not by taste: among cells whose overlap equals the median, the
# one of the largest cell type that lies closest to the middle of that cell type's cloud in the UMAP.
# Reads staged files only; neighbours come from the reused KnnSleepwalk::MakeNnMatrix.
# Output: figures/neighbour_preview_gbonilla_umap.png  (needs researcher visual sign-off)
#
#   unset R_LIBS_USER R_LIBS_SITE R_LIBS
#   TMPDIR=$PWD/temp/scratch/rtmp /path/to/r_env/bin/Rscript \
#       --vanilla analysis/14_plot_neighbour_preview.R

.libPaths("/path/to/r_env_rlibs")

dir_run <- "temp/gbonilla/run_k10"
out_png <- "figures/neighbour_preview_gbonilla_umap.png"
k <- 10L
stopifnot("output exists; refusing to overwrite" = !file.exists(out_png))

surface <- "#fcfcfb"; text_main <- "#0b0b0b"; text_second <- "#52514e"
col_emb <- "#2a78d6"; col_pc <- "#eb6834"; col_other <- "#d6d5d0"

emb <- readr::read_csv(file.path(dir_run, "gbonilla_embedding_umap.csv"), show_col_types = FALSE)
ref <- readr::read_csv(file.path(dir_run, "gbonilla_reference.csv"), show_col_types = FALSE)
ov  <- readr::read_csv(file.path(dir_run, "gbonilla_overlap.csv"), show_col_types = FALSE) |>
  dplyr::filter(embedding == "umap")
ann <- readr::read_csv("r_objects/gbonilla2700/cell_annotations.csv", show_col_types = FALSE) |>
  dplyr::select(cell, main_cell_types)
stopifnot("annotation cell ids must be unique" = !anyDuplicated(ann$cell))
stopifnot("cells must be in the same order" = identical(emb$cell, ref$cell),
          "overlap table must cover the same cells" = setequal(ov$cell, emb$cell))

emb_m <- emb |> tibble::column_to_rownames("cell") |> as.matrix()
ref_m <- ref |> tibble::column_to_rownames("cell") |> as.matrix()
nn_emb <- KnnSleepwalk::MakeNnMatrix(emb_m, k = k, metric = "euclidean")
nn_ref <- KnnSleepwalk::MakeNnMatrix(ref_m, k = k, metric = "euclidean")

# typical cell: overlap equals the median, largest cell type, closest to the centre of that type's cloud
med <- stats::median(ov$frac_reference_preserved)
cand <- ov |>
  dplyr::left_join(ann, by = "cell", relationship = "many-to-one") |>
  dplyr::left_join(dplyr::rename(emb, x = UMAP_1, y = UMAP_2), by = "cell", relationship = "many-to-one")
stopifnot("the join changed the row count" = nrow(cand) == nrow(ov))
big_type <- cand |> dplyr::count(main_cell_types, sort = TRUE) |> dplyr::slice(1) |> dplyr::pull(main_cell_types)
centre <- cand |> dplyr::filter(main_cell_types == big_type) |>
  dplyr::summarise(cx = stats::median(x), cy = stats::median(y))
chosen <- cand |>
  dplyr::filter(main_cell_types == big_type, frac_reference_preserved == med) |>
  dplyr::mutate(d = sqrt((x - centre$cx)^2 + (y - centre$cy)^2)) |>
  dplyr::arrange(d, cell) |> dplyr::slice(1)
stopifnot("no cell has exactly the median overlap in the largest type" = nrow(chosen) == 1L)
i <- match(chosen$cell, rownames(emb_m))

is_emb <- nn_emb[i, ] == 0; is_ref <- nn_ref[i, ] == 0
is_emb[i] <- FALSE; is_ref[i] <- FALSE                       # the cell itself is not its own neighbour
n_shared <- sum(is_emb & is_ref)
stopifnot("preview disagrees with the overlap table" = n_shared == chosen$n_shared,
          "unexpected neighbour counts" = sum(is_emb) == chosen$n_embedding && sum(is_ref) == chosen$n_reference)
n_nb <- sum(is_ref)

pts <- tibble::tibble(cell = emb$cell, x = emb$UMAP_1, y = emb$UMAP_2,
                      emb_nb = is_emb, ref_nb = is_ref, self = seq_along(emb$cell) == i)
panels <- dplyr::bind_rows(
  pts |> dplyr::mutate(panel = "In the picture (UMAP): its nearest cells", nb = emb_nb),
  pts |> dplyr::mutate(panel = "In PC space: its nearest cells", nb = ref_nb)) |>
  dplyr::mutate(panel = factor(panel, levels = c("In the picture (UMAP): its nearest cells", "In PC space: its nearest cells")),
                shared = emb_nb & ref_nb)

p <- ggplot2::ggplot(panels, ggplot2::aes(x, y)) +
  ggplot2::geom_point(data = dplyr::filter(panels, !nb, !self), colour = col_other, size = 0.9, stroke = 0) +
  ggplot2::geom_point(data = dplyr::filter(panels, nb, panel == levels(panel)[1]), shape = 21, fill = col_emb,
                      colour = surface, size = 4.2, stroke = 0.7) +
  ggplot2::geom_point(data = dplyr::filter(panels, nb, panel == levels(panel)[2], !shared), shape = 21, fill = col_pc,
                      colour = surface, size = 4.2, stroke = 0.7) +
  ggplot2::geom_point(data = dplyr::filter(panels, nb, panel == levels(panel)[2], shared), shape = 21, fill = col_pc,
                      colour = text_main, size = 4.4, stroke = 1.4) +
  ggplot2::geom_point(data = dplyr::filter(panels, self), shape = 23, fill = text_main, colour = surface,
                      size = 3.6, stroke = 0.8) +
  ggplot2::facet_wrap(~panel, nrow = 1) +
  ggplot2::labs(
    title = sprintf("One typical cell: %d of its %d nearest cells are the same in both views", n_shared, n_nb),
    subtitle = paste0("Garcia-Bonilla data (2,700 random cells), same UMAP drawn twice. Black diamond = the cell. ",
                      "Black-ringed orange dots = also near it in the picture."),
    x = NULL, y = NULL,
    caption = paste0("This is what the interactive page shows when you hover a cell: left panel = nearest cells in the picture, ",
                     "right panel = nearest cells in PC space.\nCell chosen by rule (median overlap, largest cell type, nearest its centre), not by eye.")) +
  ggplot2::theme_minimal(base_size = 12.5) +
  ggplot2::theme(
    plot.background = ggplot2::element_rect(fill = surface, colour = NA),
    panel.background = ggplot2::element_rect(fill = surface, colour = NA),
    panel.grid = ggplot2::element_blank(), axis.text = ggplot2::element_blank(),
    text = ggplot2::element_text(colour = text_main),
    plot.title = ggplot2::element_text(face = "bold", size = 16), plot.title.position = "plot",
    plot.subtitle = ggplot2::element_text(colour = text_second, size = 11, margin = ggplot2::margin(b = 8)),
    plot.caption = ggplot2::element_text(colour = text_second, size = 9.5, hjust = 0, lineheight = 1.15),
    plot.caption.position = "plot",
    strip.text = ggplot2::element_text(face = "bold", size = 13, hjust = 0),
    panel.spacing = ggplot2::unit(1.6, "lines"), plot.margin = ggplot2::margin(12, 14, 10, 12))

ggplot2::ggsave(out_png, p, width = 13, height = 6.4, dpi = 180, bg = surface)
cat("chosen cell:", chosen$cell, "| median overlap:", signif(med, 4), "| embedding neighbours:", sum(is_emb),
    "| PC neighbours:", sum(is_ref), "| shared:", n_shared, "\nsaved:", out_png, "\n")

sessionInfo()

# ---- sessionInfo() output (captured 2026-11-03 when promoted from temp/) ----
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
#  [1] bit_4.6.0          jsonlite_2.0.0     gtable_0.3.6       dplyr_1.2.1       
#  [5] compiler_4.5.3     crayon_1.5.3       promises_1.5.0     tidyselect_1.2.1  
#  [9] Rcpp_1.1.2         stringr_1.6.0      parallel_4.5.3     dichromat_2.0-1   
# [13] later_1.4.8        textshaping_1.0.5  systemfonts_1.3.2  KnnSleepwalk_0.1.1
# [17] scales_1.4.0       mime_0.13          ggplot2_4.0.3      readr_2.2.0       
# [21] R6_2.6.1           labeling_0.4.3     SnowballC_0.7.1    generics_0.1.4    
# [25] tibble_3.3.1       pillar_1.11.1      RColorBrewer_1.1-3 tzdb_0.5.0        
# [29] R.utils_2.13.0     sleepwalk_0.3.2    rlang_1.3.0        stringi_1.8.9     
# [33] httpuv_1.6.17      S7_0.2.2           bit64_4.8.6        otel_0.2.0        
# [37] cli_3.6.6          withr_3.0.3        magrittr_2.0.5     grid_4.5.3        
# [41] vroom_1.7.1        hms_1.1.4          cowplot_1.2.0      lifecycle_1.0.5   
# [45] R.oo_1.27.1        R.methodsS3_1.8.2  jrc_0.6.0          vctrs_0.7.3       
# [49] glue_1.8.1         farver_2.1.2       ragg_1.5.2         lsa_0.73.4        
# [53] tools_4.5.3        pkgconfig_2.0.3
