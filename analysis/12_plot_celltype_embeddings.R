# Cell-type coloured UMAP and t-SNE pictures for the three staged datasets:
#   pbmc3k (2,700 cells), Garcia-Bonilla 2,700 cells, Garcia-Bonilla 10,008 cells.
# Reads the STAGED embedding and annotation CSVs written by the CLI runs / analysis scripts (nothing
# is recomputed or retyped). Output PNGs go to figures/ (need researcher visual sign-off).
#
# Colouring (dataviz reference palette, categorical slots 1-8 in a FIXED entity order, so a cell type
# keeps its colour across the 2.7k and 10k figures): the 8 largest cell types get a colour; everything
# else (rare types, unannotated cells) is folded into one grey "Other" class. Cells are drawn in
# random order so no type hides another by plotting order. Cluster names are written on the pictures
# so identity never depends on colour alone.
#
#   unset R_LIBS_USER R_LIBS_SITE R_LIBS
#   TMPDIR=$PWD/temp/scratch/rtmp /path/to/r_env/bin/Rscript \
#       --vanilla analysis/12_plot_celltype_embeddings.R

.libPaths("/path/to/r_env_rlibs")

surface <- "#fcfcfb"; text_main <- "#0b0b0b"; text_second <- "#52514e"
palette8 <- c("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948")
other_col <- "#b4b3ae"; other_label <- "Other / unannotated"

# Fixed entity order per dataset (largest first). Garcia-Bonilla order comes from the FULL 43,269-cell
# counts, so the same type has the same colour at 2,700 and 10,008 cells.
order_pbmc <- c("Naive CD4 T", "Memory CD4 T", "CD14+ Mono", "B", "CD8 T", "FCGR3A+ Mono", "NK", "DC")
order_gb <- c("microglia", "myeloid-derived cells", "Endothelial cells", "dendritic cells", "T cells",
              "granulocytes", "Border-associated macrophages", "natural killer cells")

datasets <- tibble::tribble(
  ~id, ~title, ~dir, ~prefix, ~ann, ~type_col, ~type_order, ~pt_size,
  "pbmc3k", "PBMC 3k (2,700 cells)", "temp/pbmc3k/run_html_k100", "pbmc3k_k100",
    "r_objects/pbmc3k/cell_annotations.csv", "seurat_annotations", list(order_pbmc), 0.9,
  "gbonilla_2700", "Garcia-Bonilla mouse brain, 2,700 random cells", "temp/gbonilla/run_k10", "gbonilla",
    "r_objects/gbonilla2700/cell_annotations.csv", "main_cell_types", list(order_gb), 0.9,
  "gbonilla_10008", "Garcia-Bonilla mouse brain, 10,008 random cells", "temp/gbonilla_10k/run_k10", "gbonilla10k",
    "r_objects/gbonilla10k/cell_annotations.csv", "main_cell_types", list(order_gb), 0.45
)

make_plot_fn <- function(dir, prefix, ann_path, type_col, type_order, title, pt_size) {
  stopifnot(file.exists(ann_path))
  ann <- readr::read_csv(ann_path, show_col_types = FALSE) |>
    dplyr::transmute(cell, type_raw = .data[[type_col]])
  stopifnot("annotation cell ids must be unique" = !anyDuplicated(ann$cell))
  emb <- purrr::map(c(UMAP = "umap", `t-SNE` = "tsne"), \(m) {
    f <- file.path(dir, paste0(prefix, "_embedding_", m, ".csv"))
    stopifnot("embedding file missing" = file.exists(f))
    readr::read_csv(f, show_col_types = FALSE) |> purrr::set_names(c("cell", "x", "y"))
  }) |> dplyr::bind_rows(.id = "method")
  n_cells <- dplyr::n_distinct(emb$cell)
  dat <- dplyr::left_join(emb, ann, by = "cell", relationship = "many-to-one")
  stopifnot("the join changed the row count" = nrow(dat) == nrow(emb),
            "expected 2 methods x cells" = nrow(dat) == 2L * n_cells)

  keep <- type_order[type_order %in% dat$type_raw]
  dat <- dat |>
    dplyr::mutate(type = dplyr::if_else(type_raw %in% keep, type_raw, other_label, missing = other_label),
                  type = factor(type, levels = c(keep, other_label)),
                  method = factor(method, levels = c("UMAP", "t-SNE")))
  n_other <- sum(dat$type == other_label) / 2
  cols <- c(purrr::set_names(palette8[seq_along(keep)], keep), purrr::set_names(other_col, other_label))

  set.seed(1)
  dat <- dat |> dplyr::slice_sample(prop = 1)                       # random drawing order

  # label position: the middle (median) of each coloured type's cells in that picture
  lab <- dat |>
    dplyr::filter(type != other_label) |>
    dplyr::group_by(method, type) |>
    dplyr::summarise(x = stats::median(x), y = stats::median(y), n = dplyr::n(), .groups = "drop") |>
    dplyr::filter(n >= 0.03 * n_cells)                              # name only the sizeable clusters

  legend_labs <- dat |> dplyr::distinct(cell, type) |> dplyr::count(type) |>
    dplyr::mutate(lab = paste0(type, " (", format(n, big.mark = ","), ")")) |> dplyr::pull(lab, name = type)

  ggplot2::ggplot(dat, ggplot2::aes(x, y, colour = type)) +
    ggplot2::geom_point(size = pt_size, stroke = 0) +
    ggrepel::geom_text_repel(data = lab, ggplot2::aes(label = type), colour = text_main, size = 3.3,
                             fontface = "bold", bg.color = surface, bg.r = 0.15, min.segment.length = Inf,
                             max.overlaps = Inf, seed = 1, show.legend = FALSE, inherit.aes = TRUE) +
    ggplot2::facet_wrap(~method, nrow = 1, scales = "free") +
    ggplot2::scale_colour_manual(values = cols, labels = legend_labs, name = "Cell type (cells)",
                                 guide = ggplot2::guide_legend(override.aes = list(size = 3.2))) +
    ggplot2::labs(
      title = paste0(title, ": cells coloured by cell type"),
      subtitle = paste0("Same cells, two ways of drawing them in 2D (UMAP and t-SNE of the first 10 PCs). ",
                        "Grey = ", format(n_other, big.mark = ","), " cells of other / rarer types or without a label."),
      x = NULL, y = NULL,
      caption = "Cells are drawn in random order. Axis numbers are arbitrary and left out; distances between far-apart clusters are not meaningful.") +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = surface, colour = NA),
      panel.background = ggplot2::element_rect(fill = surface, colour = NA),
      panel.grid = ggplot2::element_blank(), axis.text = ggplot2::element_blank(),
      text = ggplot2::element_text(colour = text_main),
      plot.title = ggplot2::element_text(face = "bold", size = 14.5), plot.title.position = "plot",
      plot.subtitle = ggplot2::element_text(colour = text_second, size = 10.5, margin = ggplot2::margin(b = 8)),
      plot.caption = ggplot2::element_text(colour = text_second, size = 9, hjust = 0), plot.caption.position = "plot",
      strip.text = ggplot2::element_text(face = "bold", size = 12.5, hjust = 0),
      legend.text = ggplot2::element_text(colour = text_main, size = 10.5),
      legend.title = ggplot2::element_text(colour = text_second, size = 10.5, face = "bold"),
      panel.spacing = ggplot2::unit(1.4, "lines"), plot.margin = ggplot2::margin(12, 14, 10, 12))
}

purrr::pwalk(datasets, \(id, title, dir, prefix, ann, type_col, type_order, pt_size) {
  out <- file.path("figures", paste0("celltype_umap_tsne_", id, ".png"))
  stopifnot("output exists; refusing to overwrite" = !file.exists(out))
  p <- make_plot_fn(dir, prefix, ann, type_col, type_order[[1]], title, pt_size)
  ggplot2::ggsave(out, p, width = 13, height = 6, dpi = 180, bg = surface)
  cat("saved:", out, "\n")
})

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
#  [1] crayon_1.5.3       vctrs_0.7.3        cli_3.6.6          rlang_1.3.0       
#  [5] ggrepel_0.9.8      purrr_1.2.2        generics_0.1.4     textshaping_1.0.5 
#  [9] S7_0.2.2           labeling_0.4.3     glue_1.8.1         bit_4.6.0         
# [13] ragg_1.5.2         hms_1.1.4          scales_1.4.0       grid_4.5.3        
# [17] tibble_3.3.1       tzdb_0.5.0         lifecycle_1.0.5    compiler_4.5.3    
# [21] dplyr_1.2.1        RColorBrewer_1.1-3 Rcpp_1.1.2         pkgconfig_2.0.3   
# [25] systemfonts_1.3.2  farver_2.1.2       R6_2.6.1           dichromat_2.0-1   
# [29] readr_2.2.0        tidyselect_1.2.1   vroom_1.7.1        pillar_1.11.1     
# [33] parallel_4.5.3     magrittr_2.0.5     tools_4.5.3        withr_3.0.3       
# [37] bit64_4.8.6        gtable_0.3.6       ggplot2_4.0.3
