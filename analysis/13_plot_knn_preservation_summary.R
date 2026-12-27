# Plain-language bar chart of the KnnSleepwalk neighbour-preservation summary (Garcia-Bonilla subsamples).
# Reads the STAGED summary tables written by analysis/04 and analysis/06 (nothing is retyped).
# Output: figures/knn_preservation_summary.png (needs researcher visual sign-off).
#
#   unset R_LIBS_USER R_LIBS_SITE R_LIBS
#   TMPDIR=$PWD/temp/scratch/rtmp /path/to/r_env/bin/Rscript \
#       --vanilla analysis/13_plot_knn_preservation_summary.R

.libPaths("/path/to/r_env_rlibs")

out_png <- "figures/knn_preservation_summary.png"
stopifnot("output exists; refusing to overwrite" = !file.exists(out_png))

# dataviz reference palette, categorical slots 1-2 (light mode) and text/surface tokens
col_method  <- c(`t-SNE` = "#2a78d6", UMAP = "#eb6834")
surface     <- "#fcfcfb"
text_main   <- "#0b0b0b"
text_second <- "#52514e"
grid_col    <- "#e4e3df"

inputs <- tibble::tribble(
  ~n_total, ~path,
  2700L,  "r_outputs/gbonilla2700/overlap_by_group.csv",
  10008L, "r_outputs/gbonilla10k/overlap_by_group.csv"
)
stopifnot("input tables must exist" = all(file.exists(inputs$path)))

plot_data <- inputs |>
  dplyr::mutate(tbl = purrr::map(path, \(p) readr::read_csv(p, show_col_types = FALSE))) |>
  tidyr::unnest(tbl) |>
  dplyr::filter(grouping == "all_cells") |>
  dplyr::transmute(
    n_total,
    k,
    method = factor(dplyr::if_else(embedding == "tsne", "t-SNE", "UMAP"), levels = c("t-SNE", "UMAP")),
    pct = 100 * mean_frac_preserved
  ) |>
  dplyr::mutate(
    cells_label = factor(paste0(format(n_total, big.mark = ","), " cells"),
                         levels = paste0(format(sort(unique(n_total)), big.mark = ","), " cells")),
    k_label = factor(dplyr::if_else(k == 10L, "Looking at each cell's 10 closest cells",
                                    "Looking at each cell's 100 closest cells"),
                     levels = c("Looking at each cell's 10 closest cells", "Looking at each cell's 100 closest cells"))
  )
stopifnot("expected 2 sizes x 2 k x 2 methods = 8 bars" = nrow(plot_data) == 8L)

p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = cells_label, y = pct, fill = method)) +
  ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.72), width = 0.62,
                    colour = surface, linewidth = 0.8) +
  ggplot2::geom_text(ggplot2::aes(label = paste0(round(pct), "%")),
                     position = ggplot2::position_dodge(width = 0.72), vjust = -0.5,
                     colour = text_main, size = 4.2, fontface = "bold") +
  ggplot2::geom_hline(yintercept = 100, linetype = "dashed", colour = text_second, linewidth = 0.4) +
  ggplot2::facet_wrap(~k_label, nrow = 1) +
  ggplot2::scale_fill_manual(values = col_method, name = NULL) +
  ggplot2::scale_y_continuous(limits = c(0, 108), breaks = c(0, 25, 50, 75, 100),
                              labels = \(v) paste0(v, "%"), expand = c(0, 0)) +
  ggplot2::labs(
    title = "How many of a cell's real neighbours stay next to it in the 2D picture?",
    subtitle = paste0("Average over all cells. The dashed line at 100% means the picture keeps every real neighbour; ",
                      "higher = more faithful."),
    x = NULL, y = "Real neighbours still close in the picture",
    caption = paste0("\"Real\" neighbours are found from the PCA numbers (first 10 PCs); the picture is the UMAP or t-SNE of the same cells.\n",
                     "Garcia-Bonilla et al. 2023 mouse brain data; random cells, equal number from each of 12 samples. ",
                     "Faithfulness to the PCs, not proof about the biology.")
  ) +
  ggplot2::theme_minimal(base_size = 13) +
  ggplot2::theme(
    plot.background = ggplot2::element_rect(fill = surface, colour = NA),
    panel.background = ggplot2::element_rect(fill = surface, colour = NA),
    panel.grid.major.x = ggplot2::element_blank(), panel.grid.minor = ggplot2::element_blank(),
    panel.grid.major.y = ggplot2::element_line(colour = grid_col, linewidth = 0.35),
    panel.spacing = ggplot2::unit(1.6, "lines"),
    text = ggplot2::element_text(colour = text_main),
    plot.title = ggplot2::element_text(face = "bold", size = 16, colour = text_main),
    plot.subtitle = ggplot2::element_text(colour = text_second, size = 11.5, margin = ggplot2::margin(b = 10)),
    plot.caption = ggplot2::element_text(colour = text_second, size = 9.5, hjust = 0, lineheight = 1.15,
                                         margin = ggplot2::margin(t = 12)),
    plot.title.position = "plot", plot.caption.position = "plot",
    strip.text = ggplot2::element_text(face = "bold", size = 12.5, colour = text_main, hjust = 0),
    axis.text = ggplot2::element_text(colour = text_second, size = 11.5),
    axis.title.y = ggplot2::element_text(colour = text_second, size = 11.5),
    legend.position = "top", legend.justification = "left", legend.text = ggplot2::element_text(size = 12.5),
    plot.margin = ggplot2::margin(14, 18, 12, 14)
  )

ggplot2::ggsave(out_png, p, width = 11, height = 6.4, dpi = 200, bg = surface)
plot_data |> dplyr::arrange(k, n_total, method) |> dplyr::select(k, n_total, method, pct) |> print()
cat("saved:", out_png, "\n")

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
#  [5] purrr_1.2.2        generics_0.1.4     textshaping_1.0.5  S7_0.2.2          
#  [9] glue_1.8.1         bit_4.6.0          ragg_1.5.2         hms_1.1.4         
# [13] scales_1.4.0       grid_4.5.3         tibble_3.3.1       tzdb_0.5.0        
# [17] lifecycle_1.0.5    compiler_4.5.3     dplyr_1.2.1        RColorBrewer_1.1-3
# [21] pkgconfig_2.0.3    tidyr_1.3.2        systemfonts_1.3.2  farver_2.1.2      
# [25] R6_2.6.1           utf8_1.2.6         dichromat_2.0-1    readr_2.2.0       
# [29] tidyselect_1.2.1   vroom_1.7.1        pillar_1.11.1      parallel_4.5.3    
# [33] magrittr_2.0.5     tools_4.5.3        withr_3.0.3        bit64_4.8.6       
# [37] gtable_0.3.6       ggplot2_4.0.3
