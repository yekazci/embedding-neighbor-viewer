# 10_embed_gbonilla_full.R
#
# UMAP and t-SNE of the first 10 PCs of ALL 43,269 Garcia-Bonilla cells (staged by analysis/09), computed with the
# reusable compute_embeddings_fn() (r_scripts/knn_sleepwalk_distortion.R): uwot::umap (n_neighbors 15, min_dist 0.3) and
# Rtsne::Rtsne (perplexity 30), both single-threaded with seed 1, as for the 2,700- and 10,008-cell runs. Output: a named
# list(umap, tsne) of cells x 2 matrices (cell ids as row names) in temp/gbonilla_full/embeddings.rds (STAGED). t-SNE on this
# many cells is the slow step (minutes).
#
#   unset R_LIBS_USER R_LIBS_SITE R_LIBS
#   TMPDIR=$PWD/temp/scratch/rtmp /path/to/r_env/bin/Rscript \
#       --vanilla analysis/10_embed_gbonilla_full.R

.libPaths("/path/to/r_env_rlibs")
source("r_scripts/knn_sleepwalk_distortion.R")

params <- list(pcs = "temp/gbonilla_full/pcs.rds", n_pcs = 10L, seed = 1L, out = "temp/gbonilla_full/embeddings.rds")
stopifnot("PC matrix not found (run analysis/09 first)" = file.exists(params$pcs),
          "output exists; refusing to overwrite" = !file.exists(params$out))
tick <- Sys.time()
stamp_fn <- function(what) cat(sprintf("[%5.1f min] %s\n", as.numeric(difftime(Sys.time(), tick, units = "mins")), what), flush = TRUE)

pcs <- readRDS(params$pcs)
stopifnot("expected 43,269 cells" = nrow(pcs) == 43269L)
embeddings <- list()
for (m in c("umap", "tsne")) {
  embeddings[[m]] <- compute_embeddings_fn(pcs, methods = m, n_pcs = params$n_pcs, seed = params$seed)[[m]]
  stamp_fn(paste(m, "done"))
}
stopifnot(
  "embeddings must be cells x 2 with the PC row names" = all(purrr::map_lgl(embeddings, \(e) identical(dim(e), c(43269L, 2L)) && identical(rownames(e), rownames(pcs)))),
  "embeddings must be finite" = all(purrr::map_lgl(embeddings, \(e) all(is.finite(e))))
)
saveRDS(embeddings, params$out)
purrr::iwalk(embeddings, \(e, m) cat(m, ": x range", signif(range(e[, 1]), 4), "| y range", signif(range(e[, 2]), 4), "\n"))
stamp_fn("saved embeddings.rds")

sessionInfo()

# -----------------------------------------------------------------------------
# sessionInfo() captured 2026-11-03 from the run that produced these outputs (2.7 min, 0.4 GB peak).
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
#  [1] Rtsne_0.17       compiler_4.5.3   RcppAnnoy_0.0.23 Matrix_1.7-5
#  [5] magrittr_2.0.5   cli_3.6.6        tools_4.5.3      Rcpp_1.1.2
#  [9] RSpectra_0.16-2  vctrs_0.7.3      codetools_0.2-20 grid_4.5.3
# [13] lifecycle_1.0.5  rlang_1.3.0      lattice_0.22-9   uwot_0.2.5
# [17] purrr_1.2.2
#
# Execution:
#   unset R_LIBS_USER R_LIBS_SITE R_LIBS
#   TMPDIR=$PWD/temp/scratch/rtmp /path/to/r_env/bin/Rscript --vanilla analysis/10_embed_gbonilla_full.R
# -----------------------------------------------------------------------------
