# arm_r_exact.R -- exact-search arms in R, each with its OWN search code; only the I/O (canonical TSV) is shared.
#   T3   brute force in base R on the RDS data (rowSums of squared differences), tie-inclusive rule
#   T4   RANN::nn2 (kd-tree)                     -- exactly k cells, arbitrary at ties
#   T5   FNN::get.knnx(algorithm = "brute")      -- exactly k cells, arbitrary at ties
#   T6   BiocNeighbors::queryKNN, ExhaustiveParam;   T6b  KmknnParam
# Real datasets are read from the RDS files named in <run>/02_inputs/input_manifest.tsv (first 10 PCs, picture = umap/tsne);
# the probe dataset has no RDS and is read from its raw .f64 files.
#
#   unset R_LIBS_USER R_LIBS_SITE R_LIBS; export TMPDIR=$PWD/temp/scratch
#   /path/to/r_env/bin/Rscript --vanilla \
#       tests/neighbour_exactness_verification/scripts/arm_r_exact.R --run-dir <run> --arm T4 [--datasets a,b]
.libPaths("/path/to/r_env_rlibs")

ks_by_dataset <- list(gbonilla_full = c(10, 20, 100), gbonilla10k = c(10, 20, 100), gbonilla2700 = c(10, 20, 100),
                      pbmc3k = c(10, 20, 100), pbmc_small = c(10, 20), probe = 2:6)
protocol <- "tests/neighbour_exactness_verification/00_protocol"

parse_args_fn <- function(a) {
  opt <- list(datasets = paste(names(ks_by_dataset)[names(ks_by_dataset) != "probe"], collapse = ","))
  for (i in seq(1, length(a), by = 2)) opt[[sub("^--", "", a[i]) |> gsub(pattern = "-", replacement = "_")]] <- a[i + 1]
  stopifnot(!is.null(opt$run_dir), !is.null(opt$arm))
  opt
}

load_dataset_fn <- function(run_dir, ds) {
  man_path <- file.path(run_dir, "02_inputs", "input_manifest.tsv")
  man <- if (file.exists(man_path)) readr::read_tsv(man_path, show_col_types = FALSE) else tibble::tibble(dataset = character())
  if (ds %in% man$dataset) {
    m <- man[man$dataset == ds, ]
    p <- readRDS(m$pcs_source); e <- readRDS(m$embedding_source)
    list(barcodes = rownames(p), ref = unname(p[, 1:10, drop = FALSE]), umap = unname(e$umap[, 1:2]), tsne = unname(e$tsne[, 1:2]))
  } else {
    d <- file.path(run_dir, "02_inputs", ds)
    bc <- readLines(file.path(d, "barcodes.txt")); n <- length(bc)
    rd <- function(f, nc) matrix(readBin(file.path(d, f), "double", n = n * nc, size = 8L, endian = "little"), ncol = nc, byrow = TRUE)
    list(barcodes = bc, ref = rd("reference10.f64", 10), umap = rd("umap.f64", 2), tsne = rd("tsne.f64", 2))
  }
}

# each search function: (x matrix n x d, qi integer vector, k) -> list of per-query list(idx, d2, self_native)
search_t3_fn <- function(x, qi, k) purrr::map(qi, function(q) {
  d2 <- rowSums((x - matrix(x[q, ], nrow(x), ncol(x), byrow = TRUE))^2)
  thr <- sort(d2, partial = k)[k]
  idx <- which(d2 <= thr)
  list(idx = idx[idx != q], d2 = d2, self_native = TRUE)
})
from_matrix_fn <- function(nn_idx, nn_d, qi) purrr::map(seq_along(qi), function(r) {
  keep <- nn_idx[r, ] != qi[r]
  idx <- nn_idx[r, keep]
  list(idx = idx, d2 = stats::setNames((nn_d[r, keep])^2, idx), self_native = any(!keep))
})
search_t4_fn <- function(x, qi, k) { r <- RANN::nn2(x, query = x[qi, , drop = FALSE], k = k, treetype = "kd", searchtype = "standard")
  from_matrix_fn(r$nn.idx, r$nn.dists, qi) }
search_t5_fn <- function(x, qi, k) { r <- FNN::get.knnx(data = x, query = x[qi, , drop = FALSE], k = k, algorithm = "brute")
  from_matrix_fn(r$nn.index, r$nn.dist, qi) }
search_t6_fn <- function(x, qi, k) { r <- BiocNeighbors::queryKNN(X = x, query = x[qi, , drop = FALSE], k = k, BNPARAM = BiocNeighbors::ExhaustiveParam())
  from_matrix_fn(r$index, r$distance, qi) }
search_t6b_fn <- function(x, qi, k) { r <- BiocNeighbors::queryKNN(X = x, query = x[qi, , drop = FALSE], k = k, BNPARAM = BiocNeighbors::KmknnParam())
  from_matrix_fn(r$index, r$distance, qi) }
searchers <- list(T3 = search_t3_fn, T4 = search_t4_fn, T5 = search_t5_fn, T6 = search_t6_fn, T6b = search_t6b_fn)

rows_fn <- function(res, qi, barcodes, x, run_id, ds, emb, space, k, arm, src) {
  purrr::map2(res, qi, function(r, q) {
    if (length(r$idx) == 0) return(NULL)
    rep_d2 <- if (arm == "T3") r$d2[r$idx] else unname(r$d2[as.character(r$idx)])
    ord <- order(rep_d2, barcodes[r$idx])
    tibble::tibble(run_id = run_id, dataset = ds, embedding = emb, space = space, k = k, query_barcode = barcodes[q], arm = arm,
                   neighbour_barcode = barcodes[r$idx][ord], rank = seq_along(ord),
                   reported_distance = sprintf("%.17g", rep_d2[ord]),
                   arm_self_included = if (r$self_native) "True" else "False", source_file = src)
  }) |> purrr::list_rbind()
}

main_fn <- function() {
  opt <- parse_args_fn(commandArgs(trailingOnly = TRUE))
  run_id <- basename(normalizePath(opt$run_dir)); arm <- opt$arm
  search <- searchers[[arm]]; stopifnot("unknown arm" = !is.null(search))
  for (ds in strsplit(opt$datasets, ",")[[1]]) {
    dat <- load_dataset_fn(opt$run_dir, ds)
    queries <- readLines(file.path(protocol, paste0("query_cells_", ds, ".txt")))
    qi <- match(queries, dat$barcodes); stopifnot(!anyNA(qi))
    for (emb in c("umap", "tsne")) for (k in ks_by_dataset[[ds]]) {
      out <- file.path(opt$run_dir, "03_arms", arm, paste0(ds, "__", emb), paste0("neighbours_k", k, ".tsv"))
      if (file.exists(out)) stop(out, " exists; never overwritten")
      dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
      tab <- list(picture = dat[[emb]], reference = dat$ref) |>
        purrr::imap(function(x, space) rows_fn(search(x, qi, k), qi, dat$barcodes, x, run_id, ds, emb, space, k, arm,
                                               file.path(opt$run_dir, "02_inputs", ds))) |> purrr::list_rbind()
      readr::write_tsv(tab, out, quote = "none")
      message(arm, " ", ds, " ", emb, " k=", k, ": ", nrow(tab), " rows")
    }
  }
}
main_fn()
sessionInfo()
