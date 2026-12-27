# arm_k1_knnsleepwalk.R -- the ORIGINAL KnnSleepwalk::MakeNnMatrix, run fresh on the source matrices.
#   K1e  exact mode (rann = FALSE): every cell at distance <= the k-th (tie-inclusive); neighbours = zeros of the query's row
#   K1r  rann = TRUE (the mode used for the large analysis runs): exactly k cells from RANN, arbitrary at ties
# The query cell itself is a zero of its own row and is removed. No distances are reported (the matrix holds 0 / 1000).
# The FULL 43,269-cell dataset is NOT in the default list: it needs dense 43k x 43k matrices (approval-gated, see the plan).
#
#   unset R_LIBS_USER R_LIBS_SITE R_LIBS; export TMPDIR=$PWD/temp/scratch
#   /path/to/r_env/bin/Rscript --vanilla \
#       tests/neighbour_exactness_verification/scripts/arm_k1_knnsleepwalk.R --run-dir <run> [--datasets a,b]
.libPaths("/path/to/r_env_rlibs")

ks_by_dataset <- list(gbonilla_full = c(10, 20, 100), gbonilla10k = c(10, 20, 100), gbonilla2700 = c(10, 20, 100),
                      pbmc3k = c(10, 20, 100), pbmc_small = c(10, 20), probe = 2:6)
protocol <- "tests/neighbour_exactness_verification/00_protocol"
opt <- list(datasets = "gbonilla2700,pbmc3k,pbmc_small,gbonilla10k")
a <- commandArgs(trailingOnly = TRUE)
for (i in seq(1, length(a), by = 2)) opt[[gsub("-", "_", sub("^--", "", a[i]))]] <- a[i + 1]
stopifnot(!is.null(opt$run_dir))

load_dataset_fn <- function(run_dir, ds) {
  man_path <- file.path(run_dir, "02_inputs", "input_manifest.tsv")
  man <- if (file.exists(man_path)) readr::read_tsv(man_path, show_col_types = FALSE) else tibble::tibble(dataset = character())
  if (ds %in% man$dataset) {
    m <- man[man$dataset == ds, ]; p <- readRDS(m$pcs_source); e <- readRDS(m$embedding_source)
    list(barcodes = rownames(p), ref = unname(p[, 1:10, drop = FALSE]), umap = unname(e$umap[, 1:2]), tsne = unname(e$tsne[, 1:2]))
  } else {
    d <- file.path(run_dir, "02_inputs", ds); bc <- readLines(file.path(d, "barcodes.txt")); n <- length(bc)
    rd <- function(f, nc) matrix(readBin(file.path(d, f), "double", n = n * nc, size = 8L, endian = "little"), ncol = nc, byrow = TRUE)
    list(barcodes = bc, ref = rd("reference10.f64", 10), umap = rd("umap.f64", 2), tsne = rd("tsne.f64", 2))
  }
}

query_rows_fn <- function(x, k, rann, qi) {          # the query rows of the ORIGINAL dense matrix, then the matrix is dropped
  m <- KnnSleepwalk::MakeNnMatrix(x, k = k, metric = "euclidean", rann = rann)
  rows <- m[qi, , drop = FALSE]; rm(m); gc(verbose = FALSE)
  rows
}

table_fn <- function(rows, qi, bc, run_id, ds, emb, space, k, arm, src) {
  purrr::map(seq_along(qi), function(r) {
    idx <- setdiff(which(rows[r, ] == 0), qi[r])
    if (length(idx) == 0) return(NULL)
    tibble::tibble(run_id = run_id, dataset = ds, embedding = emb, space = space, k = k, query_barcode = bc[qi[r]], arm = arm,
                   neighbour_barcode = sort(bc[idx]), rank = seq_along(idx), reported_distance = "NA",
                   arm_self_included = "True", source_file = src)
  }) |> purrr::list_rbind()
}

run_id <- basename(normalizePath(opt$run_dir))
for (ds in strsplit(opt$datasets, ",")[[1]]) {
  dat <- load_dataset_fn(opt$run_dir, ds)
  queries <- readLines(file.path(protocol, paste0("query_cells_", ds, ".txt"))); qi <- match(queries, dat$barcodes); stopifnot(!anyNA(qi))
  src <- file.path(opt$run_dir, "02_inputs", ds)
  for (arm in c("K1e", "K1r")) for (k in ks_by_dataset[[ds]]) {
    rann <- arm == "K1r"
    ref_tab <- NULL
    for (emb in c("umap", "tsne")) {
      out <- file.path(opt$run_dir, "03_arms", arm, paste0(ds, "__", emb), paste0("neighbours_k", k, ".tsv"))
      if (file.exists(out)) stop(out, " exists; never overwritten")
      dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
      if (is.null(ref_tab)) ref_tab <- table_fn(query_rows_fn(dat$ref, k, rann, qi), qi, dat$barcodes, run_id, ds, "REF", "reference", k, arm, src)
      pic <- table_fn(query_rows_fn(dat[[emb]], k, rann, qi), qi, dat$barcodes, run_id, ds, emb, "picture", k, arm, src)
      tab <- dplyr::bind_rows(pic, dplyr::mutate(ref_tab, embedding = emb))
      readr::write_tsv(tab, out, quote = "none")
      message(arm, " ", ds, " ", emb, " k=", k, ": ", nrow(tab), " rows")
    }
  }
}
sessionInfo()
