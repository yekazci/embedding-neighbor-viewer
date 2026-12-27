# export_inputs.R -- raw float64 export of the reference (first 10 PCs) and the 2D embeddings for the neighbour-exactness test.
#
# For every dataset writes, under <out_dir>/<dataset>/ :
#   barcodes.txt      one barcode per line (the row order of the three binaries)
#   reference10.f64   n x 10 little-endian float64, ROW-major (first 10 PCs of pcs.rds)
#   umap.f64, tsne.f64   n x 2 little-endian float64, ROW-major
# plus <out_dir>/input_manifest.tsv (dataset, source files, n, md5 of each written file).
# Row-major means numpy.fromfile(dtype="<f8").reshape(n, d) reproduces the matrix exactly (no CSV rounding).
# Every file is read back inside this script and checked with identical() against the source matrix.
#
# Run from the project root:
#   unset R_LIBS_USER R_LIBS_SITE R_LIBS; export TMPDIR=$PWD/temp/scratch
#   /path/to/r_env/bin/Rscript --vanilla \
#       tests/neighbour_exactness_verification/scripts/export_inputs.R --out-dir <run>/02_inputs
.libPaths("/path/to/r_env_rlibs")

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args) == 2 && args[1] == "--out-dir") args[2] else stop("usage: --out-dir <dir>")
if (file.exists(file.path(out_dir, "input_manifest.tsv"))) stop("input_manifest.tsv exists; exports are never overwritten")

sources <- tibble::tribble(
  ~dataset,        ~pcs,                              ~emb,
  "gbonilla_full", "temp/gbonilla_full/pcs.rds",      "temp/gbonilla_full/embeddings.rds",
  "gbonilla10k",   "temp/gbonilla_10k/pcs.rds",       "temp/gbonilla_10k/run_k10/gbonilla10k_embeddings.rds",
  "gbonilla2700",  "temp/gbonilla/pcs.rds",           "temp/gbonilla/run_k10/gbonilla_embeddings.rds",
  "pbmc3k",        "temp/pbmc3k/pcs.rds",             "temp/pbmc3k/run_nohtml/pbmc3k_embeddings.rds",
  "pbmc_small",    "temp/pbmc_small/pcs.rds",         "temp/pbmc_small/old_exact_k10/ps_embeddings.rds"
)

write_f64_fn <- function(m, path) {
  con <- file(path, "wb")
  writeBin(as.double(t(m)), con, size = 8L, endian = "little")       # t(): column-major of t(m) == row-major of m
  close(con)                                                         # flush BEFORE reading back
  back <- readBin(path, "double", n = length(m), size = 8L, endian = "little")
  stopifnot("read-back differs from the source matrix" = identical(back, as.double(t(m))),
            "file size is not n*d*8 bytes" = file.size(path) == length(m) * 8)
  invisible(unname(tools::md5sum(path)))
}

manifest <- purrr::pmap(sources, function(dataset, pcs, emb) {
  p <- readRDS(pcs); e <- readRDS(emb)
  stopifnot("pcs has fewer than 10 columns" = ncol(p) >= 10L,
            "umap/tsne row names differ from the PC row names" =
              identical(rownames(e$umap), rownames(p)) && identical(rownames(e$tsne), rownames(p)),
            "barcodes not unique" = !anyDuplicated(rownames(p)),
            "non-finite values" = all(is.finite(p[, 1:10])) && all(is.finite(e$umap)) && all(is.finite(e$tsne)))
  d <- file.path(out_dir, dataset); dir.create(d, recursive = TRUE)
  writeLines(rownames(p), file.path(d, "barcodes.txt"))
  tibble::tibble(
    dataset = dataset, n = nrow(p), pcs_source = pcs, embedding_source = emb,
    md5_barcodes = unname(tools::md5sum(file.path(d, "barcodes.txt"))),
    md5_reference10 = write_f64_fn(p[, 1:10, drop = FALSE], file.path(d, "reference10.f64")),
    md5_umap = write_f64_fn(unname(e$umap[, 1:2]), file.path(d, "umap.f64")),
    md5_tsne = write_f64_fn(unname(e$tsne[, 1:2]), file.path(d, "tsne.f64")))
}) |> purrr::list_rbind()

readr::write_tsv(manifest, file.path(out_dir, "input_manifest.tsv"))
print(manifest |> dplyr::select(dataset, n, md5_reference10, md5_umap, md5_tsne))
sessionInfo()
