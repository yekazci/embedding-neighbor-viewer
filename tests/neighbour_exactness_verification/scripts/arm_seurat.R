# arm_seurat.R -- Seurat's own FindNeighbors on a minimal Seurat object whose reductions are OUR matrices.
#   S1  nn.method = "rann"  (exact),  return.neighbor = TRUE   -> Neighbor object (indices + distances)
#   S2  nn.method = "rann"  (exact),  return.neighbor = FALSE  -> the <assay>_nn graph (sparse matrix; no distances)
#   S3  default nn.method ("annoy", APPROXIMATE), Neighbor object
#   S4  default nn.method ("annoy", APPROXIMATE), graph
# Reductions: pca = first 10 PCs (dims 1:10), umap / tsne = our 2D embeddings (dims 1:2). k.param = k (Seurat counts the cell itself).
# DOCUMENTED DEVIATION from "the real object": counts are a dummy 1-gene matrix; FindNeighbors on a reduction does not use counts,
# and attaching our exact matrices guarantees the very same coordinates as every other arm.
# --arm-suffix _rep2 writes a second repetition (annoy nondeterminism is measured, not assumed).
#
#   unset R_LIBS_USER R_LIBS_SITE R_LIBS; export TMPDIR=$PWD/temp/scratch
#   /path/to/r_env/bin/Rscript --vanilla \
#       tests/neighbour_exactness_verification/scripts/arm_seurat.R --run-dir <run> --arms S1,S2 [--datasets a,b] [--arm-suffix _rep2]
.libPaths("/path/to/r_env_rlibs")
suppressPackageStartupMessages(library(Seurat))

ks_by_dataset <- list(gbonilla_full = c(10, 20, 100), gbonilla10k = c(10, 20, 100), gbonilla2700 = c(10, 20, 100),
                      pbmc3k = c(10, 20, 100), pbmc_small = c(10, 20), probe = 2:6)
protocol <- "tests/neighbour_exactness_verification/00_protocol"

opt <- list(datasets = "gbonilla_full,gbonilla10k,gbonilla2700,pbmc3k,pbmc_small", arm_suffix = "")
a <- commandArgs(trailingOnly = TRUE)
for (i in seq(1, length(a), by = 2)) opt[[gsub("-", "_", sub("^--", "", a[i]))]] <- a[i + 1]
stopifnot(!is.null(opt$run_dir), !is.null(opt$arms))

load_dataset_fn <- function(run_dir, ds) {                       # same loader convention as arm_r_exact.R (RDS for real data, f64 for probe)
  man_path <- file.path(run_dir, "02_inputs", "input_manifest.tsv")
  man <- if (file.exists(man_path)) readr::read_tsv(man_path, show_col_types = FALSE) else tibble::tibble(dataset = character())
  if (ds %in% man$dataset) {
    m <- man[man$dataset == ds, ]; p <- readRDS(m$pcs_source); e <- readRDS(m$embedding_source)
    list(barcodes = rownames(p), ref = p[, 1:10, drop = FALSE], umap = e$umap[, 1:2], tsne = e$tsne[, 1:2])
  } else {
    d <- file.path(run_dir, "02_inputs", ds); bc <- readLines(file.path(d, "barcodes.txt")); n <- length(bc)
    rd <- function(f, nc) matrix(readBin(file.path(d, f), "double", n = n * nc, size = 8L, endian = "little"), ncol = nc, byrow = TRUE)
    list(barcodes = bc, ref = rd("reference10.f64", 10), umap = rd("umap.f64", 2), tsne = rd("tsne.f64", 2))
  }
}

make_object_fn <- function(dat) {
  bc <- dat$barcodes
  counts <- Matrix::sparseMatrix(i = rep(1L, length(bc)), j = seq_along(bc), x = rep(1, length(bc)), dims = c(1L, length(bc)),
                                 dimnames = list("g1", bc))
  obj <- Seurat::CreateSeuratObject(counts = counts, assay = "RNA")
  mk <- function(m, key) { m <- unname(m); dimnames(m) <- list(bc, paste0(key, seq_len(ncol(m)))); Seurat::CreateDimReducObject(embeddings = m, key = key, assay = "RNA") }
  obj[["pca"]] <- mk(dat$ref, "PC_"); obj[["umap"]] <- mk(dat$umap, "UMAP_"); obj[["tsne"]] <- mk(dat$tsne, "TSNE_")
  obj
}

neighbours_fn <- function(obj, reduction, dims, k, arm_kind, bc, qi) {
  rann <- arm_kind %in% c("S1", "S2"); as_neighbor <- arm_kind %in% c("S1", "S3")
  args <- list(object = obj, reduction = reduction, dims = dims, k.param = k, compute.SNN = FALSE, verbose = FALSE,
               return.neighbor = as_neighbor, graph.name = "nn_test")
  if (rann) args$nn.method <- "rann"
  res <- do.call(Seurat::FindNeighbors, args)
  purrr::map(qi, function(q) {
    if (as_neighbor) {
      nb <- res[["nn_test"]]; idx <- Seurat::Indices(nb)[q, ]; d <- Seurat::Distances(nb)[q, ]
      keep <- idx != q
      list(idx = idx[keep], d2 = d[keep]^2, self_native = any(!keep))
    } else {
      g <- res[["nn_test"]]; idx <- which(g[q, ] != 0)
      keep <- idx != q
      list(idx = idx[keep], d2 = rep(NA_real_, sum(keep)), self_native = any(!keep))
    }
  })
}

for (ds in strsplit(opt$datasets, ",")[[1]]) {
  dat <- load_dataset_fn(opt$run_dir, ds); obj <- make_object_fn(dat)
  queries <- readLines(file.path(protocol, paste0("query_cells_", ds, ".txt"))); qi <- match(queries, dat$barcodes); stopifnot(!anyNA(qi))
  run_id <- basename(normalizePath(opt$run_dir))
  for (arm_kind in strsplit(opt$arms, ",")[[1]]) {
    arm <- paste0(arm_kind, opt$arm_suffix)
    for (emb in c("umap", "tsne")) for (k in ks_by_dataset[[ds]]) {
      out <- file.path(opt$run_dir, "03_arms", arm, paste0(ds, "__", emb), paste0("neighbours_k", k, ".tsv"))
      if (file.exists(out)) stop(out, " exists; never overwritten")
      dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
      tab <- list(picture = list(emb, 1:2), reference = list("pca", 1:10)) |>
        purrr::imap(function(spec, space) {
          res <- neighbours_fn(obj, spec[[1]], spec[[2]], k, arm_kind, dat$barcodes, qi)
          purrr::map2(res, qi, function(r, q) {
            if (length(r$idx) == 0) return(NULL)
            ord <- order(r$d2, dat$barcodes[r$idx], na.last = TRUE)
            tibble::tibble(run_id = run_id, dataset = ds, embedding = emb, space = space, k = k, query_barcode = dat$barcodes[q], arm = arm,
                           neighbour_barcode = dat$barcodes[r$idx][ord], rank = seq_along(ord),
                           reported_distance = ifelse(is.na(r$d2[ord]), "NA", sprintf("%.17g", r$d2[ord])),
                           arm_self_included = if (r$self_native) "True" else "False", source_file = file.path(opt$run_dir, "02_inputs", ds))
          }) |> purrr::list_rbind()
        }) |> purrr::list_rbind()
      readr::write_tsv(tab, out, quote = "none")
      message(arm, " ", ds, " ", emb, " k=", k, ": ", nrow(tab), " rows")
    }
  }
}
sessionInfo()
