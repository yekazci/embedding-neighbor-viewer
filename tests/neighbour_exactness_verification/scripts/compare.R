# compare.R -- Comparator 2 (R, tidyverse) for the neighbour-exactness verification: the LAYER-1 verdicts of compare.py, re-implemented
# independently (own truth computation from the raw float64 exports, own verdict logic). compare_agreement.py requires the two verdict
# tables to be identical row by row.
#   PASS-EXACT : arm set == truth set (every cell at squared distance <= the k-th smallest, query counted, query excluded)
#   PASS-TIE   : arbitrary-tie arms only: all strictly nearer cells present, remaining members exactly tied, size k (k-1 if the arm's own output held the query)
#   FAIL       : otherwise;   RECALL: approximate arms (recall = min(1, |set & truth| / (k-1)))
#
#   unset R_LIBS_USER R_LIBS_SITE R_LIBS; export TMPDIR=$PWD/temp/scratch
#   Rscript --vanilla tests/neighbour_exactness_verification/scripts/compare.R --run-dir <run> [--out-dir <dir>] [--datasets a,b] [--arms a,b]
.libPaths("/path/to/r_env_rlibs")

ks_by_dataset <- list(gbonilla_full = c(10, 20, 100), gbonilla10k = c(10, 20, 100), gbonilla2700 = c(10, 20, 100),
                      pbmc3k = c(10, 20, 100), pbmc_small = c(10, 20), probe = 2:6)
arm_class <- c(T1 = "incl", T2 = "incl", T3 = "incl", K1e = "incl", K2e = "incl", V1 = "incl", V1b = "incl", V2 = "incl",
               T4 = "arb", T5 = "arb", T6 = "arb", T6b = "arb", T7_brute = "arb", T7_kd = "arb", T7_ball = "arb", T7_ckd = "arb",
               S1 = "arb", S2 = "arb", K1r = "arb", K2r = "arb", S3 = "approx", S4 = "approx", S5 = "approx")
protocol <- "tests/neighbour_exactness_verification/00_protocol"

opt <- list(datasets = "gbonilla_full,gbonilla10k,gbonilla2700,pbmc3k,pbmc_small", arms = NULL, out_dir = NULL)
a <- commandArgs(trailingOnly = TRUE)
for (i in seq(1, length(a), by = 2)) opt[[gsub("-", "_", sub("^--", "", a[i]))]] <- a[i + 1]
stopifnot(!is.null(opt$run_dir))
out_dir <- if (is.null(opt$out_dir)) file.path(opt$run_dir, "06_comparison", "r") else opt$out_dir
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
arms_root <- file.path(opt$run_dir, "03_arms")
arms <- if (is.null(opt$arms)) sort(list.files(arms_root)) else strsplit(opt$arms, ",")[[1]]
arms <- arms[sub("_rep[0-9]+$", "", arms) %in% names(arm_class)]

read_f64_fn <- function(path, nc) {
  n <- file.size(path) / 8 / nc
  matrix(readBin(path, "double", n = n * nc, size = 8L, endian = "little"), ncol = nc, byrow = TRUE)
}

verdict_fn <- function(got, strict, tied, cls, self_native, k) {
  full <- union(strict, tied)
  if (cls == "approx") return(list(verdict = "RECALL", recall = min(1, length(intersect(got, full)) / max(k - 1, 1))))
  if (setequal(got, full)) return(list(verdict = "PASS-EXACT", recall = NA_real_))
  size_ok <- length(got) == if (self_native) k - 1 else k
  if (cls == "arb" && all(strict %in% got) && all(got %in% full) && size_ok) return(list(verdict = "PASS-TIE", recall = NA_real_))
  list(verdict = "FAIL", recall = NA_real_)
}

res <- purrr::map(strsplit(opt$datasets, ",")[[1]], function(ds) {
  d <- file.path(opt$run_dir, "02_inputs", ds)
  bc <- readLines(file.path(d, "barcodes.txt"))
  x_by <- list(reference = read_f64_fn(file.path(d, "reference10.f64"), 10),
               umap = read_f64_fn(file.path(d, "umap.f64"), 2), tsne = read_f64_fn(file.path(d, "tsne.f64"), 2))
  queries <- readLines(file.path(protocol, paste0("query_cells_", ds, ".txt")))
  purrr::map(c("umap", "tsne"), function(emb) purrr::map(ks_by_dataset[[ds]], function(k) {
    truth <- tidyr::expand_grid(space = c("picture", "reference"), query = queries) |>
      dplyr::mutate(sets = purrr::map2(space, query, function(sp, q) {
        x <- if (sp == "picture") x_by[[emb]] else x_by$reference
        qi <- match(q, bc)
        d2 <- rowSums((x - matrix(x[qi, ], nrow(x), ncol(x), byrow = TRUE))^2)
        thr <- sort(d2, partial = k)[k]
        list(strict = setdiff(bc[d2 < thr], q), tied = setdiff(bc[d2 == thr], q))
      }))
    purrr::map(arms, function(arm) {
      f <- file.path(arms_root, arm, paste0(ds, "__", emb), paste0("neighbours_k", k, ".tsv"))
      if (!file.exists(f)) return(NULL)
      tab <- readr::read_tsv(f, col_types = readr::cols(.default = "c"), na = character(), progress = FALSE)
      cls <- arm_class[[sub("_rep[0-9]+$", "", arm)]]
      truth |> dplyr::mutate(
        out = purrr::pmap(list(space, query, sets), function(sp, q, s) {
          rows <- tab[tab$space == sp & tab$query_barcode == q, ]
          verdict_fn(rows$neighbour_barcode, s$strict, s$tied, cls, nrow(rows) > 0 && rows$arm_self_included[1] == "True", k)
        }),
        arm = arm, cls = cls, dataset = ds, embedding = emb, k = k,
        verdict = purrr::map_chr(out, "verdict"), recall = purrr::map_dbl(out, "recall")) |>
        dplyr::select(arm, dataset, embedding, space, k, query, verdict, recall)
    }) |> purrr::list_rbind()
  }) |> purrr::list_rbind()) |> purrr::list_rbind()
}) |> purrr::list_rbind()

readr::write_tsv(res, file.path(out_dir, "verdicts_r.tsv"))
print(res |> dplyr::count(arm, verdict) |> tidyr::pivot_wider(names_from = verdict, values_from = n, values_fill = 0), n = 100)
sessionInfo()
