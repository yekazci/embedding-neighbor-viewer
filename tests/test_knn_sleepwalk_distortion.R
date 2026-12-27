# Tests for r_scripts/knn_sleepwalk_distortion.R and r_scripts/run_knn_sleepwalk_cli.R.
# Synthetic data only; no project data needed. Plain stopifnot (testthat is not installed).
#
# Run from the project root:
#   unset R_LIBS_USER R_LIBS_SITE R_LIBS
#   /path/to/r_env/bin/Rscript --vanilla \
#       tests/test_knn_sleepwalk_distortion.R
# Scratch output goes to temp/scratch/test_knn_sleepwalk/ (disposable).

.libPaths("/path/to/r_env_rlibs")
source("r_scripts/knn_sleepwalk_distortion.R")

n_pass <- 0L
check_fn <- function(desc, ok) {
  status <- if (isTRUE(ok)) "PASS" else "FAIL"
  cat(sprintf("[%s] %s\n", status, desc))
  if (!isTRUE(ok)) quit(save = "no", status = 1L)
  n_pass <<- n_pass + 1L
}
errors_fn <- function(expr) inherits(try(expr, silent = TRUE), "try-error")

scratch <- "temp/scratch/test_knn_sleepwalk"
unlink(scratch, recursive = TRUE)
dir.create(scratch, recursive = TRUE)

# ---- synthetic data: points on a known 2-D sheet lifted linearly into 10-D (+ tiny noise) ---------
set.seed(42)
n <- 150L
uv <- cbind(u = stats::runif(n), v = stats::runif(n))
# orthonormal rows => the lift preserves Euclidean distances, so the 2-D sheet is the exact truth
lift <- t(qr.Q(qr(matrix(stats::rnorm(10 * 2), nrow = 10))))
ref <- uv %*% lift + matrix(stats::rnorm(n * 10, sd = 0.001), nrow = n)
ids <- paste0("cell", seq_len(n))
dimnames(ref) <- list(ids, paste0("PC", 1:10))
faithful <- uv
dimnames(faithful) <- list(ids, c("E1", "E2"))
shuffled <- faithful[sample(n), , drop = FALSE]
rownames(shuffled) <- ids
k <- 10L

cat("\n#### 1. knn_overlap_fn on known structure ####\n")
ov_good <- knn_overlap_fn(faithful, ref, k = k)
ov_bad  <- knn_overlap_fn(shuffled, ref, k = k)
check_fn("returns one row per cell with expected columns",
         nrow(ov_good) == n && identical(names(ov_good),
           c("cell", "n_embedding", "n_reference", "n_shared", "frac_reference_preserved", "jaccard")))
check_fn(sprintf("faithful embedding preserves nearly all neighbours (mean %.3f > 0.9)", mean(ov_good$frac_reference_preserved)),
         mean(ov_good$frac_reference_preserved) > 0.9)
check_fn(sprintf("shuffled embedding is near chance (mean %.3f < 0.25; chance ~ %.3f)", mean(ov_bad$frac_reference_preserved), (k - 1) / (n - 1)),
         mean(ov_bad$frac_reference_preserved) < 0.25)
check_fn("self is excluded: neighbour counts equal k - 1 when no ties", all(ov_good$n_reference == k - 1))
check_fn("n_shared never exceeds either neighbour count",
         all(ov_good$n_shared <= pmin(ov_good$n_embedding, ov_good$n_reference)))
check_fn("jaccard and fraction lie in [0, 1]",
         all(ov_good$jaccard >= 0 & ov_good$jaccard <= 1 & ov_good$frac_reference_preserved >= 0 & ov_good$frac_reference_preserved <= 1))
check_fn("identical embedding and reference gives perfect overlap",
         all(knn_overlap_fn(ref, ref, k = k)$frac_reference_preserved == 1))

cat("\n#### 2. MakeNnMatrix invariants (reused function) ####\n")
nn <- KnnSleepwalk::MakeNnMatrix(ref, k = k)
check_fn("square n x n", identical(dim(nn), c(n, n)))
check_fn("entries are only 0 (neighbour) or 1000", all(nn %in% c(0, 1000)))
check_fn("each row has at least k zeros incl. itself", all(rowSums(nn == 0) >= k))
check_fn("diagonal is all 0 (self is a neighbour)", all(diag(nn) == 0))

cat("\n#### 3. input validation ####\n")
check_fn("rejects a non-matrix", errors_fn(knn_overlap_fn(as.data.frame(faithful), ref, k = k)))
check_fn("rejects missing row names", errors_fn(knn_overlap_fn(unname(faithful), ref, k = k)))
check_fn("rejects different cell order", errors_fn(knn_overlap_fn(faithful[rev(seq_len(n)), ], ref, k = k)))
check_fn("rejects k >= n - 1", errors_fn(knn_overlap_fn(faithful, ref, k = n)))
check_fn("rejects NA values", errors_fn({ bad <- faithful; bad[1, 1] <- NA; knn_overlap_fn(bad, ref, k = k) }))

cat("\n#### 4. compute_embeddings_fn ####\n")
emb <- compute_embeddings_fn(ref, methods = c("umap", "tsne"), n_pcs = 5, seed = 1, tsne_perplexity = 10)
check_fn("returns named list umap, tsne", identical(names(emb), c("umap", "tsne")))
check_fn("each is n x 2 with the input cell ids", all(purrr::map_lgl(emb, \(e) identical(dim(e), c(n, 2L)) && identical(rownames(e), ids))))
emb2 <- compute_embeddings_fn(ref, methods = "umap", n_pcs = 5, seed = 1)
check_fn("UMAP is reproducible for a fixed seed", isTRUE(all.equal(emb$umap, emb2$umap)))
check_fn("rejects n_pcs > ncol", errors_fn(compute_embeddings_fn(ref, n_pcs = 11)))
check_fn("rejects an unknown method", errors_fn(compute_embeddings_fn(ref, methods = "pca")))
check_fn("UMAP/t-SNE of a 2-D sheet keep most neighbours (mean frac > 0.5)",
         all(purrr::map_dbl(emb, \(e) mean(knn_overlap_fn(e, ref[, 1:5], k = k)$frac_reference_preserved)) > 0.5))

cat("\n#### 5. HTML + background patch ####\n")
html1 <- file.path(scratch, "t1.html")
knn_sleepwalk_html_fn(faithful, ref, html1, k = k, bg_end = 0.7)
txt <- readr::read_file(html1)
check_fn("HTML written and non-trivial (> 100 KB)", file.exists(html1) && file.size(html1) > 100 * 1024)
check_fn("both colour patterns now use 0.7", stringr::str_detect(txt, stringr::fixed("interpolateCubehelixDefault(0.7)")) &&
           stringr::str_detect(txt, stringr::fixed("interpolateCubehelixDefault(d * 0.7)")))
check_fn("the original 0.8 patterns are gone",
         !stringr::str_detect(txt, stringr::fixed("interpolateCubehelixDefault(0.8)")) &&
           !stringr::str_detect(txt, stringr::fixed("interpolateCubehelixDefault(d * 0.8)")))
check_fn("refuses to overwrite an existing HTML", errors_fn(knn_sleepwalk_html_fn(faithful, ref, html1, k = k)))
check_fn("patch fails on a file without sleepwalk patterns", {
  dummy <- file.path(scratch, "dummy.html"); readr::write_file("<html></html>", dummy)
  errors_fn(darken_sleepwalk_html_fn(dummy))
})
check_fn("patch rejects end_pos outside (0, 0.8)", errors_fn(darken_sleepwalk_html_fn(html1, end_pos = 0.9)))

cat("\n#### 6. CLI ####\n")
rscript <- file.path(R.home("bin"), "Rscript")
cli_fn <- function(args) suppressWarnings(system2(rscript, c("--vanilla", "r_scripts/run_knn_sleepwalk_cli.R", args),
                                                  stdout = TRUE, stderr = TRUE))
status_fn <- function(out) { s <- attr(out, "status"); if (is.null(s)) 0L else s }
saveRDS(ref, file.path(scratch, "pcs.rds"))
saveRDS(faithful, file.path(scratch, "ext.rds"))
outdir <- file.path(scratch, "cli_out"); dir.create(outdir)
check_fn("--help exits 0", status_fn(cli_fn("--help")) == 0L)
o <- cli_fn(c("--output-dir", outdir))
check_fn("missing --pcs exits 2 with a message naming --pcs", status_fn(o) == 2L && any(grepl("--pcs is required", o, fixed = TRUE)))
o <- cli_fn(c("--pcs", file.path(scratch, "pcs.rds")))
check_fn("missing --output-dir exits 2 with a message naming --output-dir", status_fn(o) == 2L && any(grepl("--output-dir is required", o, fixed = TRUE)))
o <- cli_fn(c("--pcs", file.path(scratch, "pcs.rds"), "--output-dir", outdir, "--metric", "x"))
check_fn("bad --metric exits 2 with a message naming --metric", status_fn(o) == 2L && any(grepl("--metric must be", o, fixed = TRUE)))
o <- cli_fn(c("--pcs", file.path(scratch, "pcs.rds"), "--output-dir", outdir, "--methods", "pca"))
check_fn("unknown --methods exits 2 with a message naming --methods", status_fn(o) == 2L && any(grepl("--methods must be", o, fixed = TRUE)))
out <- cli_fn(c("--pcs", file.path(scratch, "pcs.rds"), "--output-dir", outdir, "--prefix", "t",
                "--methods", "umap", "--embedding-file", paste0("truth=", file.path(scratch, "ext.rds")), "--k", "10"))
check_fn("full run exits 0", status_fn(out) == 0L)
produced <- list.files(outdir)
check_fn("expected files written (csv, embeddings rds, one html per embedding)",
         setequal(produced, c("t_overlap.csv", "t_embeddings.rds", "t_umap.html", "t_truth.html")))
csv <- readr::read_csv(file.path(outdir, "t_overlap.csv"), show_col_types = FALSE)
check_fn("CSV has n cells x 2 embeddings", nrow(csv) == 2 * n && setequal(unique(csv$embedding), c("umap", "truth")))
check_fn("external 'truth' embedding scores near 1 through the CLI",
         mean(csv$frac_reference_preserved[csv$embedding == "truth"]) > 0.9)
check_fn("CLI result equals the direct function call for the external embedding",
         isTRUE(all.equal(csv |> dplyr::filter(embedding == "truth") |> dplyr::select(-embedding) |> as.data.frame(),
                          as.data.frame(ov_good), check.attributes = FALSE)))
check_fn("re-running refuses to overwrite (exit 2)",
         status_fn(cli_fn(c("--pcs", file.path(scratch, "pcs.rds"), "--output-dir", outdir, "--prefix", "t", "--methods", "umap"))) == 2L)
check_fn("failure during work exits 3 (--n-pcs too large)",
         status_fn(cli_fn(c("--pcs", file.path(scratch, "pcs.rds"), "--output-dir", outdir, "--prefix", "t3", "--methods", "umap", "--n-pcs", "99"))) == 3L)

cat(sprintf("\nALL %d CHECKS PASSED -- software behaviour on synthetic data only.\n", n_pass))
cat("NOT established: that any HTML renders or reads correctly (researcher check),\n")
cat("nor that PCA is the right reference space (scientific choice), nor rann = TRUE (RANN not installed).\n")
