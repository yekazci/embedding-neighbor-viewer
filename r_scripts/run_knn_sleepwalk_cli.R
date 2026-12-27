# run_knn_sleepwalk_cli.R -- thin command-line interface to r_scripts/knn_sleepwalk_distortion.R
#
# Run (never activate; absolute interpreter; see docs/conventions.md):
#   unset R_LIBS_USER R_LIBS_SITE R_LIBS
#   /path/to/r_env/bin/Rscript --vanilla \
#       r_scripts/run_knn_sleepwalk_cli.R --pcs temp/pcs.rds --methods umap,tsne \
#       --output-dir temp/knn_run --prefix pbmc3k
#
# Exit codes: 0 success, 2 bad arguments / inputs, 3 failure during the work.
# No scientific logic lives here: parse -> load -> call reusable functions -> write.

.libPaths("/path/to/r_env_rlibs")

script_dir <- function() {
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(file_arg) == 0L) "r_scripts" else dirname(sub("^--file=", "", file_arg[1]))
}

die_fn <- function(msg, status) {
  message("ERROR: ", msg)
  quit(save = "no", status = status)
}

option_list <- list(
  optparse::make_option("--pcs", type = "character", help = "RDS of a numeric matrix, cells x PCs, with cell ids as row names [required]"),
  optparse::make_option("--methods", type = "character", default = "umap,tsne", help = "comma-separated embeddings to compute from the PCs: umap,tsne; use 'none' to skip [default %default]"),
  optparse::make_option("--embedding-file", type = "character", default = NULL, help = "external embeddings to include, 'name=path.rds,name2=path2.rds' (RDS of cells x 2 matrix with the same row names as --pcs)"),
  optparse::make_option("--n-pcs", type = "integer", default = NULL, help = "leading PCs used for embeddings AND reference [default: all columns of --pcs]"),
  optparse::make_option("--k", type = "integer", default = 10L, help = "neighbourhood size, counting the cell itself [default %default]"),
  optparse::make_option("--metric", type = "character", default = "euclidean", help = "reference-space metric: euclidean, cosine, manhattan [default %default]"),
  optparse::make_option("--rann", action = "store_true", default = FALSE, help = "approximate Euclidean kNN via RANN (needs RANN installed)"),
  optparse::make_option("--seed", type = "integer", default = 1L, help = "random seed for UMAP/t-SNE [default %default]"),
  optparse::make_option("--bg-end", type = "double", default = 0.7, help = "colour-scale end position, lower = darker unhovered background; sleepwalk's default is 0.8 [default %default]"),
  optparse::make_option("--output-dir", type = "character", help = "existing directory for outputs [required]"),
  optparse::make_option("--prefix", type = "character", default = "knn_sleepwalk", help = "output file prefix [default %default]"),
  optparse::make_option("--no-html", action = "store_true", default = FALSE, help = "skip the interactive HTML (overlap table and embeddings only)"),
  optparse::make_option("--export-inputs-csv", action = "store_true", default = FALSE, help = "also write the reference matrix and each embedding as CSV (cell id in column 1), e.g. for the independent pandas cross-check")
)
parser <- optparse::OptionParser(option_list = option_list,
                                 description = "kNN-preservation table and interactive KnnSleepwalk HTML per embedding.")
opt <- tryCatch(optparse::parse_args(parser, convert_hyphens_to_underscore = TRUE), error = \(e) die_fn(conditionMessage(e), 2L))

# ---- argument validation (exit 2) ----------------------------------------------------------------
if (is.null(opt$pcs)) die_fn("--pcs is required", 2L)
if (is.null(opt$output_dir)) die_fn("--output-dir is required", 2L)
if (!file.exists(opt$pcs)) die_fn(paste("--pcs file not found:", opt$pcs), 2L)
if (!dir.exists(opt$output_dir)) die_fn(paste("--output-dir does not exist:", opt$output_dir), 2L)
if (!opt$metric %in% c("euclidean", "cosine", "manhattan")) die_fn("--metric must be euclidean, cosine or manhattan", 2L)

methods <- if (identical(opt$methods, "none")) character(0) else strsplit(opt$methods, ",", fixed = TRUE)[[1]]
if (!all(methods %in% c("umap", "tsne"))) die_fn("--methods must be a comma-separated subset of umap,tsne (or 'none')", 2L)

ext_spec <- if (is.null(opt$embedding_file)) character(0) else strsplit(opt$embedding_file, ",", fixed = TRUE)[[1]]
ext_tbl <- tibble::tibble(spec = ext_spec) |>
  tidyr::separate(spec, into = c("name", "path"), sep = "=", extra = "merge", fill = "right")
if (any(is.na(ext_tbl$path) | ext_tbl$name == "")) die_fn("--embedding-file entries must look like name=path.rds", 2L)
if (!all(file.exists(ext_tbl$path))) die_fn("an --embedding-file path does not exist", 2L)
if (length(methods) + nrow(ext_tbl) == 0L) die_fn("nothing to do: give --methods and/or --embedding-file", 2L)
if (anyDuplicated(c(methods, ext_tbl$name)) > 0) die_fn("embedding names must be unique", 2L)

out_path <- \(suffix) file.path(opt$output_dir, paste0(opt$prefix, suffix))
all_names <- c(methods, ext_tbl$name)
planned <- c(out_path("_overlap.csv"), out_path("_embeddings.rds"),
             if (!opt$no_html) out_path(paste0("_", all_names, ".html")),
             if (opt$export_inputs_csv) c(out_path("_reference.csv"), out_path(paste0("_embedding_", all_names, ".csv"))))
if (any(file.exists(planned))) die_fn(paste("refusing to overwrite existing:", paste(planned[file.exists(planned)], collapse = ", ")), 2L)

# ---- work (exit 3 on failure) --------------------------------------------------------------------
tryCatch({
  source(file.path(script_dir(), "knn_sleepwalk_distortion.R"))
  pcs <- readRDS(opt$pcs)
  validate_cells_by_features_fn(pcs, "--pcs")
  n_pcs <- if (is.null(opt$n_pcs)) ncol(pcs) else opt$n_pcs
  if (n_pcs < 1 || n_pcs > ncol(pcs)) stop("--n-pcs must be between 1 and ncol(--pcs)")
  reference <- pcs[, seq_len(n_pcs), drop = FALSE]
  message("cells: ", nrow(reference), " | reference PCs: ", n_pcs, " | k: ", opt$k, " | metric: ", opt$metric)

  computed <- if (length(methods) > 0L) compute_embeddings_fn(pcs, methods = methods, n_pcs = n_pcs, seed = opt$seed) else list()
  external <- purrr::set_names(ext_tbl$path, ext_tbl$name) |> purrr::map(readRDS)
  embeddings <- c(computed, external)
  saveRDS(embeddings, out_path("_embeddings.rds"))

  overlap <- purrr::imap(embeddings, \(emb, nm) {
    message("overlap: ", nm)
    knn_overlap_fn(emb, reference, k = opt$k, metric = opt$metric, rann = opt$rann) |>
      dplyr::mutate(embedding = nm, .before = 1)
  }) |> dplyr::bind_rows()
  readr::write_csv(overlap, out_path("_overlap.csv"))

  if (opt$export_inputs_csv) {
    to_csv_fn <- \(mat, path) mat |> tibble::as_tibble(rownames = "cell") |> readr::write_csv(path)
    to_csv_fn(reference, out_path("_reference.csv"))
    purrr::iwalk(embeddings, \(emb, nm) to_csv_fn(emb, out_path(paste0("_embedding_", nm, ".csv"))))
  }

  overlap |>
    dplyr::group_by(embedding) |>
    dplyr::summarise(cells = dplyr::n(), mean_frac_preserved = mean(frac_reference_preserved),
                     median_frac_preserved = stats::median(frac_reference_preserved),
                     mean_jaccard = mean(jaccard), .groups = "drop") |>
    print()

  if (!opt$no_html) {
    purrr::iwalk(embeddings, \(emb, nm) {
      message("html: ", nm)
      knn_sleepwalk_html_fn(emb, reference, output_file = out_path(paste0("_", nm, ".html")),
                            k = opt$k, metric = opt$metric, rann = opt$rann, bg_end = opt$bg_end,
                            plot_names = c(paste(nm, "kNN"), "reference kNN"))
    })
  }
  message("done; outputs under ", opt$output_dir)
}, error = \(e) die_fn(conditionMessage(e), 3L))
