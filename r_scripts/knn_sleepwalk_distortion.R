# knn_sleepwalk_distortion.R
#
# Reusable functions to quantify and visualise how a 2-D embedding (UMAP, t-SNE, a tree layout, ...)
# distorts k-nearest-neighbour relationships of a high-dimensional reference space (e.g. the PCs the
# embedding was computed from).
#
# Maturity: EXPERIMENTAL until tests/test_knn_sleepwalk_distortion.R has passed (then TESTED).
#
# Contract notes
#   * Every function takes explicit arguments; none reads global state.
#   * The caller sets .libPaths() (see docs/conventions.md) and loads nothing implicitly.
#   * Neighbour search is NOT re-implemented: KnnSleepwalk::MakeNnMatrix is reused. In its output a
#     0 entry means "neighbour" and 1000 means "not a neighbour". The query cell itself is always one
#     of the zeros (distance 0), so "k" counts the cell itself; the functions below remove it.
#   * Reference "truth" is whatever matrix is passed as `reference`. It is the researcher's choice;
#     faithfulness is relative to that matrix, not to the biology.

# ---- input validation ----------------------------------------------------------------------------

validate_cells_by_features_fn <- function(mat, what, k = NULL) {
  fail_fn <- function(msg) stop(glue::glue("{what}: {msg}"), call. = FALSE)
  if (!is.matrix(mat) || !is.numeric(mat)) fail_fn("must be a numeric matrix (cells x features)")
  if (is.null(rownames(mat))) fail_fn("must have row names (cell ids)")
  if (anyDuplicated(rownames(mat)) > 0) fail_fn("row names must be unique")
  if (!all(is.finite(mat))) fail_fn("contains NA/NaN/Inf")
  if (!is.null(k)) {
    if (!is.numeric(k) || length(k) != 1L || k < 1) fail_fn("k must be a single positive number")
    if (nrow(mat) <= k + 1) fail_fn(glue::glue("needs more than k + 1 cells (has {nrow(mat)}, k = {k})"))
  }
  invisible(mat)
}

# ---- embeddings ----------------------------------------------------------------------------------

#' Compute 2-D embeddings from the first `n_pcs` columns of a PC matrix.
#'
#' @param pcs numeric matrix, cells x PCs, with cell ids as row names.
#' @param methods subset of c("umap", "tsne").
#' @param n_pcs number of leading PCs to use (must match what the reference uses if that is the goal).
#' @return named list of cells x 2 matrices with the same row names as `pcs`.
compute_embeddings_fn <- function(pcs,
                                  methods = c("umap", "tsne"),
                                  n_pcs = ncol(pcs),
                                  seed = 1L,
                                  umap_n_neighbors = 15,
                                  umap_min_dist = 0.3,
                                  tsne_perplexity = 30) {
  validate_cells_by_features_fn(pcs, "pcs")
  methods <- match.arg(methods, choices = c("umap", "tsne"), several.ok = TRUE)
  stopifnot("n_pcs must be between 1 and ncol(pcs)" = n_pcs >= 1 && n_pcs <= ncol(pcs))
  x <- pcs[, seq_len(n_pcs), drop = FALSE]

  purrr::set_names(methods) |>
    purrr::map(\(m) {
      set.seed(seed)
      emb <- switch(
        m,
        umap = uwot::umap(x, n_neighbors = umap_n_neighbors, min_dist = umap_min_dist,
                          seed = seed, n_threads = 1, verbose = FALSE),
        tsne = Rtsne::Rtsne(x, dims = 2, perplexity = tsne_perplexity, pca = FALSE,
                            check_duplicates = FALSE, num_threads = 1, verbose = FALSE)$Y
      )
      emb <- as.matrix(emb)
      dimnames(emb) <- list(rownames(pcs), paste0(toupper(m), "_", 1:2))
      emb
    })
}

# ---- neighbour preservation ----------------------------------------------------------------------

#' Per-cell preservation of reference k-nearest neighbours in an embedding.
#'
#' For each cell: neighbours in the embedding (Euclidean) vs neighbours in the reference matrix
#' (`metric`). The cell itself is removed from both sets. With distance ties a set can hold more
#' than k - 1 cells (MakeNnMatrix keeps every cell at or inside the k-th distance); the counts are
#' returned so this is visible.
#'
#' @return tibble: cell, n_embedding, n_reference, n_shared, frac_reference_preserved
#'   (= n_shared / n_reference), jaccard (= n_shared / union).
knn_overlap_fn <- function(embedding, reference, k = 10, metric = "euclidean", rann = FALSE) {
  validate_cells_by_features_fn(embedding, "embedding", k)
  validate_cells_by_features_fn(reference, "reference", k)
  stopifnot("embedding and reference must list the same cells in the same order" =
              identical(rownames(embedding), rownames(reference)))

  nn_emb <- KnnSleepwalk::MakeNnMatrix(embedding, k = k, metric = "euclidean", rann = rann)
  nn_ref <- KnnSleepwalk::MakeNnMatrix(reference, k = k, metric = metric, rann = rann)
  is_emb <- nn_emb == 0
  is_ref <- nn_ref == 0
  stopifnot("a cell must be its own neighbour in both matrices" =
              all(diag(is_emb)) && all(diag(is_ref)))

  tibble::tibble(
    cell = rownames(embedding),
    n_embedding = rowSums(is_emb) - 1,
    n_reference = rowSums(is_ref) - 1,
    n_shared = rowSums(is_emb & is_ref) - 1
  ) |>
    dplyr::mutate(
      frac_reference_preserved = n_shared / n_reference,
      jaccard = n_shared / (n_embedding + n_reference - n_shared)
    )
}

# ---- interactive HTML ----------------------------------------------------------------------------

#' Darken the pale end of sleepwalk's colour scale in a saved HTML file (in place).
#'
#' sleepwalk draws unhovered / far cells with d3.interpolateCubehelixDefault(0.8), and the same 0.8
#' caps its colour scale. Both occurrences are changed together; changing only the background would
#' make far cells reappear pale on top of it while hovering. Lower `end_pos` = darker.
darken_sleepwalk_html_fn <- function(html_file, end_pos = 0.7) {
  stopifnot(
    "html_file must exist" = file.exists(html_file),
    "end_pos must be a number in (0, 0.8)" = is.numeric(end_pos) && length(end_pos) == 1L &&
      end_pos > 0 && end_pos < 0.8
  )
  pats <- c("interpolateCubehelixDefault(0.8)", "interpolateCubehelixDefault(d * 0.8)")
  html <- readr::read_file(html_file)
  counts <- purrr::map_int(pats, \(p) stringr::str_count(html, stringr::fixed(p)))
  stopifnot("sleepwalk colour pattern not found exactly once (sleepwalk version changed?)" =
              all(counts == 1L))
  html |>
    stringr::str_replace(stringr::fixed(pats[1]),
                         glue::glue("interpolateCubehelixDefault({end_pos})")) |>
    stringr::str_replace(stringr::fixed(pats[2]),
                         glue::glue("interpolateCubehelixDefault(d * {end_pos})")) |>
    readr::write_file(html_file)
  invisible(html_file)
}

#' Write a self-contained KnnSleepwalk HTML (left panel: embedding kNN, right: reference kNN).
#'
#' Both panels draw the SAME 2-D coordinates; only the colouring differs. Refuses to overwrite.
#' The neighbour matrices are dense N x N and are embedded in the file: expect large files for
#' thousands of cells.
knn_sleepwalk_html_fn <- function(embedding, reference, output_file, k = 10,
                                  metric = "euclidean", rann = FALSE, bg_end = 0.7,
                                  plot_names = c("embedding kNN", "reference kNN")) {
  validate_cells_by_features_fn(embedding, "embedding", k)
  validate_cells_by_features_fn(reference, "reference", k)
  stopifnot(
    "embedding and reference must list the same cells in the same order" =
      identical(rownames(embedding), rownames(reference)),
    "output_file already exists; refusing to overwrite" = !file.exists(output_file),
    "output directory does not exist" = dir.exists(dirname(output_file))
  )
  KnnSleepwalk::KnnSleepwalk(embedding = embedding, orig_data = reference, k = k, rann = rann,
                             metric = metric, output_file = output_file, plot_names = plot_names)
  stopifnot("KnnSleepwalk did not write the HTML file" = file.exists(output_file))
  darken_sleepwalk_html_fn(output_file, end_pos = bg_end)
  invisible(output_file)
}
