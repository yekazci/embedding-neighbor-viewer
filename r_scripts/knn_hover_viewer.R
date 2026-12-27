# knn_hover_viewer.R
#
# Builds a SELF-CONTAINED HTML page ("hover viewer") that shows, for a hovered cell, its k nearest cells in a
# 2D embedding and in a reference space (e.g. the first PCs) -- the same question the KnnSleepwalk pages answer --
# without storing any N x N matrix: the page embeds only the coordinates (exact float64) and works out the
# k nearest cells in the browser. File size grows linearly with the number of cells (~1.5 MB at 10,000 cells)
# instead of quadratically (~1 GB at 10,000 cells for the KnnSleepwalk pages).
#
# Maturity: EXPERIMENTAL. The R side is tested (tests/test_knn_hover_viewer.R); the JavaScript in
# r_scripts/knn_hover_viewer/ has not been executed in any documented environment (no node there) and is
# checked by eye in a browser by the researcher.
#
# Contract
#   * No neighbour search is done in R; R only validates, encodes and assembles.
#   * Coordinates are embedded as exact little-endian float64 (base64), never rounded, so the page's
#     neighbour sets are computed from the same numbers as the matrices of the older pages.
#   * The page is offline-only: no libraries, no network.

# ---- validation ----------------------------------------------------------------------------------------

validate_viewer_inputs_fn <- function(embedding, reference, k_default, k_max) {
  fail_fn <- function(msg) stop(msg, call. = FALSE)
  check_matrix_fn <- function(m, what) {
    if (!is.matrix(m) || !is.numeric(m)) fail_fn(paste0(what, " must be a numeric matrix (cells x dimensions)"))
    if (is.null(rownames(m))) fail_fn(paste0(what, " must have row names (cell ids)"))
    if (anyDuplicated(rownames(m)) > 0) fail_fn(paste0(what, " row names must be unique"))
    if (!all(is.finite(m))) fail_fn(paste0(what, " contains NA/NaN/Inf"))
  }
  check_matrix_fn(embedding, "embedding")
  check_matrix_fn(reference, "reference")
  if (ncol(embedding) != 2L) fail_fn("embedding must have exactly 2 columns")
  if (ncol(reference) < 1L) fail_fn("reference must have at least 1 column")
  if (nrow(embedding) < 2L) fail_fn("need at least 2 cells")
  if (!identical(rownames(embedding), rownames(reference))) {
    fail_fn("embedding and reference must list the same cells in the same order")
  }
  n <- nrow(embedding)
  if (!is.numeric(k_default) || length(k_default) != 1L || k_default < 1 || k_default > n) {
    fail_fn(paste0("k_default must be a single number between 1 and the number of cells (", n, ")"))
  }
  if (!is.numeric(k_max) || length(k_max) != 1L || k_max < k_default) {
    fail_fn("k_max must be a single number >= k_default")
  }
  invisible(TRUE)
}

# ---- encoding ------------------------------------------------------------------------------------------

#' Exact base64 of a numeric matrix: row-major (one cell after another), little-endian float64.
encode_matrix_b64_fn <- function(m) {
  stopifnot("encode_matrix_b64_fn needs a numeric matrix" = is.matrix(m) && is.numeric(m))
  jsonlite::base64_enc(writeBin(as.numeric(t(m)), raw(), size = 8L, endian = "little"))
}

#' Inverse of encode_matrix_b64_fn (used by the tests and the report): n rows x d columns.
decode_matrix_b64_fn <- function(b64, n, d) {
  raw_bytes <- jsonlite::base64_dec(b64)
  stopifnot("decoded size does not match n x d doubles" = length(raw_bytes) == n * d * 8L)
  matrix(readBin(raw_bytes, what = "double", n = n * d, size = 8L, endian = "little"),
         nrow = n, ncol = d, byrow = TRUE)
}

# ---- template assembly ---------------------------------------------------------------------------------

# Literal replacement of a marker (no regular-expression or back-reference interpretation of the value:
# the JavaScript contains backslashes and dollar signs). `times` = the exact number of occurrences expected.
fill_marker_fn <- function(text, marker, value, times = 1L) {
  parts <- stringr::str_split_1(text, stringr::fixed(marker))
  if (length(parts) - 1L != times) {
    stop("template marker ", marker, " occurs ", length(parts) - 1L, " time(s), expected ", times, call. = FALSE)
  }
  paste(parts, collapse = value)
}

read_viewer_assets_fn <- function(asset_dir, annotated = FALSE) {
  files <- if (annotated) {
    c(template = "viewer_template_v2.html", core = "viewer_core.js", ui = "viewer_ui_v2.js")
  } else {
    c(template = "viewer_template.html", core = "viewer_core.js", ui = "viewer_ui.js")
  }
  paths <- file.path(asset_dir, files)
  if (!all(file.exists(paths))) {
    stop("viewer assets not found in ", asset_dir, ": ", paste(files[!file.exists(paths)], collapse = ", "), call. = FALSE)
  }
  purrr::set_names(purrr::map(paths, readr::read_file), names(files))
}

#' Annotation columns for the annotation version of the page.
#'
#' Each column becomes list(name, levels, codes): `levels` = the distinct labels ordered by group size (largest
#' first, ties by name), `codes` = 0-based level index per cell in the order of `cell_ids`, -1 for NA (unlabelled).
#' Cells are aligned by id; every cell of the embedding must be present in `annotations` (NA labels are fine).
build_annotation_payload_fn <- function(annotations, annotation_columns, cell_ids, max_levels = 200L) {
  fail_fn <- function(msg) stop(msg, call. = FALSE)
  if (!is.data.frame(annotations) || !"cell" %in% names(annotations)) {
    fail_fn("annotations must be a data frame with a 'cell' column")
  }
  if (anyDuplicated(annotations$cell) > 0) fail_fn("annotations: the 'cell' ids must be unique")
  if (length(annotation_columns) < 1L) fail_fn("give at least one annotation column")
  missing_cols <- setdiff(annotation_columns, names(annotations))
  if (length(missing_cols) > 0L) fail_fn(paste0("annotation column(s) not found: ", paste(missing_cols, collapse = ", ")))
  idx <- match(cell_ids, annotations$cell)
  if (anyNA(idx)) {
    fail_fn(paste0("annotations lack ", sum(is.na(idx)), " of the ", length(cell_ids), " cells (e.g. ",
                   paste(utils::head(cell_ids[is.na(idx)], 3), collapse = ", "), ")"))
  }
  purrr::map(annotation_columns, \(col) {
    x <- as.character(annotations[[col]][idx])
    levels_by_size <- tibble::tibble(x = x[!is.na(x)]) |>
      dplyr::count(x, name = "n") |>
      dplyr::arrange(dplyr::desc(n), x) |>
      dplyr::pull(x)
    if (length(levels_by_size) < 1L) fail_fn(paste0("annotation column '", col, "' has no non-NA labels"))
    if (length(levels_by_size) > max_levels) {
      fail_fn(paste0("annotation column '", col, "' has ", length(levels_by_size), " groups (limit ", max_levels, ")"))
    }
    codes <- match(x, levels_by_size) - 1L
    codes[is.na(codes)] <- -1L
    list(name = col, levels = I(levels_by_size), codes = codes)
  })
}

#' Write the self-contained viewer page.
#'
#' @param embedding numeric matrix, cells x 2, row names = cell ids (the picture, e.g. UMAP or t-SNE).
#' @param reference numeric matrix, cells x d, same row names in the same order (the reference space).
#' @param output_file new .html path (refuses to overwrite an existing file).
#' @param k_default,k_max initial and largest k selectable in the page (k counts the cell itself).
#' @param asset_dir folder holding the viewer assets (viewer_template[_v2].html, viewer_core.js, viewer_ui[_v2].js).
#' @param ring_toggle TRUE adds a checkbox that shows/hides the black ring on neighbours shared by both spaces; on such pages
#'   the ring starts HIDDEN (unticked box). Pages without the option always show the ring and have no checkbox.
#' @param center_view TRUE (annotation version only): the annotation picture is large, at the top and centred, and the two
#'   neighbour panels start HIDDEN behind a checkbox "Show neighbour panels". Pages without it are unchanged.
#' @param export_panel TRUE (annotation version only): adds a hidden-by-default "Export neighbours" panel (paste cell ids and a k
#'   list, get a TSV of the neighbour cell ids and squared distances that THIS page computes, with a CRC-32 line). Used by the
#'   neighbour-exactness verification; pages without it are unchanged.
#' @param annotations optional data frame with a `cell` column and the annotation columns; when given, the
#'   ANNOTATION version of the page is built (extra bottom picture coloured by annotation); `annotation_columns`
#'   names the columns to embed (each with at most `max_levels` groups).
build_knn_hover_viewer_fn <- function(embedding, reference, output_file,
                                      title = "Nearest-neighbour viewer",
                                      titles = c("In the picture: its nearest cells", "In the reference space: its nearest cells"),
                                      k_default = 10L, k_max = 500L,
                                      asset_dir = "r_scripts/knn_hover_viewer",
                                      annotations = NULL, annotation_columns = NULL, max_levels = 200L,
                                      ring_toggle = FALSE, center_view = FALSE, export_panel = FALSE) {
  validate_viewer_inputs_fn(embedding, reference, k_default, k_max)
  if (file.exists(output_file)) stop("output file already exists; refusing to overwrite: ", output_file, call. = FALSE)
  if (!dir.exists(dirname(output_file))) stop("output directory does not exist: ", dirname(output_file), call. = FALSE)
  if (length(titles) != 2L) stop("titles must have exactly 2 entries (left panel, right panel)", call. = FALSE)

  annotated <- !is.null(annotations)
  if (isTRUE(center_view) && !annotated) stop("center_view needs annotations (it is a layout of the annotation version)", call. = FALSE)
  if (isTRUE(export_panel) && !annotated) stop("export_panel needs annotations (it is part of the annotation version)", call. = FALSE)
  assets <- read_viewer_assets_fn(asset_dir, annotated = annotated)
  payload <- list(
    n = nrow(embedding),
    dRef = ncol(reference),
    ids = I(rownames(embedding)),
    emb_b64 = encode_matrix_b64_fn(embedding),
    ref_b64 = encode_matrix_b64_fn(reference),
    title = title,
    titles = I(titles),
    k_default = as.integer(k_default),
    k_max = as.integer(min(k_max, nrow(embedding))),
    options = list(ring_toggle = isTRUE(ring_toggle), center_view = isTRUE(center_view), export_panel = isTRUE(export_panel))
  )
  if (annotated) {
    payload$annotations <- build_annotation_payload_fn(annotations, annotation_columns, rownames(embedding), max_levels)
  }
  json <- as.character(jsonlite::toJSON(payload, auto_unbox = TRUE, digits = NA))
  # jsonlite already writes "</" as "<\\/" (valid JSON, safe inside a script block); "<!--" and "<script" inside the
  # data block could still confuse the HTML parser, so they are refused.
  if (stringr::str_detect(json, stringr::fixed("<!--")) || stringr::str_detect(json, stringr::regex("<script", ignore_case = TRUE))) {
    stop("cell ids or titles contain '<!--' or '<script', which cannot be embedded safely in a page", call. = FALSE)
  }

  html <- assets$template |>
    fill_marker_fn("@@TITLE@@", htmltools::htmlEscape(title), times = 2L) |>
    fill_marker_fn("@@VIEWER_DATA_JSON@@", json) |>
    fill_marker_fn("@@CORE_JS@@", assets$core) |>
    fill_marker_fn("@@UI_JS@@", assets$ui)
  readr::write_file(html, output_file)
  invisible(output_file)
}

#' Read the payload back out of a built page and decode both matrices (for tests and checks).
read_viewer_payload_fn <- function(html_file) {
  html <- readr::read_file(html_file)
  open_tag <- "<script id=\"viewer-data\" type=\"application/json\">"
  parts <- stringr::str_split_1(html, stringr::fixed(open_tag))
  if (length(parts) != 2L) stop("page does not contain exactly one viewer-data block", call. = FALSE)
  json <- stringr::str_split_1(parts[2], stringr::fixed("</script>"))[1]
  p <- jsonlite::fromJSON(json, simplifyDataFrame = FALSE)   # keep the annotation entries as lists
  list(payload = p,
       embedding = decode_matrix_b64_fn(p$emb_b64, p$n, 2L),
       reference = decode_matrix_b64_fn(p$ref_b64, p$n, p$dRef))
}
