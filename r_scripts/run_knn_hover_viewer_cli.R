# run_knn_hover_viewer_cli.R -- thin command-line interface to r_scripts/knn_hover_viewer.R
#
# Run (absolute interpreter, never activated; see docs/conventions.md):
#   unset R_LIBS_USER R_LIBS_SITE R_LIBS
#   /path/to/r_env/bin/Rscript --vanilla \
#       r_scripts/run_knn_hover_viewer_cli.R --embeddings temp/gbonilla/run_k10/gbonilla_embeddings.rds \
#       --embedding-name umap --pcs temp/gbonilla/pcs.rds --n-pcs 10 --output temp/knn_viewer/page.html
#
# Exit codes: 0 success, 2 bad arguments / inputs, 3 failure during the work.
# No logic lives here: parse -> load -> call the reusable builder -> report.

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
  optparse::make_option("--embeddings", type = "character", help = "RDS: named list of cells x 2 matrices (the CLI runs' *_embeddings.rds) [required]"),
  optparse::make_option("--embedding-name", type = "character", help = "which embedding in that list to show, e.g. umap or tsne [required]"),
  optparse::make_option("--pcs", type = "character", help = "RDS: numeric matrix cells x PCs with cell ids as row names [required]"),
  optparse::make_option("--n-pcs", type = "integer", default = NULL, help = "leading PCs used as the reference space [default: all columns]"),
  optparse::make_option("--output", type = "character", help = "new .html file to write; never overwritten [required]"),
  optparse::make_option("--k-default", type = "integer", default = 10L, help = "initial k, counting the cell itself [default %default]"),
  optparse::make_option("--k-max", type = "integer", default = 500L, help = "largest k selectable in the page [default %default]"),
  optparse::make_option("--title", type = "character", default = "Nearest-neighbour viewer", help = "page title [default %default]"),
  optparse::make_option("--annotations", type = "character", default = NULL, help = "optional CSV with a 'cell' column and annotation columns: builds the ANNOTATION version (extra bottom picture coloured by annotation)"),
  optparse::make_option("--ring-toggle", action = "store_true", default = FALSE, help = "add a checkbox that hides/shows the black ring on neighbours shared by both spaces"),
  optparse::make_option("--center-view", action = "store_true", default = FALSE, help = "annotation version only: annotation picture large and centred, the two neighbour panels hidden behind a checkbox"),
  optparse::make_option("--export-panel", action = "store_true", default = FALSE, help = "annotation version only: add an 'Export neighbours' panel (cell ids + k list -> TSV of the neighbours this page computes)"),
  optparse::make_option("--annotation-columns", type = "character", default = NULL, help = "comma-separated annotation columns to embed (required with --annotations)")
)
parser <- optparse::OptionParser(option_list = option_list,
                                 description = "Self-contained hover viewer: nearest cells in the picture vs in the reference space.")
opt <- tryCatch(optparse::parse_args(parser, convert_hyphens_to_underscore = TRUE), error = \(e) die_fn(conditionMessage(e), 2L))

if (is.null(opt$embeddings)) die_fn("--embeddings is required", 2L)
if (is.null(opt$embedding_name)) die_fn("--embedding-name is required", 2L)
if (is.null(opt$pcs)) die_fn("--pcs is required", 2L)
if (is.null(opt$output)) die_fn("--output is required", 2L)
if (!file.exists(opt$embeddings)) die_fn(paste("--embeddings file not found:", opt$embeddings), 2L)
if (!file.exists(opt$pcs)) die_fn(paste("--pcs file not found:", opt$pcs), 2L)
if (!is.null(opt$annotations) && !file.exists(opt$annotations)) die_fn(paste("--annotations file not found:", opt$annotations), 2L)
if (!is.null(opt$annotations) && is.null(opt$annotation_columns)) die_fn("--annotation-columns is required with --annotations", 2L)
if (is.null(opt$annotations) && !is.null(opt$annotation_columns)) die_fn("--annotation-columns needs --annotations", 2L)
if (opt$center_view && is.null(opt$annotations)) die_fn("--center-view needs --annotations (it is a layout of the annotation version)", 2L)
if (opt$export_panel && is.null(opt$annotations)) die_fn("--export-panel needs --annotations (it is part of the annotation version)", 2L)
if (file.exists(opt$output)) die_fn(paste("--output already exists; refusing to overwrite:", opt$output), 2L)
if (!dir.exists(dirname(opt$output))) die_fn(paste("output directory does not exist:", dirname(opt$output)), 2L)

# ---- load and validate the inputs (bad inputs -> exit 2) ------------------------------------------------
source(file.path(script_dir(), "knn_hover_viewer.R"))
inputs <- tryCatch({
  embeddings <- readRDS(opt$embeddings)
  if (!is.list(embeddings) || !opt$embedding_name %in% names(embeddings)) {
    stop("--embedding-name '", opt$embedding_name, "' is not in --embeddings (has: ",
         paste(names(embeddings), collapse = ", "), ")")
  }
  pcs <- readRDS(opt$pcs)
  if (!is.matrix(pcs)) stop("--pcs must contain a numeric matrix")
  n_pcs <- if (is.null(opt$n_pcs)) ncol(pcs) else opt$n_pcs
  if (n_pcs < 1 || n_pcs > ncol(pcs)) stop("--n-pcs must be between 1 and ncol(--pcs)")
  reference <- pcs[, seq_len(n_pcs), drop = FALSE]
  embedding <- embeddings[[opt$embedding_name]]
  validate_viewer_inputs_fn(embedding, reference, opt$k_default, opt$k_max)
  annotation_table <- NULL
  annotation_columns <- NULL
  if (!is.null(opt$annotations)) {
    annotation_table <- readr::read_csv(opt$annotations, show_col_types = FALSE)
    annotation_columns <- strsplit(opt$annotation_columns, ",", fixed = TRUE)[[1]]
    build_annotation_payload_fn(annotation_table, annotation_columns, rownames(embedding))   # validates (result unused here)
  }
  list(embedding = embedding, reference = reference, n_pcs = n_pcs,
       annotation_table = annotation_table, annotation_columns = annotation_columns)
}, error = \(e) die_fn(conditionMessage(e), 2L))

# ---- the work (failure -> exit 3) -------------------------------------------------------------------------
tryCatch({
  label <- c(umap = "UMAP", tsne = "t-SNE")[opt$embedding_name]
  label <- if (is.na(label)) opt$embedding_name else unname(label)
  build_knn_hover_viewer_fn(
    inputs$embedding, inputs$reference, opt$output, title = opt$title,
    titles = c(paste0("In the picture (", label, "): its nearest cells"),
               paste0("In PC space (first ", inputs$n_pcs, " PCs): its nearest cells")),
    k_default = opt$k_default, k_max = opt$k_max,
    asset_dir = file.path(script_dir(), "knn_hover_viewer"),
    annotations = inputs$annotation_table, annotation_columns = inputs$annotation_columns,
    ring_toggle = opt$ring_toggle, center_view = opt$center_view, export_panel = opt$export_panel)
  message("cells: ", nrow(inputs$embedding), " | reference dims: ", inputs$n_pcs, " | wrote ", opt$output,
          " (", round(file.size(opt$output) / 1e6, 2), " MB)")
}, error = \(e) die_fn(conditionMessage(e), 3L))
