# Tests for r_scripts/knn_hover_viewer.R and r_scripts/run_knn_hover_viewer_cli.R (R side only).
# No JavaScript engine exists in a documented environment, so these tests do NOT execute the viewer's JavaScript;
# they check the builder, the exactness of the embedded data, that the page is offline and complete, and that the
# JavaScript sources are at least structurally balanced. The JavaScript itself is checked by eye in a browser.
#
# Run from the project root:
#   unset R_LIBS_USER R_LIBS_SITE R_LIBS
#   TMPDIR=$PWD/temp/scratch/rtmp /path/to/r_env/bin/Rscript \
#       --vanilla tests/test_knn_hover_viewer.R
# Scratch output goes to temp/scratch/test_knn_hover_viewer/ (disposable). Section 7 also checks any staged pages
# in temp/knn_viewer/ against their source RDS files (skipped for pages that do not exist).

.libPaths("/path/to/r_env_rlibs")
source("r_scripts/knn_hover_viewer.R")

n_pass <- 0L
check_fn <- function(desc, ok) {
  cat(sprintf("[%s] %s\n", if (isTRUE(ok)) "PASS" else "FAIL", desc))
  if (!isTRUE(ok)) quit(save = "no", status = 1L)
  n_pass <<- n_pass + 1L
}
errors_with_fn <- function(expr, pattern) {
  res <- try(expr, silent = TRUE)
  inherits(res, "try-error") && grepl(pattern, as.character(res), fixed = TRUE)
}

scratch <- "temp/scratch/test_knn_hover_viewer"
unlink(scratch, recursive = TRUE)
dir.create(scratch, recursive = TRUE)

set.seed(7)
n <- 120L
ids <- sprintf("cell%03d", seq_len(n))
emb <- matrix(stats::rnorm(n * 2), nrow = n, ncol = 2, dimnames = list(ids, c("E1", "E2")))
emb[1:4, 1] <- c(1 / 3, 1e-300, 1e300, -0.1234567890123456)       # awkward doubles must survive exactly
ref <- matrix(stats::rnorm(n * 5), nrow = n, ncol = 5, dimnames = list(ids, paste0("PC", 1:5)))

cat("\n#### 1. encoding round trip (exact doubles) ####\n")
check_fn("encode then decode returns the identical doubles", identical(decode_matrix_b64_fn(encode_matrix_b64_fn(ref), n, 5L), unname(ref)))
check_fn("awkward values (1/3, 1e-300, 1e300, 16-digit) survive exactly",
         identical(decode_matrix_b64_fn(encode_matrix_b64_fn(emb), n, 2L), unname(emb)))
check_fn("decode rejects a wrong size", errors_with_fn(decode_matrix_b64_fn(encode_matrix_b64_fn(ref), n, 4L), "does not match"))

cat("\n#### 2. literal template filling ####\n")
tricky <- "a\\1b $1 \\\\ \\n </x> 'q' \"dq\""
check_fn("backslashes, \\1 and $ in the value are inserted literally",
         identical(fill_marker_fn("pre @@M@@ post", "@@M@@", tricky), paste0("pre ", tricky, " post")))
check_fn("wrong marker count is an error", errors_with_fn(fill_marker_fn("pre @@M@@ post", "@@M@@", "x", times = 2L), "occurs 1 time"))
check_fn("missing marker is an error", errors_with_fn(fill_marker_fn("nothing here", "@@M@@", "x"), "occurs 0 time"))

cat("\n#### 3. build a page and read it back ####\n")
page <- file.path(scratch, "page.html")
build_knn_hover_viewer_fn(emb, ref, page, title = "Test <viewer> & more", k_default = 10L, k_max = 500L)
back <- read_viewer_payload_fn(page)
check_fn("embedded embedding is identical to the input", identical(back$embedding, unname(emb)))
check_fn("embedded reference is identical to the input", identical(back$reference, unname(ref)))
check_fn("cell ids and their order are preserved", identical(back$payload$ids, ids))
check_fn("n, dRef, k_default and k_max (clamped to n) are right",
         back$payload$n == n && back$payload$dRef == 5L && back$payload$k_default == 10L && back$payload$k_max == n)
html <- readr::read_file(page)
check_fn("no unreplaced @@ markers remain", !stringr::str_detect(html, stringr::fixed("@@")))
check_fn("page is offline: no http(s) URL and no external src/href", !stringr::str_detect(html, "https?://") &&
           !stringr::str_detect(html, "(src|href)\\s*=\\s*[\"']"))
check_fn("page title is HTML-escaped", stringr::str_detect(html, stringr::fixed("<title>Test &lt;viewer&gt; &amp; more</title>")))
core_txt <- readr::read_file("r_scripts/knn_hover_viewer/viewer_core.js")
ui_txt <- readr::read_file("r_scripts/knn_hover_viewer/viewer_ui.js")
check_fn("the page contains the full text of viewer_core.js and viewer_ui.js",
         stringr::str_detect(html, stringr::fixed(core_txt)) && stringr::str_detect(html, stringr::fixed(ui_txt)))
check_fn("exactly one data block and the error handler comes before every other script",
         stringr::str_count(html, stringr::fixed("id=\"viewer-data\"")) == 1L &&
           stringr::str_locate(html, stringr::fixed("addEventListener(\"error\""))[1] <
             stringr::str_locate(html, stringr::fixed("(function (root, factory)"))[1])
check_fn(sprintf("page is small (%.0f KB for %d cells)", file.size(page) / 1024, n), file.size(page) < 150 * 1024)

cat("\n#### 4. size grows linearly with cells ####\n")
big_n <- 4000L
big_ids <- sprintf("c%05d", seq_len(big_n))
big_emb <- matrix(stats::rnorm(big_n * 2), big_n, 2, dimnames = list(big_ids, NULL))
big_ref <- matrix(stats::rnorm(big_n * 10), big_n, 10, dimnames = list(big_ids, NULL))
big_page <- file.path(scratch, "big.html")
build_knn_hover_viewer_fn(big_emb, big_ref, big_page)
kb_per_cell <- (file.size(big_page) - file.size(page)) / (big_n - n) / 1024
check_fn(sprintf("4,000 cells: %.2f MB (%.3f KB per cell; a dense matrix page would be ~%.0f MB)",
                 file.size(big_page) / 1e6, kb_per_cell, 2 * big_n^2 * 5 / 1e6),
         file.size(big_page) < 2e6 && kb_per_cell < 0.4)

cat("\n#### 5. static structure of the JavaScript (it is NOT executed here) ####\n")
js_balance_fn <- function(js) {
  chars <- strsplit(js, "")[[1]]
  stack <- character(0); state <- "code"; i <- 1L; L <- length(chars)
  pairs <- c(")" = "(", "]" = "[", "}" = "{")
  while (i <= L) {
    ch <- chars[i]; nx <- if (i < L) chars[i + 1L] else ""
    if (state == "code") {
      if (ch == "/" && nx == "/") { state <- "line"; i <- i + 1L }
      else if (ch == "/" && nx == "*") { state <- "block"; i <- i + 1L }
      else if (ch == "'") state <- "sq"
      else if (ch == "\"") state <- "dq"
      else if (ch %in% c("(", "[", "{")) stack <- c(stack, ch)
      else if (ch %in% names(pairs)) {
        if (length(stack) == 0L || stack[length(stack)] != pairs[[ch]]) return(FALSE)
        stack <- stack[-length(stack)]
      }
    } else if (state == "line") { if (ch == "\n") state <- "code" }
    else if (state == "block") { if (ch == "*" && nx == "/") { state <- "code"; i <- i + 1L } }
    else if (state %in% c("sq", "dq")) {
      if (ch == "\\") i <- i + 1L
      else if ((state == "sq" && ch == "'") || (state == "dq" && ch == "\"")) state <- "code"
    }
    i <- i + 1L
  }
  length(stack) == 0L && state %in% c("code", "line")
}
check_fn("negative control: the checker rejects unbalanced code", !js_balance_fn("function f( { return [1, 2; }") && !js_balance_fn("var s = \"abc;"))
check_fn("negative control: the checker accepts balanced code with strings and comments",
         js_balance_fn("function f(a) { var s = \"}\"; // )\n return [a, '(']; /* { */ }"))
check_fn("viewer_core.js has balanced (), [], {} and closed strings/comments", js_balance_fn(core_txt))
check_fn("viewer_ui.js has balanced (), [], {} and closed strings/comments", js_balance_fn(ui_txt))
ui2_txt <- readr::read_file("r_scripts/knn_hover_viewer/viewer_ui_v2.js")
check_fn("viewer_ui_v2.js has balanced (), [], {} and closed strings/comments", js_balance_fn(ui2_txt))
check_fn("no template literals or '</script' in the JavaScript (keeps the checker valid and the page parseable)",
         !stringr::str_detect(core_txt, stringr::fixed("`")) && !stringr::str_detect(ui_txt, stringr::fixed("`")) &&
           !stringr::str_detect(ui2_txt, stringr::fixed("`")) &&
           !stringr::str_detect(paste(core_txt, ui_txt, ui2_txt), stringr::regex("</script", ignore_case = TRUE)))
check_fn("viewer_core.js exports the functions the pages use",
         all(purrr::map_lgl(c("decodeFloat64", "kNearest", "summarise", "pickNearest", "countShared",
                              "labelCounts", "sameLabelCount", "aggregateByLabel"),
                            \(f) stringr::str_detect(core_txt, stringr::fixed(paste0(f, ": ", f))))))

cat("\n#### 6. validation and CLI ####\n")
bad <- file.path(scratch, "bad.html")
check_fn("rejects a non-matrix embedding", errors_with_fn(build_knn_hover_viewer_fn(as.data.frame(emb), ref, bad), "numeric matrix"))
check_fn("rejects missing row names", errors_with_fn(build_knn_hover_viewer_fn(unname(emb), ref, bad), "row names"))
check_fn("rejects reference listing other cells", errors_with_fn(build_knn_hover_viewer_fn(emb, ref[rev(seq_len(n)), ], bad), "same cells in the same order"))
check_fn("rejects NA", errors_with_fn({ e2 <- emb; e2[3, 1] <- NA; build_knn_hover_viewer_fn(e2, ref, bad) }, "NA/NaN/Inf"))
check_fn("rejects a 3-column embedding", errors_with_fn(build_knn_hover_viewer_fn(cbind(emb, 0), ref, bad), "exactly 2 columns"))
check_fn("rejects k_default larger than the number of cells", errors_with_fn(build_knn_hover_viewer_fn(emb, ref, bad, k_default = n + 1L), "k_default"))
check_fn("rejects ids containing '<!--' (would confuse the HTML parser)", errors_with_fn({ r2 <- ref; e2 <- emb; rownames(r2)[1] <- rownames(e2)[1] <- "a<!--b"; build_knn_hover_viewer_fn(e2, r2, bad) }, "cannot be embedded"))
check_fn("rejects titles containing '<script'", errors_with_fn(build_knn_hover_viewer_fn(emb, ref, bad, title = "x<script>y"), "cannot be embedded"))
tricky_page <- file.path(scratch, "tricky_ids.html")
{ r2 <- ref; e2 <- emb; rownames(r2)[1] <- rownames(e2)[1] <- "a</script>b"; build_knn_hover_viewer_fn(e2, r2, tricky_page) }
tricky_html <- readr::read_file(tricky_page)
check_fn("an id containing '</script>' is written escaped: the page still has exactly its 4 script end tags",
         stringr::str_count(tricky_html, stringr::fixed("</script>")) == 4L)
check_fn("... and the id round-trips unchanged", identical(read_viewer_payload_fn(tricky_page)$payload$ids[1], "a</script>b"))
check_fn("refuses to overwrite", errors_with_fn(build_knn_hover_viewer_fn(emb, ref, page), "refusing to overwrite"))
check_fn("fails clearly when the output directory is missing", errors_with_fn(build_knn_hover_viewer_fn(emb, ref, file.path(scratch, "nodir", "x.html")), "does not exist"))

rscript <- file.path(R.home("bin"), "Rscript")
cli_fn <- function(args) suppressWarnings(system2(rscript, c("--vanilla", "r_scripts/run_knn_hover_viewer_cli.R", args), stdout = TRUE, stderr = TRUE))
status_fn <- function(out) { s <- attr(out, "status"); if (is.null(s)) 0L else s }
emb_rds <- file.path(scratch, "emb.rds"); pcs_rds <- file.path(scratch, "pcs.rds")
saveRDS(list(umap = emb, tsne = emb * 2), emb_rds); saveRDS(ref, pcs_rds)
cli_page <- file.path(scratch, "cli.html")
check_fn("--help exits 0", status_fn(cli_fn("--help")) == 0L)
o <- cli_fn(c("--pcs", pcs_rds, "--embedding-name", "umap", "--output", cli_page))
check_fn("missing --embeddings exits 2 and names it", status_fn(o) == 2L && any(grepl("--embeddings is required", o, fixed = TRUE)))
o <- cli_fn(c("--embeddings", emb_rds, "--embedding-name", "pca", "--pcs", pcs_rds, "--output", cli_page))
check_fn("unknown --embedding-name exits 2 and lists the available ones", status_fn(o) == 2L && any(grepl("has: umap, tsne", o, fixed = TRUE)))
o <- cli_fn(c("--embeddings", emb_rds, "--embedding-name", "umap", "--pcs", pcs_rds, "--n-pcs", "99", "--output", cli_page))
check_fn("--n-pcs too large exits 2", status_fn(o) == 2L && any(grepl("--n-pcs must be", o, fixed = TRUE)))
saveRDS(ref[rev(seq_len(n)), ], file.path(scratch, "pcs_shuffled.rds"))
o <- cli_fn(c("--embeddings", emb_rds, "--embedding-name", "umap", "--pcs", file.path(scratch, "pcs_shuffled.rds"), "--output", cli_page))
check_fn("cell order mismatch between embedding and PCs exits 2", status_fn(o) == 2L && any(grepl("same cells in the same order", o, fixed = TRUE)))
o <- cli_fn(c("--embeddings", emb_rds, "--embedding-name", "umap", "--pcs", pcs_rds, "--n-pcs", "3", "--k-default", "7", "--output", cli_page))
check_fn("full run exits 0 and writes the page", status_fn(o) == 0L && file.exists(cli_page))
cli_back <- read_viewer_payload_fn(cli_page)
check_fn("CLI page embeds the first 3 PCs and the umap embedding exactly",
         identical(cli_back$reference, unname(ref[, 1:3])) && identical(cli_back$embedding, unname(emb)) && cli_back$payload$k_default == 7L)
check_fn("CLI panel titles name the embedding and the PCs",
         identical(cli_back$payload$titles, c("In the picture (UMAP): its nearest cells", "In PC space (first 3 PCs): its nearest cells")))
check_fn("re-running refuses to overwrite (exit 2)", status_fn(cli_fn(c("--embeddings", emb_rds, "--embedding-name", "umap", "--pcs", pcs_rds, "--output", cli_page))) == 2L)

cat("\n#### 6b. annotation version of the page ####\n")
set.seed(11)
labels_in <- sample(c("big", "medium", "small", NA), n, replace = TRUE, prob = c(0.5, 0.3, 0.15, 0.05))
ann <- tibble::tibble(cell = ids, type = labels_in, many = sprintf("g%02d", sample(1:6, n, replace = TRUE)),
                      num = stats::rnorm(n))[sample(n), ]                  # shuffled row order: alignment is by id
ann_page <- file.path(scratch, "annotated.html")
build_knn_hover_viewer_fn(emb, ref, ann_page, annotations = ann, annotation_columns = c("type", "many"))
ab <- read_viewer_payload_fn(ann_page)
check_fn("annotated page keeps the embedded data exact", identical(ab$embedding, unname(emb)) && identical(ab$reference, unname(ref)))
check_fn("two annotation columns embedded under their names", identical(purrr::map_chr(ab$payload$annotations, "name"), c("type", "many")))
decode_labels_fn <- function(ann_entry) {
  lv <- ann_entry$levels; codes <- ann_entry$codes
  out <- lv[pmax(codes, 0L) + 1L]          # (a zero index would silently drop elements and shift everything after it)
  out[codes < 0L] <- NA_character_
  out
}
type_entry <- list(levels = unlist(ab$payload$annotations[[1]]$levels), codes = unlist(ab$payload$annotations[[1]]$codes))
check_fn("labels decode back to the input, aligned by cell id (annotation table was shuffled), NA kept as -1",
         identical(decode_labels_fn(type_entry), labels_in) && all(type_entry$codes[is.na(labels_in)] == -1L))
check_fn("levels are ordered by group size, largest first", identical(type_entry$levels, names(sort(table(labels_in), decreasing = TRUE))))
ann_html <- readr::read_file(ann_page)
check_fn("annotated page uses the annotation UI and not the plain one",
         stringr::str_detect(ann_html, stringr::fixed(ui2_txt)) && !stringr::str_detect(ann_html, stringr::fixed(ui_txt)) &&
           stringr::str_detect(ann_html, stringr::fixed("id=\"annot-toggle\"")))
check_fn("annotated page is offline, complete and has exactly its 4 script end tags",
         !stringr::str_detect(ann_html, "https?://") && !stringr::str_detect(ann_html, stringr::fixed("@@")) &&
           stringr::str_count(ann_html, stringr::fixed("</script>")) == 4L)
check_fn("plain page (no annotations) still uses the plain UI", stringr::str_detect(html, stringr::fixed(ui_txt)) && !stringr::str_detect(html, stringr::fixed("annot-toggle")))
bad_ann <- file.path(scratch, "bad_ann.html")
check_fn("annotations missing cells is an error", errors_with_fn(build_knn_hover_viewer_fn(emb, ref, bad_ann, annotations = ann[-1, ], annotation_columns = "type"), "lack 1 of the"))
check_fn("unknown annotation column is an error", errors_with_fn(build_knn_hover_viewer_fn(emb, ref, bad_ann, annotations = ann, annotation_columns = "nope"), "not found"))
check_fn("too many groups is an error", errors_with_fn(build_knn_hover_viewer_fn(emb, ref, bad_ann, annotations = ann, annotation_columns = "many", max_levels = 3L), "limit 3"))
check_fn("duplicated annotation cell ids are an error", errors_with_fn(build_knn_hover_viewer_fn(emb, ref, bad_ann, annotations = dplyr::bind_rows(ann, ann[1, ]), annotation_columns = "type"), "must be unique"))
check_fn("a column with only NA is an error", errors_with_fn(build_knn_hover_viewer_fn(emb, ref, bad_ann, annotations = dplyr::mutate(ann, type = NA_character_), annotation_columns = "type"), "no non-NA"))
check_fn("a label containing '<script' is refused", errors_with_fn(build_knn_hover_viewer_fn(emb, ref, bad_ann, annotations = dplyr::mutate(ann, type = "<script>"), annotation_columns = "type"), "cannot be embedded"))
ann_csv <- file.path(scratch, "ann.csv"); readr::write_csv(ann, ann_csv)
ann_cli_page <- file.path(scratch, "cli_annot.html")
o <- cli_fn(c("--embeddings", emb_rds, "--embedding-name", "umap", "--pcs", pcs_rds, "--annotations", ann_csv,
              "--annotation-columns", "type,many", "--output", ann_cli_page))
check_fn("CLI with --annotations exits 0 and writes the annotation page", status_fn(o) == 0L && file.exists(ann_cli_page) &&
           stringr::str_detect(readr::read_file(ann_cli_page), stringr::fixed("annot-toggle")))
o <- cli_fn(c("--embeddings", emb_rds, "--embedding-name", "umap", "--pcs", pcs_rds, "--annotations", ann_csv, "--output", file.path(scratch, "x1.html")))
check_fn("--annotations without --annotation-columns exits 2", status_fn(o) == 2L && any(grepl("--annotation-columns is required", o, fixed = TRUE)))
o <- cli_fn(c("--embeddings", emb_rds, "--embedding-name", "umap", "--pcs", pcs_rds, "--annotations", ann_csv, "--annotation-columns", "nope", "--output", file.path(scratch, "x2.html")))
check_fn("unknown annotation column through the CLI exits 2 and names it", status_fn(o) == 2L && any(grepl("not found: nope", o, fixed = TRUE)))
o <- cli_fn(c("--embeddings", emb_rds, "--embedding-name", "umap", "--pcs", pcs_rds, "--annotation-columns", "type", "--output", file.path(scratch, "x3.html")))
check_fn("--annotation-columns without --annotations exits 2", status_fn(o) == 2L)

cat("\n#### 6c. optional ring switch ####\n")
ring_page <- file.path(scratch, "ring.html")
ring_ann_page <- file.path(scratch, "ring_annot.html")
build_knn_hover_viewer_fn(emb, ref, ring_page, ring_toggle = TRUE)
build_knn_hover_viewer_fn(emb, ref, ring_ann_page, annotations = ann, annotation_columns = "type", ring_toggle = TRUE)
check_fn("the ring switch option is absent by default and enabled when requested (plain and annotation pages)",
         isFALSE(back$payload$options$ring_toggle) && isFALSE(ab$payload$options$ring_toggle) &&
           isTRUE(read_viewer_payload_fn(ring_page)$payload$options$ring_toggle) &&
           isTRUE(read_viewer_payload_fn(ring_ann_page)$payload$options$ring_toggle))
check_fn("every page contains the (hidden by default) switch element and the ring code that uses it",
         all(purrr::map_lgl(c(page, ann_page, ring_page, ring_ann_page), \(f) {
           h <- readr::read_file(f)
           stringr::str_detect(h, stringr::fixed("id=\"ring-toggle\"")) && stringr::str_detect(h, stringr::fixed("m === 3 && showRing")) &&
             stringr::str_detect(h, stringr::fixed("ringToggle.checked = false"))
         })))
check_fn("ring-switch pages still embed identical data and keep exactly 4 script end tags",
         identical(read_viewer_payload_fn(ring_page)$embedding, unname(emb)) &&
           stringr::str_count(readr::read_file(ring_ann_page), stringr::fixed("</script>")) == 4L)
o <- cli_fn(c("--embeddings", emb_rds, "--embedding-name", "umap", "--pcs", pcs_rds, "--ring-toggle", "--output", file.path(scratch, "cli_ring.html")))
check_fn("CLI --ring-toggle exits 0 and turns the option on", status_fn(o) == 0L &&
           isTRUE(read_viewer_payload_fn(file.path(scratch, "cli_ring.html"))$payload$options$ring_toggle))

cat("\n#### 6d. centre view ####\n")
center_page <- file.path(scratch, "center.html")
build_knn_hover_viewer_fn(emb, ref, center_page, annotations = ann, annotation_columns = c("type", "many"), ring_toggle = TRUE, center_view = TRUE)
cb <- read_viewer_payload_fn(center_page)
check_fn("centre view: option on in the payload, off by default; data identical", isTRUE(cb$payload$options$center_view) &&
           isFALSE(ab$payload$options$center_view) && identical(cb$embedding, unname(emb)) && identical(cb$reference, unname(ref)))
center_html <- readr::read_file(center_page)
check_fn("centre view page contains the switch, the layout class and the per-panel coordinates code",
         all(purrr::map_lgl(c("id=\"panels-toggle\"", "id=\"panels-label\"", "center-mode", "p.xs[q]", "showPanels = false"),
                            \(x) stringr::str_detect(center_html, stringr::fixed(x)))) &&
           stringr::str_count(center_html, stringr::fixed("</script>")) == 4L)
check_fn("centre view without annotations is an error", errors_with_fn(build_knn_hover_viewer_fn(emb, ref, bad_ann, center_view = TRUE), "needs annotations"))
o <- cli_fn(c("--embeddings", emb_rds, "--embedding-name", "umap", "--pcs", pcs_rds, "--center-view", "--output", file.path(scratch, "x4.html")))
check_fn("CLI --center-view without --annotations exits 2", status_fn(o) == 2L && any(grepl("--center-view needs --annotations", o, fixed = TRUE)))
o <- cli_fn(c("--embeddings", emb_rds, "--embedding-name", "umap", "--pcs", pcs_rds, "--annotations", ann_csv, "--annotation-columns", "type", "--center-view", "--ring-toggle", "--output", file.path(scratch, "cli_center.html")))
check_fn("CLI --center-view with annotations exits 0 and turns the option on", status_fn(o) == 0L &&
           isTRUE(read_viewer_payload_fn(file.path(scratch, "cli_center.html"))$payload$options$center_view))
check_fn("readout boxes have a fixed height (no layout shift while hovering): plain and annotation templates",
         stringr::str_detect(center_html, stringr::fixed("#readout { font-size: 15px; font-weight: bold; line-height: 20px; height: 40px; overflow-y: auto;")) &&
           stringr::str_detect(center_html, stringr::fixed("#readout2 { font-size: 13px; color: #33322f; line-height: 17px; height: 52px; overflow-y: auto;")) &&
           stringr::str_detect(html, stringr::fixed("#readout { font-size: 15px; font-weight: bold; line-height: 20px; height: 40px; overflow-y: auto;")))
node <- "/path/to/reporting_env/bin/node"
if (file.exists(node)) {
  syntax_ok <- purrr::map_lgl(c("viewer_core.js", "viewer_ui.js", "viewer_ui_v2.js"), \(f)
    identical(suppressWarnings(system2(node, c("--check", file.path("r_scripts/knn_hover_viewer", f)), stdout = FALSE, stderr = FALSE)), 0L))
  check_fn("node --check: all three viewer JavaScript files are syntactically valid", all(syntax_ok))
} else cat("[SKIP] node not found at the documented path\n")

cat("\n#### 7. staged pages in temp/knn_viewer/ against their source RDS files ####\n")
staged <- tibble::tribble(
  ~page, ~emb_rds, ~name, ~pcs_rds, ~n_pcs,
  "temp/knn_viewer/gbonilla10k_umap.html", "temp/gbonilla_10k/run_k10/gbonilla10k_embeddings.rds", "umap", "temp/gbonilla_10k/pcs.rds", 10L,
  "temp/knn_viewer/gbonilla10k_tsne.html", "temp/gbonilla_10k/run_k10/gbonilla10k_embeddings.rds", "tsne", "temp/gbonilla_10k/pcs.rds", 10L,
  "temp/knn_viewer/gbonilla2700_umap.html", "temp/gbonilla/run_k10/gbonilla_embeddings.rds", "umap", "temp/gbonilla/pcs.rds", 10L,
  "temp/knn_viewer/gbonilla2700_tsne.html", "temp/gbonilla/run_k10/gbonilla_embeddings.rds", "tsne", "temp/gbonilla/pcs.rds", 10L,
  "temp/knn_viewer/pbmc3k_umap.html", "temp/pbmc3k/run_html_k100/pbmc3k_k100_embeddings.rds", "umap", "temp/pbmc3k/pcs.rds", 10L,
  "temp/knn_viewer/pbmc3k_tsne.html", "temp/pbmc3k/run_html_k100/pbmc3k_k100_embeddings.rds", "tsne", "temp/pbmc3k/pcs.rds", 10L,
  "temp/knn_viewer/gbonilla_full_umap_annot.html", "temp/gbonilla_full/embeddings.rds", "umap", "temp/gbonilla_full/pcs.rds", 10L,
  "temp/knn_viewer/gbonilla_full_tsne_annot.html", "temp/gbonilla_full/embeddings.rds", "tsne", "temp/gbonilla_full/pcs.rds", 10L
)
purrr::pwalk(staged, \(page, emb_rds, name, pcs_rds, n_pcs) {
  if (!file.exists(page)) { cat(sprintf("[SKIP] %s not built\n", basename(page))); return(invisible()) }
  src_emb <- readRDS(emb_rds)[[name]]
  src_ref <- readRDS(pcs_rds)[, seq_len(n_pcs), drop = FALSE]
  b <- read_viewer_payload_fn(page)
  plain_fn <- function(m) matrix(as.numeric(m), nrow = nrow(m), ncol = ncol(m))   # values only (uwot adds a 'scaled:center' attribute)
  check_fn(sprintf("%s (%s cells, %.2f MB): embedded values identical to the source RDS, ids in order",
                   basename(page), format(b$payload$n, big.mark = ","), file.size(page) / 1e6),
           identical(plain_fn(b$embedding), plain_fn(src_emb)) && identical(plain_fn(b$reference), plain_fn(src_ref)) &&
             identical(b$payload$ids, rownames(src_emb)) && identical(rownames(src_emb), rownames(src_ref)) &&
             file.size(page) < 9e6)
})

cat("\n#### export panel option (neighbour-exactness verification) ####\n")
exp_page <- file.path(scratch, "export_panel.html")
build_knn_hover_viewer_fn(emb, ref, exp_page, annotations = ann, annotation_columns = "type", center_view = TRUE, export_panel = TRUE)
exp_back <- read_viewer_payload_fn(exp_page)
check_fn("export_panel = TRUE sets the payload option; the default page has it FALSE",
         isTRUE(exp_back$payload$options$export_panel) && isFALSE(ab$payload$options$export_panel))
check_fn("the embedded data are unchanged by the export option", identical(exp_back$embedding, unname(emb)) && identical(exp_back$reference, unname(ref)))
check_fn("export_panel needs annotations (clear error on the plain version)",
         errors_with_fn(build_knn_hover_viewer_fn(emb, ref, file.path(scratch, "exp_plain.html"), export_panel = TRUE), "needs annotations"))
check_fn("the page carries the hidden export panel markup and the exact same neighbour core",
         stringr::str_detect(readr::read_file(exp_page), stringr::fixed("id=\"export-panel\" style=\"display:none")) &&
           stringr::str_detect(readr::read_file(exp_page), stringr::fixed(core_txt)))
o <- cli_fn(c("--embeddings", emb_rds, "--embedding-name", "umap", "--pcs", pcs_rds, "--annotations", ann_csv, "--annotation-columns", "type",
              "--export-panel", "--output", file.path(scratch, "exp_cli.html")))
check_fn("CLI --export-panel with --annotations exits 0", status_fn(o) == 0L && isTRUE(read_viewer_payload_fn(file.path(scratch, "exp_cli.html"))$payload$options$export_panel))
o <- cli_fn(c("--embeddings", emb_rds, "--embedding-name", "umap", "--pcs", pcs_rds, "--export-panel", "--output", file.path(scratch, "exp_cli2.html")))
check_fn("CLI --export-panel without --annotations exits 2", status_fn(o) == 2L)

cat(sprintf("\nALL %d CHECKS PASSED -- R side of the hover viewer only.\n", n_pass))
cat("NOT established: that the JavaScript runs or gives the same neighbour sets as the KnnSleepwalk pages\n")
cat("(no JS engine in a documented environment). That is checked by eye in a browser by the researcher.\n")
