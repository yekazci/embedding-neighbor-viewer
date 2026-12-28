# single-cell-embedding-neighbour-viewer

**[Open the interactive example](https://yekazci.github.io/single-cell-embedding-neighbour-viewer/)**
43,269 cells, runs entirely in your browser.

A UMAP or t-SNE shows you cells in two dimensions, but not which of those positions it had to
distort to get there. This tool answers that one cell at a time.

Hover a cell and the page marks two groups: the k cells nearest it in the picture, and the k
cells nearest it in the space the picture was computed from, usually the first principal
components. Overlap between the two means the embedding kept that neighbourhood together.
Disagreement shows you which cells it pulled apart, and where they ended up instead.

## Credit

The idea and the side-by-side comparison come from
[KnnSleepwalk](https://github.com/tjburns08/KnnSleepwalk) by T. J. Burns, which builds on
[Sleepwalk](https://anders-biostat.github.io/sleepwalk/) by Svetlana Ovchinnikova and Simon
Anders. Cite their paper if you use this:

> S. Ovchinnikova and S. Anders. Exploring dimension-reduced embeddings with Sleepwalk.
> *Genome Research* 30(5), 2020. doi:10.1101/gr.251447.119

KnnSleepwalk precomputes a dense neighbour matrix, which caps its pages at roughly 10,000
cells. This version computes neighbours on demand in the browser, so one page holds the full
43,269-cell dataset. The overlap measures in `r_scripts/knn_sleepwalk_distortion.R` still call
`KnnSleepwalk::MakeNnMatrix` directly.

## Neighbour rule

For a hovered cell and a given k, with the cell itself counting towards k: every cell whose
squared Euclidean distance is at most the k-th smallest distance across all cells. Ties at that
distance are all included, matching `KnnSleepwalk::MakeNnMatrix` in exact mode. Coordinates are
embedded at full float64 precision.

## What is in here

| folder | content |
|---|---|
| `r_scripts/knn_hover_viewer.R`, `run_knn_hover_viewer_cli.R`, `knn_hover_viewer/` | page builder, thin CLI, JavaScript core and UI, HTML templates (see `r_scripts/knn_hover_viewer/README.md`) |
| `r_scripts/knn_sleepwalk_distortion.R`, `run_knn_sleepwalk_cli.R` | neighbour-overlap measures and embeddings built on KnnSleepwalk |
| `analysis/` | the thirteen ordered steps that produced the results, with a runbook in `analysis/README.md`. Numbering skips 07, a deck builder left out of this repo |
| `examples/` | the built page, with its data citation |
| `tests/` | unit and equivalence tests, a node UI harness, and `tests/neighbour_exactness_verification/` |
| `docs/` | the verification record, and the conventions the code follows |
| `config/` | the one build setting the R stack needed |

## Quick start

```bash
# interpreters are called by absolute path and never activated;
# see docs/conventions.md for what this project used
unset R_LIBS_USER R_LIBS_SITE R_LIBS
Rscript --vanilla r_scripts/run_knn_hover_viewer_cli.R \
  --embeddings <embeddings.rds> --embedding-name umap --pcs <pcs.rds> --n-pcs 10 \
  --output page.html --k-default 100 \
  --annotations <cell_annotations.csv> --annotation-columns <column[,column]> --ring-toggle --center-view
```

Open `page.html` in a browser. The optional `--export-panel` download needs a real browser
window, since JupyterLab's preview sandbox blocks it.

## How far the neighbours were checked

Every neighbour set the pages produce was compared against independent implementations: exact
brute force in R and in Python, RANN, FNN, BiocNeighbors, scikit-learn, scipy, Seurat's exact
`FindNeighbors`, KnnSleepwalk itself on all 43,269 cells, the page's own JavaScript for every
cell, and a live browser. 40,584 units compared, 0 failures, run 2026-11-03.

Seurat's default search and scanpy's default are approximate, so both differ slightly from
exact results. Recall for each is in `docs/verification.md`.

That covers neighbour identity. Whether the reference space is the right one to compare
against, and whether the pages are readable, are not questions a test settles.

## Example data

The [live example](https://yekazci.github.io/single-cell-embedding-neighbour-viewer/) is served by GitHub
Pages. The file itself is `examples/gbonilla_full_umap_annot_ringtoggle_center.html`, 6.8 MB
and self-contained, so you can also clone the repo and open it offline. GitHub shows HTML files
as source, so the link above rather than the file view is what you want.

The cells are mouse brain single-cell RNA-seq published in

> Garcia-Bonilla L, Shahanoor Z, Sciortino R, Nazarzoda O, Racchumi G, Iadecola C,
> Anrather J. Analysis of brain and blood single-cell transcriptomics in acute and
> subacute phases after experimental stroke. *Nature Immunology* 25(2): 357-370 (2024).
> https://doi.org/10.1038/s41590-023-01711-x

The work used that dataset at three sizes: a 2,700-cell and a 10,008-cell stratified subsample,
and all 43,269 cells. The data belong to the original authors, so cite their paper if you build
on this. The viewer does not depend on that dataset and takes any 2D embedding together with
the coordinates it came from.

## If you clone this

No expression matrices are included. The example page embeds only the coordinates and
annotations it needs to draw itself. The work also used Seurat's `pbmc3k` and the 80-cell
`pbmc_small`, the latter because it has exact distance ties and breaks naive implementations.

Objects, outputs and figures are not tracked, so a clone gives you the code and the runbook
rather than the results. Reproducing them means supplying the data and working through
`analysis/`.

Interpreter and library paths have been replaced by `/path/to/...` placeholders, and the
project root appears as `/path/to/single-cell-embedding-neighbour-viewer`. Substitute your own before
running anything.

Built with coding agents. That is why each script carries explicit input and output headers,
every claim here points at a test, and the four words EXPERIMENTAL, TESTED, VALIDATED and
TRUSTED are used literally rather than loosely. `docs/conventions.md` sets them out.
