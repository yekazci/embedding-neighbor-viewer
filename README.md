# embedding-neighbor-viewer

Interactive, exact nearest-neighbour inspection of 2D embeddings (UMAP, t-SNE) against the
high-dimensional space they were computed from.

Hover a cell on the page and two sets light up at once: the k cells nearest it in the picture,
and the k cells nearest it in the reference space, normally the first principal components.
Where the two sets agree, the embedding has kept that neighbourhood intact. Where they diverge,
it has not, and you can see exactly which cells were separated and where they went.

## Credit

The idea and the side-by-side comparison come from [KnnSleepwalk](https://github.com/tjburns08/KnnSleepwalk)
by T. J. Burns, which builds on [Sleepwalk](https://anders-biostat.github.io/sleepwalk/) by
Svetlana Ovchinnikova and Simon Anders. If you use this, cite their paper:

> S. Ovchinnikova and S. Anders. Exploring dimension-reduced embeddings with Sleepwalk.
> *Genome Research* 30(5), 2020. doi:10.1101/gr.251447.119

KnnSleepwalk precomputes a dense neighbour matrix, which is what caps its pages at roughly
10,000 cells. This project computes neighbours on demand in the browser instead, so one page
carries the full 43,269-cell dataset used here. `KnnSleepwalk::MakeNnMatrix` is still used
directly for the overlap measures in `r_scripts/knn_sleepwalk_distortion.R`.

## Neighbour rule

For a hovered cell and a given k, with the cell itself counting towards k: every cell whose
squared Euclidean distance is at most the k-th smallest distance across all cells. Ties at
that distance are all included, matching `KnnSleepwalk::MakeNnMatrix` in exact mode.
Coordinates are embedded at full float64 precision.

## What is in here

| folder | content |
|---|---|
| `r_scripts/knn_hover_viewer.R`, `run_knn_hover_viewer_cli.R`, `knn_hover_viewer/` | page builder, thin CLI, JavaScript core and UI, HTML templates (see `r_scripts/knn_hover_viewer/README.md`) |
| `r_scripts/knn_sleepwalk_distortion.R`, `run_knn_sleepwalk_cli.R` | neighbour-overlap measures and embeddings built on KnnSleepwalk |
| `analysis/` | the thirteen ordered steps that produced the results (numbering skips 07, a deck builder left out of this repo), with a runbook in `analysis/README.md` |
| `examples/` | a built page you can open in a browser, with its data citation |
| `tests/` | unit and equivalence tests, a node UI harness, and the neighbour-exactness verification under `tests/neighbour_exactness_verification/` |
| `docs/` | the neighbour-exactness verification record, and the conventions the code follows |
| `config/` | the one build setting the R stack needed (see `config/README.md`) |

## Quick start

```bash
# interpreters are called by absolute path and never activated;
# see docs/conventions.md for the paths this project used
unset R_LIBS_USER R_LIBS_SITE R_LIBS
Rscript --vanilla r_scripts/run_knn_hover_viewer_cli.R \
  --embeddings <embeddings.rds> --embedding-name umap --pcs <pcs.rds> --n-pcs 10 \
  --output page.html --k-default 100 \
  --annotations <cell_annotations.csv> --annotation-columns <column[,column]> --ring-toggle --center-view
```

Open `page.html` in a browser. Use a real browser window rather than JupyterLab's viewer if you
want the optional `--export-panel` download, which the sandbox blocks.

## How far the neighbours were checked

The sets the pages display were compared against an exact brute-force search in both R and
Python, against RANN, FNN, BiocNeighbors, scikit-learn and scipy, against Seurat's exact
`FindNeighbors`, against KnnSleepwalk itself on all 43,269 cells, against the page's own
JavaScript for every cell, and against a live browser. That is **0 failures in 40,584 compared
units**, run 2026-11-03. Seurat's default search and scanpy's default are approximate and do
diverge slightly from exact results; the recall is reported rather than hidden.

This establishes that the neighbour identities are right. It says nothing about whether the
reference space is the right one to compare against, or whether the pages read well, both of
which stay with the researcher. Details in `docs/verification.md`.

## Example data

`examples/gbonilla_full_umap_annot_ringtoggle_center.html` is a finished page carrying all
43,269 cells, self-contained and needing no server or install. GitHub shows HTML as source, so
download or clone it and open the local copy. Details in `examples/README.md`.

The cells are mouse brain single-cell RNA-seq published in

> Garcia-Bonilla L, Shahanoor Z, Sciortino R, Nazarzoda O, Racchumi G, Iadecola C,
> Anrather J. Analysis of brain and blood single-cell transcriptomics in acute and
> subacute phases after experimental stroke. *Nature Immunology* 25(2): 357-370 (2024).
> https://doi.org/10.1038/s41590-023-01711-x

The work used the dataset at three sizes: a 2,700-cell and a 10,008-cell stratified subsample,
and all 43,269 cells. The data belong to the original authors, so cite their paper if you use or
build on it. The viewer itself does not depend on that dataset and works with any embedding and
the coordinates it was computed from.

## If you clone this

No expression matrices are included. The example page embeds only the coordinates and
annotations it needs to draw itself. Besides that dataset, the work used Seurat's `pbmc3k` and
the 80-cell `pbmc_small`, which is there because it has exact distance ties and breaks naive
implementations.

Objects, outputs and figures are not tracked, so a fresh clone gives you the code and
the runbook, not the results. Regenerating them means supplying the data yourself and working
through `analysis/`.

Every interpreter and library path in the scripts has been replaced by a `/path/to/...`
placeholder. Nothing will run until you substitute your own. The project root appears as
`/path/to/embedding-neighbor-viewer`.

This was built with coding agents, which is why the scripts carry explicit input and output
headers, why every claim here is pinned to a test, and why the repo uses a four-state
vocabulary of EXPERIMENTAL, TESTED, VALIDATED and TRUSTED. See `docs/conventions.md`.
