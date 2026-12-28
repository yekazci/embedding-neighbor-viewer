# examples/

`gbonilla_full_umap_annot_ringtoggle_center.html` is a finished viewer page, 6.8 MB, holding all
43,269 cells. It is self-contained: the coordinates, the annotations and the whole JavaScript are
inside the file, so it needs no server, no network and nothing installed.

**GitHub will not render it.** Opening the file here shows its source. Download it, or clone the
repository, and open the local copy in a browser. Use a normal browser window rather than
JupyterLab's preview if you want the export panel, which the sandbox blocks.

## What you are looking at

A UMAP of the dataset below, with the annotation picture in the centre. Hover a cell and the page
marks its 100 nearest cells in the UMAP and its 100 nearest cells in the PC space the UMAP was
computed from. Agreement between the two means the embedding preserved that neighbourhood;
disagreement means it did not, and you can see where those cells ended up instead. k is
adjustable, the neighbour panels start hidden and the ring is off by default.

## Data

The cells come from

> Garcia-Bonilla L, Shahanoor Z, Sciortino R, Nazarzoda O, Racchumi G, Iadecola C, Anrather J.
> Analysis of brain and blood single-cell transcriptomics in acute and subacute phases after
> experimental stroke. *Nature Immunology* 25(2): 357-370 (2024).
> https://doi.org/10.1038/s41590-023-01711-x

The data belong to the original authors. Cite their paper if you use or build on this example.
Preprocessing and the embedding are in `analysis/09_prepare_gbonilla_full_pcs.R` and
`analysis/10_embed_gbonilla_full.R`; the page was built with
`r_scripts/run_knn_hover_viewer_cli.R`.

The viewer itself does not depend on this dataset. It works with any 2D embedding and the
coordinates that embedding was computed from.
