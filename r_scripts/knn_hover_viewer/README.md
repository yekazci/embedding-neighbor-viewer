# knn_hover_viewer -- on-the-fly nearest-neighbour hover pages

Replaces dense-matrix KnnSleepwalk HTML (cannot load beyond ~10k cells) with a page that holds only the coordinates (full-precision float64, base64)
and computes neighbours in the browser on hover. Neighbour rule: every cell at squared distance <= the k-th smallest among all cells, the hovered cell
counted in k (tie-inclusive; identical to `KnnSleepwalk::MakeNnMatrix` exact mode). Reference space = first n PCs; picture = UMAP/t-SNE.

Files: `../knn_hover_viewer.R` (builder `build_knn_hover_viewer_fn`), `../run_knn_hover_viewer_cli.R` (thin CLI), assets here
(`viewer_core.js` neighbour core, `viewer_ui.js` plain UI, `viewer_ui_v2.js` annotation UI, two HTML templates).

Build a page (annotation version, ring switch off by default, annotation picture centred, optional export panel):
```bash
unset R_LIBS_USER R_LIBS_SITE R_LIBS; export TMPDIR=$PWD/temp/scratch
/path/to/r_env/bin/Rscript --vanilla r_scripts/run_knn_hover_viewer_cli.R \
  --embeddings r_objects/gbonilla2700/embeddings.rds --embedding-name umap --pcs r_objects/gbonilla2700/pcs.rds --n-pcs 10 \
  --output <new.html> --k-default 100 --annotations r_objects/gbonilla2700/cell_annotations.csv \
  --annotation-columns main_cell_types,sub.celltype --ring-toggle --center-view [--export-panel]
```
Options: `--k-default`, `--k-max` (500), `--title`, `--annotations` + `--annotation-columns` (annotation version), `--ring-toggle`, `--center-view`,
`--export-panel` (Export neighbours panel: paste cell ids + k list -> TSV with neighbour ids, squared distances and a CRC-32 line). The CLI never overwrites. Open pages in a
browser outside JupyterLab (the JupyterLab viewer is sandboxed: no downloads).

Tests (all documented in `tests/README.md`): `tests/test_knn_hover_viewer.R` (87 checks), the Python page-data tests, `tests/js_ui_harness/` (node, stubbed DOM),
and the decisive `tests/neighbour_exactness_verification/` (viewer == exact search == original KnnSleepwalk == Seurat exact search; status TESTED, run 2026-11-03_run01).
Report: `docs/verification.md`.
