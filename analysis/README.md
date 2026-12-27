# analysis/ -- ordered runbook

Project-specific steps, in the order they define the work. Each script states its inputs/outputs in its header and ends with a session record.
Run from the project root with the documented interpreters (never activated; see `docs/conventions.md`):

```bash
unset R_LIBS_USER R_LIBS_SITE R_LIBS; export TMPDIR=$PWD/temp/scratch/rtmp
RS=/path/to/r_env/bin/Rscript
$RS --vanilla analysis/<script>.R
```

| step | script | what it does | main outputs |
|---|---|---|---|
| 01 | `01_prepare_pbmc3k_pcs.R` | pbmc3k -> standard preprocessing -> PC matrix (reference space) | `temp/pbmc3k/` (promoted copy: `r_objects/pbmc3k/`) |
| 02 | (CLI) `r_scripts/run_knn_sleepwalk_cli.R` | KnnSleepwalk neighbour overlap + embeddings (UMAP, t-SNE), optional HTML | `*_embeddings.rds`, `*_overlap.csv` |
| 03 / 05 / 09 | `03_prepare_gbonilla_pcs.R`, `05_..._10k_pcs.R`, `09_prepare_gbonilla_full_pcs.R` | Garcia-Bonilla: 2,700 / 10,008-cell stratified subsample, and all 43,269 cells, same preprocessing | `pcs.rds`, `cell_annotations.csv` (copies in `r_objects/`) |
| 04 / 06 | `04_summarise_overlap_gbonilla.R`, `06_summarise_overlap_gbonilla_10k.R` | overlap summaries by group | `overlap_by_group.csv` (copies in `r_outputs/`) |
| 08 | `08_prepare_pbmc_small_demo.R` | 80-cell stress dataset with exact ties | `temp/pbmc_small/` (copy in `r_objects/pbmc_small/`) |
| 10 | `10_embed_gbonilla_full.R` | UMAP + t-SNE of the full dataset | `embeddings.rds` |
| 11 | `11_neighbour_check_gbonilla_full.R` | independent RANN neighbour reference for the full viewer | `per_cell_rann.csv` (copy in `r_outputs/gbonilla_full/`) |
| 12-14 | `12_plot_celltype_embeddings.R`, `13_plot_knn_preservation_summary.R`, `14_plot_neighbour_preview.R` | figures (promoted from temp/ 2026-11-03; PNGs byte-identical to the originals) | `figures/` -- need researcher visual sign-off |

Notes
* Staged intermediate data still live in `temp/` where the older scripts and tests read them; verified copies are in `r_objects/` and `r_outputs/`
  Scripts 12-14 read annotations/summaries from the copies and embedding CSVs/old pages from `temp/`.
* The hover viewer (page builder, CLI, tests, UI harness): `r_scripts/knn_hover_viewer/README.md`. The decisive neighbour test:
  `tests/neighbour_exactness_verification/README.md` (and `scripts/run_all_arms.sh` for the order of the arms).
