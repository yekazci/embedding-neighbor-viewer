# Neighbour-exactness verification

Decisive test that the neighbour barcodes shown by our hover viewer equal the exact k nearest cells, the original KnnSleepwalk neighbours, and
(for the exact search modes) Seurat's own neighbours. Plan and result summary:
in `docs/verification.md`.

* `00_protocol/` FROZEN protocol, acceptance criteria, query cells, oracle probes (hand-solved), manifests and `freeze.sha256`.
* `scripts/` one script per arm (`arm_*`), shared I/O only in `canonical.py`, comparators `compare.py` + `compare.R` + `compare_agreement.py`,
  `negative_controls.py`, `ingest_viewer_exports.py`, `select_queries.py`, `export_inputs.R`, `check_probes.py`.
* `runs/<date_runNN>/` all outputs of one run (never overwritten; a change after the freeze means a new run folder).

Interpreters (absolute paths, never activated; see `docs/conventions.md`):
`PY` reporting env python, `PYSC` scanpy_env python (T7, S5), `NODE` reporting env node (V1, V1b), `RS` R 4.5 `Rscript --vanilla`.
Run everything from the project root; temp files only under `temp/scratch/`.
