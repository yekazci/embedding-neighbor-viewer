# Neighbour-exactness verification, run 2026-11-03_run01 (status: complete; only the optional extra 10k old pages were not run)

Where: `tests/neighbour_exactness_verification/` (protocol frozen: `00_protocol/freeze.sha256`, 65 files; run: `runs/2026-11-03_run01/`).

## Executed (all exit 0) and results
* Inputs: raw float64 exports with read-back identical() check; 5 datasets (full 43,269; 10k; 2.7k; pbmc3k; pbmc_small) + hand-solved 10-cell probe.
* Oracle probe (hand-written answers): T1, T3, K1e exact 40/40; arbitrary-tie tools (RANN, FNN, Bioc, sklearn, scipy, Seurat rann, K1r) exact or tie-subset; recorded in `01_probes/`.
* Negative controls: 14/14 detected (table swaps, k off by one, wrong PCs, rounding, tie rule, broken page code, corrupted exports).
* Validity layer, 38,456 units: **0 FAIL**. Tie-inclusive arms (T1, T2, T3, K1e, K2e, V1, V1b) PASS-EXACT everywhere. Arbitrary-tie arms (RANN, FNN, Bioc x2, sklearn x3, scipy, Seurat rann Neighbor+graph, K1r, K2r) PASS-EXACT on all four main datasets; differences only on pbmc_small (58 units, all proven exact ties, PASS-TIE).
* Cross-arm: no disagreement inside the tie-inclusive group. Python and R comparators agree on all 38,456 units.
* Criterion C: per-cell digests of the page's own JavaScript (V1) equal numpy brute force (T1) for EVERY cell, k = 10/20/100, both spaces and embeddings (e.g. 259,614 digests per embedding on the full dataset), all 10 pages.
* V1b (UI harness on the built pages): 534-1,016 checks per page, 0 failures; page readout counts equal truth for all query cells.
* Original KnnSleepwalk: K1e/K1r fresh runs on 2.7k, 10k, pbmc3k, pbmc_small; K2 parsed from the existing old pages (2.7k, pbmc3k, pbmc_small): all agree (page coordinates equal frozen coordinates).
* Approximate arms (recall vs exact, no pass/fail): Seurat default annoy mean recall 0.983-1.000 (worst reference-space mean 0.983 on 2.7k; worst single cell 0.79); identical between the two repeats (deterministic here); scanpy default 1.000 on all but pbmc_small reference (0.995), including >4,096 cells (pynndescent happened to be exact on the query cells).
* Export panel added (opt-in `--export-panel`); 87 R checks pass; neighbour core bytes unchanged.

## Not done / pending
* V2 DONE 2026-11-03: all 10 browser exports (real browser, outside JupyterLab) ingested (CRC valid), 1,624 units PASS-EXACT, readouts 812/812 PASS; final comparison 40,080 units, 0 FAIL, Python and R comparators identical. Two pbmc_small exports were first REJECTED (k list contained 100, then 80; kept in 05_viewer_exports/originals_as_downloaded/) and redone with 10,20.
* K1-full DONE 2026-11-03 (approved by the researcher): original KnnSleepwalk::MakeNnMatrix on all 43,269 cells, exact (K1e) and rann (K1r) modes, k = 10/20/100, reference + UMAP + t-SNE; 45 min wall, peak 62 GB RAM (cap 120 GB); 252/252 units PASS-EXACT for each mode, no ties on this dataset.
* NOT run: the 3 extra 1 GB 10k old pages (K2 for 10k) and parsing the existing 10k page; K1 on 10k already covers the original function there.
* Arm V2h (node-driven export panel) was ingested but is not in the comparator's arm list, so it is not in the verdict tables; the harness checked only that page state is restored.
* Annoy/scanpy repeat covers 2 runs only.

## Scope audit (`07_report/scope_audit.txt`)
Project writes as planned. ONE deviation: 82 regenerable numba cache files were written inside scanpy_env (pynndescent `__pycache__`) by the S5 run despite NUMBA_CACHE_DIR; not deleted. Plan-file and /tmp/claude-* harness files not under my control.

## Validation state
TESTED (software behaviour, neighbour identity on 21 query cells per main dataset, all cells by digest for V1). Not VALIDATED: researcher review and the real-browser step are outstanding. PCA/UMAP/t-SNE correctness and the choice of reference space are out of scope.
