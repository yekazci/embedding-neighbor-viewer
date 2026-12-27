# Protocol (FROZEN before any real-data arm is run)

Question: do the neighbour BARCODES presented by our hover viewer equal (a) the true exact k nearest cells, (b) what the original
KnnSleepwalk presents, (c) what Seurat's / scanpy's own neighbour functions return? Everything is compared by barcode.

## Definitions
* picture = 2D embedding (UMAP or t-SNE, full-precision doubles); reference = first 10 PCs (`pcs.rds`); Euclidean; the rule uses squared distances.
* Neighbour set of a query for k: every cell whose squared distance is <= the k-th smallest among ALL cells (query counted at 0); k counts
  the query; the canonical output EXCLUDES the query. k in {10, 20, 100} (pbmc_small: {10, 20}; probe: 2..6).
* Datasets: gbonilla_full (43,269), gbonilla10k (10,008), gbonilla2700 (2,700), pbmc3k (2,700), pbmc_small (80, exact ties/duplicates), probe (10, hand-solved).
* Queries: `query_cells.tsv` (selected by `scripts/select_queries.py`, seed 20261103, from barcodes and annotation labels only).

## Arm classes (used by compare.py / compare.R; ARM_CLASS)
| class | arms | rule for PASS |
|---|---|---|
| tie-inclusive ("incl") | T1 T2 T3 K1e K2e V1 V1b V2 | set == truth set exactly |
| arbitrary-tie ("arb") | T4 T5 T6 T6b T7_brute T7_kd T7_ball T7_ckd S1 S2 K1r K2r | PASS-EXACT if equal; PASS-TIE if all strictly-nearer cells present, all other members exactly tied at the k-th distance, size k (k-1 when the arm's own output held the query) |
| approximate ("approx") | S3 S4 S5 (+ `_rep2`) | no pass/fail; recall = min(1, \|set & truth\| / (k-1)) |

Notes fixed in advance: S5 (scanpy) cannot hold zero distances in its sparse matrix, so exact duplicates are not recorded (documented by the probe);
S3 reports annoy float32 distances (distance tolerance does not apply to approximate arms).

## Layers
1. validity: each arm vs the exact set recomputed from the raw float64 inputs, by barcode (+ reported distances, rel. 1e-9).
2. cross-arm: all tie-inclusive arms identical; every other exact arm vs that set.
3. all-cell digests: `T1_digests` (numpy) vs `V1` (the page's own JavaScript) for EVERY cell.
4. readouts: V1b / V2 page counts (n_picture, n_reference, n_shared) vs the truth sets.
5. two comparators (Python `compare.py`, R `compare.R`) must give identical verdicts (`compare_agreement.py`).

## Procedure (order)
probes (hand-written expected sets) -> negative controls -> FREEZE (`freeze.sha256`) -> inputs -> pages (built from the frozen assets) -> arms (each twice
for non-deterministic ones) -> user browser exports (V2) -> compare -> report. Any change after the freeze requires a NEW run folder.

## Documented deviations from the plan text
* S arms use a minimal Seurat object (dummy 1-gene counts; reductions attached from our matrices) instead of subsetting the 11 GB original object:
  FindNeighbors on a reduction does not use counts; this guarantees identical coordinates in every arm.
