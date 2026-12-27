"""Shared I/O ONLY for the neighbour-exactness verification (no neighbour logic lives here).

Canonical arm output: one TSV per (arm, dataset, embedding, k) at
    <run>/03_arms/<arm>/<dataset>__<embedding>/neighbours_k<k>.tsv
with columns
    run_id dataset embedding space k query_barcode arm neighbour_barcode rank reported_distance arm_self_included source_file
  * space: "picture" (2D embedding) or "reference" (first 10 PCs)
  * the QUERY CELL IS NOT LISTED as its own neighbour; k counts the query (k = 10 -> 9 other cells, or more at exact ties for
    tie-inclusive arms)
  * rank: 1..m by increasing distance (ties ordered by barcode, for determinism only)
  * reported_distance: SQUARED Euclidean distance as the arm computed/received it (arms reporting plain distances square it);
    NA when the arm reports none
  * arm_self_included: whether the arm's own native output contained the query cell (True/False)
"""
import csv
import os

import numpy as np

DATASETS = ("gbonilla_full", "gbonilla10k", "gbonilla2700", "pbmc3k", "pbmc_small")
EMBEDDINGS = ("umap", "tsne")
SPACES = ("picture", "reference")
KS = {"gbonilla_full": (10, 20, 100), "gbonilla10k": (10, 20, 100), "gbonilla2700": (10, 20, 100),
      "pbmc3k": (10, 20, 100), "pbmc_small": (10, 20),
      "probe": (2, 3, 4, 5, 6)}            # k = 100 exceeds the 80 cells of pbmc_small
N_PCS = 10
COLUMNS = ("run_id", "dataset", "embedding", "space", "k", "query_barcode", "arm", "neighbour_barcode", "rank",
           "reported_distance", "arm_self_included", "source_file")
PROTOCOL = "tests/neighbour_exactness_verification/00_protocol"


def load_inputs_fn(run_dir: str, dataset: str):
    """Raw float64 inputs written by export_inputs.R: (barcodes list, reference n x 10, umap n x 2, tsne n x 2)."""
    d = os.path.join(run_dir, "02_inputs", dataset)
    with open(os.path.join(d, "barcodes.txt")) as fh:
        barcodes = [ln.rstrip("\n") for ln in fh]
    n = len(barcodes)
    ref = np.fromfile(os.path.join(d, "reference10.f64"), dtype="<f8").reshape(n, N_PCS)
    umap = np.fromfile(os.path.join(d, "umap.f64"), dtype="<f8").reshape(n, 2)
    tsne = np.fromfile(os.path.join(d, "tsne.f64"), dtype="<f8").reshape(n, 2)
    return barcodes, ref, umap, tsne


def load_queries_fn(dataset: str):
    with open(os.path.join(PROTOCOL, f"query_cells_{dataset}.txt")) as fh:
        return [ln.rstrip("\n") for ln in fh if ln.strip()]


def table_path_fn(run_dir: str, arm: str, dataset: str, embedding: str, k: int) -> str:
    return os.path.join(run_dir, "03_arms", arm, f"{dataset}__{embedding}", f"neighbours_k{k}.tsv")


def write_table_fn(path: str, rows) -> int:
    """rows: iterable of dicts with the canonical columns. Refuses to overwrite."""
    if os.path.exists(path):
        raise FileExistsError(f"{path} exists; arm outputs are never overwritten (new run folder instead)")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    n = 0
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(COLUMNS)
        for r in rows:
            w.writerow([repr(r[c]) if isinstance(r[c], float) else r[c] for c in COLUMNS])
            n += 1
    return n


def read_table_fn(path: str):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))
