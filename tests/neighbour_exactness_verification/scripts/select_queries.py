"""Select the frozen query cells for the neighbour-exactness verification (protocol: 00_protocol/protocol.md).

Uses ONLY barcodes and annotation labels (never an embedding, a neighbour result or a test outcome), a fixed seed and sorted
inputs, so the list is reproducible and cannot be steered by results.

Rules (as approved in the plan):
  * Garcia-Bonilla: the 833 barcodes present in the full, 10k and 2.7k subsets; one random cell per main cell type present
    (sorted type order) + random extra cells up to 20 -> the SAME 20 barcodes for all three subsets; plus the slide-7 cell
    (full and 2.7k only, if present in the subset).
  * pbmc3k: one random cell per non-empty Seurat annotation + random extra cells up to 20.
  * pbmc_small: all 80 cells.

Run from the project root with the reporting interpreter (absolute path, never activated):
    PY=/path/to/reporting_env/bin/python3
    $PY -I -B tests/neighbour_exactness_verification/scripts/select_queries.py
Writes (refuses to overwrite): 00_protocol/query_cells.tsv and 00_protocol/query_cells_<dataset>.txt
"""
import csv
import os
import random
import sys

SEED = 20261103
N_QUERIES = 20
SLIDE7 = "BRS02R3TGTCCTACCCCG"
OUT_DIR = "tests/neighbour_exactness_verification/00_protocol"
SRC = {
    "gbonilla_full": ("temp/gbonilla_full/cell_annotations.csv", "main_cell_types"),
    "gbonilla10k": ("temp/gbonilla_10k/cell_annotations.csv", "main_cell_types"),
    "gbonilla2700": ("temp/gbonilla/cell_annotations.csv", "main_cell_types"),
    "pbmc3k": ("temp/pbmc3k/cell_annotations.csv", "seurat_annotations"),
    "pbmc_small": ("temp/pbmc_small/cell_annotations.csv", None),
}


def read_fn(path: str, label_col):
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    return {r["cell"]: (r[label_col] if label_col else "") for r in rows}


def pick_fn(labels: dict, pool: list, rng: random.Random):
    """One random cell per non-empty label (sorted label order), then random extras up to N_QUERIES."""
    chosen = []
    by_label = {}
    for b in sorted(pool):
        lab = labels[b]
        if lab not in ("", "NA"):
            by_label.setdefault(lab, []).append(b)
    for lab in sorted(by_label):
        chosen.append((rng.choice(by_label[lab]), f"type:{lab}"))
    left = [b for b in sorted(pool) if b not in {c for c, _ in chosen}]
    for b in rng.sample(left, N_QUERIES - len(chosen)):
        chosen.append((b, "random"))
    return chosen


def main() -> int:
    ann = {d: read_fn(p, c) for d, (p, c) in SRC.items()}
    rng = random.Random(SEED)
    out = {}
    shared = sorted(set(ann["gbonilla_full"]) & set(ann["gbonilla10k"]) & set(ann["gbonilla2700"]))
    print(f"triple-intersection barcodes: {len(shared)}")
    gb = pick_fn(ann["gbonilla_full"], shared, rng)
    for d in ("gbonilla_full", "gbonilla10k", "gbonilla2700"):
        out[d] = list(gb)
    for d in ("gbonilla_full", "gbonilla2700"):
        if SLIDE7 in ann[d] and SLIDE7 not in {b for b, _ in out[d]}:
            out[d].append((SLIDE7, "slide7"))
    out["pbmc3k"] = pick_fn(ann["pbmc3k"], list(ann["pbmc3k"]), rng)
    out["pbmc_small"] = [(b, "all") for b in sorted(ann["pbmc_small"])]
    os.makedirs(OUT_DIR, exist_ok=True)
    tsv = os.path.join(OUT_DIR, "query_cells.tsv")
    if os.path.exists(tsv):
        print(f"ERROR: {tsv} exists; the query list is frozen and is never overwritten", file=sys.stderr)
        return 2
    with open(tsv, "w") as fh:
        fh.write("dataset\tbarcode\trole\n")
        for d, lst in out.items():
            for b, role in lst:
                fh.write(f"{d}\t{b}\t{role}\n")
            with open(os.path.join(OUT_DIR, f"query_cells_{d}.txt"), "w") as f2:
                f2.write("\n".join(b for b, _ in lst) + "\n")
            print(f"{d}: {len(lst)} queries; roles: {sorted({r.split(':')[0] for _, r in lst})}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
