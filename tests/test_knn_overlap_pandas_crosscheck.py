"""Independent pandas/numpy re-computation of the per-cell kNN overlap table.

Why: the R overlap table (r_scripts/knn_sleepwalk_distortion.R::knn_overlap_fn) feeds reported numbers,
so docs/conventions.md requires it to be recomputed in pandas and compared.

Run with the documented reporting interpreter (absolute path, never activated):
    PY=/path/to/reporting_env/bin/python3
    $PY tests/test_knn_overlap_pandas_crosscheck.py --dir <output-dir> --prefix <prefix> --k 10 \
        [--metric euclidean]

Inputs are the files the R CLI wrote with --export-inputs-csv:
    <prefix>_reference.csv, <prefix>_embedding_<name>.csv, <prefix>_overlap.csv

Independence caveat: this re-implements the neighbour rule from its documented definition (neighbours =
cells whose distance is <= the k-th smallest distance in the row, the cell itself included and then
removed), using numpy brute-force distances, not KnnSleepwalk. It shares the INPUT files and the rule
with the R code, so it detects implementation errors (indexing, joins, orientation, dtype), not a wrong
choice of rule or reference space. With continuous data ties are not expected; if the R table reports
more than k - 1 neighbours for some cell, ties exist and exact agreement still holds only because the
same <= rule is used.

Exit codes: 0 all agree, 2 bad arguments/inputs, 3 disagreement or failure.
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd


def read_matrix(path: str) -> pd.DataFrame:
    df = pd.read_csv(path)
    if df.columns[0] != "cell":
        raise ValueError(f"{path}: first column must be 'cell'")
    if df["cell"].duplicated().any():
        raise ValueError(f"{path}: duplicated cell ids")
    return df.set_index("cell").astype(float)


def distance_matrix(x: np.ndarray, metric: str, chunk: int = 500) -> np.ndarray:
    """Brute-force pairwise distances, computed in row chunks so memory stays small at 10k+ cells.

    Each element is computed with exactly the same operations as the earlier un-chunked version
    (reduction over the feature axis only), so results are identical, only the peak memory differs.
    """
    if metric == "cosine":
        norm = np.linalg.norm(x, axis=1, keepdims=True)
        return 1.0 - (x @ x.T) / (norm @ norm.T)
    if metric not in ("euclidean", "manhattan"):
        raise ValueError(f"unknown metric {metric}")
    n = x.shape[0]
    out = np.empty((n, n), dtype=float)
    for start in range(0, n, chunk):
        diff = x[start:start + chunk, None, :] - x[None, :, :]
        if metric == "euclidean":
            out[start:start + chunk] = np.sqrt((diff**2).sum(axis=2))
        else:
            out[start:start + chunk] = np.abs(diff).sum(axis=2)
    return out


def neighbour_mask(dist: np.ndarray, k: int) -> np.ndarray:
    """True where distance <= the k-th smallest of the row (self included, as in MakeNnMatrix)."""
    kth = np.sort(dist, axis=1)[:, k - 1][:, None]
    return dist <= kth


def overlap_table(embedding: pd.DataFrame, reference: pd.DataFrame, k: int, metric: str) -> pd.DataFrame:
    if not embedding.index.equals(reference.index):
        raise ValueError("embedding and reference cell order differ")
    emb = neighbour_mask(distance_matrix(embedding.to_numpy(), "euclidean"), k)
    ref = neighbour_mask(distance_matrix(reference.to_numpy(), metric), k)
    n_emb = emb.sum(axis=1) - 1  # remove the cell itself
    n_ref = ref.sum(axis=1) - 1
    n_shared = (emb & ref).sum(axis=1) - 1
    return pd.DataFrame(
        {
            "cell": embedding.index,
            "n_embedding": n_emb,
            "n_reference": n_ref,
            "n_shared": n_shared,
            "frac_reference_preserved": n_shared / n_ref,
            "jaccard": n_shared / (n_emb + n_ref - n_shared),
        }
    )


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", required=True, help="directory with the R CLI outputs")
    ap.add_argument("--prefix", required=True)
    ap.add_argument("--k", type=int, required=True)
    ap.add_argument("--metric", default="euclidean", choices=["euclidean", "cosine", "manhattan"])
    ap.add_argument("--tol", type=float, default=1e-9, help="absolute tolerance for fractions")
    try:
        args = ap.parse_args()
    except SystemExit as exc:
        return int(exc.code) if exc.code is not None else 2

    ref_path = os.path.join(args.dir, f"{args.prefix}_reference.csv")
    r_path = os.path.join(args.dir, f"{args.prefix}_overlap.csv")
    emb_prefix = f"{args.prefix}_embedding_"
    try:
        emb_files = sorted(f for f in os.listdir(args.dir) if f.startswith(emb_prefix) and f.endswith(".csv"))
        if not (os.path.exists(ref_path) and os.path.exists(r_path) and emb_files):
            raise FileNotFoundError("need reference, overlap and embedding CSVs (run the CLI with --export-inputs-csv)")
        reference = read_matrix(ref_path)
        r_tbl = pd.read_csv(r_path)
    except (OSError, ValueError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2

    ok = True
    py_parts = []
    for f in emb_files:
        name = f[len(emb_prefix):-len(".csv")]
        part = overlap_table(read_matrix(os.path.join(args.dir, f)), reference, args.k, args.metric)
        part.insert(0, "embedding", name)
        py_parts.append(part)
    py_tbl = pd.concat(py_parts, ignore_index=True)

    print(f"R rows: {len(r_tbl)} | pandas rows: {len(py_tbl)} | embeddings: {sorted(py_tbl['embedding'].unique())}")
    if len(r_tbl) != len(py_tbl):
        print("FAIL: row counts differ")
        return 3

    # two-key join; cardinality asserted so a silent row multiplication cannot hide
    try:
        merged = r_tbl.merge(py_tbl, on=["embedding", "cell"], suffixes=("_r", "_py"), validate="one_to_one")
    except pd.errors.MergeError as exc:
        print(f"FAIL: join cardinality violated: {exc}")
        return 3
    if len(merged) != len(r_tbl):
        print(f"FAIL: join changed the row count ({len(r_tbl)} -> {len(merged)})")
        return 3

    for col in ["n_embedding", "n_reference", "n_shared"]:
        bad = (merged[f"{col}_r"] != merged[f"{col}_py"]).sum()
        print(f"[{'PASS' if bad == 0 else 'FAIL'}] {col}: {bad} mismatching cells")
        ok &= bad == 0
    for col in ["frac_reference_preserved", "jaccard"]:
        diff = (merged[f"{col}_r"] - merged[f"{col}_py"]).abs().max()
        print(f"[{'PASS' if diff <= args.tol else 'FAIL'}] {col}: max abs diff {diff:.3e} (tol {args.tol:g})")
        ok &= diff <= args.tol

    summ = merged.groupby("embedding").agg(
        mean_frac_r=("frac_reference_preserved_r", "mean"),
        mean_frac_py=("frac_reference_preserved_py", "mean"),
        mean_jaccard_r=("jaccard_r", "mean"),
        mean_jaccard_py=("jaccard_py", "mean"),
    )
    print(summ.to_string())
    for col in ["frac", "jaccard"]:
        d = (summ[f"mean_{col}_r"] - summ[f"mean_{col}_py"]).abs().max()
        print(f"[{'PASS' if d <= args.tol else 'FAIL'}] per-embedding mean {col}: max abs diff {d:.3e}")
        ok &= d <= args.tol

    print("ALL AGREE" if ok else "DISAGREEMENT FOUND")
    return 0 if ok else 3


if __name__ == "__main__":
    sys.exit(main())
