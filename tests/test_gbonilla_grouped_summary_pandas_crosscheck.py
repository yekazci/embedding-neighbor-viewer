"""Independent pandas re-computation of analysis/04_summarise_overlap_gbonilla.R.

docs/conventions.md requires a pandas check for any multi-key join, reshape or reported grouped aggregation.
This script rebuilds the joined table and every group summary from the same CSV inputs, using a loop
over groupings instead of an R-style pivot, and compares it to the R output.

Run with the documented reporting interpreter (absolute path, never activated):
    PY=/path/to/reporting_env/bin/python3
    $PY -I tests/test_gbonilla_grouped_summary_pandas_crosscheck.py

Independence caveat: shares the input CSVs with the R code; it detects join, reshape and aggregation
errors, not a wrong choice of grouping or of reference space.
Exit codes: 0 all agree, 2 bad inputs, 3 disagreement.
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

GROUPINGS = ["main_cell_types", "treatment", "sample"]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", default="temp/gbonilla")
    ap.add_argument("--k10-overlap", default="run_k10/gbonilla_overlap.csv",
                    help="k = 10 overlap CSV, relative to --dir")
    ap.add_argument("--k100-overlap", default="run_k100/gbonilla_k100_overlap.csv",
                    help="k = 100 overlap CSV, relative to --dir")
    ap.add_argument("--tol", type=float, default=1e-12)
    args = ap.parse_args()

    paths = {
        10: os.path.join(args.dir, args.k10_overlap),
        100: os.path.join(args.dir, args.k100_overlap),
    }
    ann_path = os.path.join(args.dir, "cell_annotations.csv")
    r_path = os.path.join(args.dir, "overlap_by_group.csv")
    missing = [p for p in [*paths.values(), ann_path, r_path] if not os.path.exists(p)]
    if missing:
        print(f"ERROR: missing inputs: {missing}", file=sys.stderr)
        return 2

    ann = pd.read_csv(ann_path)
    if ann["cell"].duplicated().any():
        print("ERROR: duplicated cell ids in annotations", file=sys.stderr)
        return 2
    ov = pd.concat([pd.read_csv(p).assign(k=k) for k, p in paths.items()], ignore_index=True)

    joined = ov.merge(ann, on="cell", how="left", validate="many_to_one")
    ok = True
    for name, cond in {
        "join keeps the row count": len(joined) == len(ov),
        "every overlap row found its annotation": not joined["sample"].isna().any(),
        "rows = 2 k x 2 embeddings x n cells": len(joined) == 2 * 2 * len(ann),
    }.items():
        print(f"[{'PASS' if cond else 'FAIL'}] {name}")
        ok &= bool(cond)

    parts = []
    all_part = joined.assign(grouping="all_cells", group="all")
    parts.append(all_part)
    for g in GROUPINGS:
        parts.append(joined.assign(grouping=g, group=joined[g]))
    long = pd.concat(parts, ignore_index=True)
    if len(long) != 4 * len(joined):
        print("[FAIL] reshape did not give 4 rows per input row")
        return 3

    py = (
        long.groupby(["k", "embedding", "grouping", "group"], sort=False)
        .agg(
            n_cells=("cell", "size"),
            mean_frac_preserved=("frac_reference_preserved", "mean"),
            median_frac_preserved=("frac_reference_preserved", "median"),
            mean_jaccard=("jaccard", "mean"),
        )
        .reset_index()
    )
    r = pd.read_csv(r_path)
    print(f"R rows: {len(r)} | pandas rows: {len(py)}")
    if len(r) != len(py):
        print("[FAIL] group counts differ")
        return 3
    try:
        m = r.merge(py, on=["k", "embedding", "grouping", "group"], suffixes=("_r", "_py"), validate="one_to_one")
    except pd.errors.MergeError as exc:
        print(f"[FAIL] summary join cardinality: {exc}")
        return 3
    if len(m) != len(r):
        print("[FAIL] summary join changed the row count")
        return 3

    bad_n = int((m["n_cells_r"] != m["n_cells_py"]).sum())
    print(f"[{'PASS' if bad_n == 0 else 'FAIL'}] n_cells: {bad_n} mismatching groups")
    ok &= bad_n == 0
    for col in ["mean_frac_preserved", "median_frac_preserved", "mean_jaccard"]:
        d = float(np.abs(m[f"{col}_r"] - m[f"{col}_py"]).max())
        print(f"[{'PASS' if d <= args.tol else 'FAIL'}] {col}: max abs diff {d:.3e} (tol {args.tol:g})")
        ok &= d <= args.tol
    flag_ok = bool((m["small_group"] == (m["n_cells_py"] < 30)).all())
    print(f"[{'PASS' if flag_ok else 'FAIL'}] small_group flag equals n < 30")
    ok &= flag_ok

    print("ALL AGREE" if ok else "DISAGREEMENT FOUND")
    return 0 if ok else 3


if __name__ == "__main__":
    sys.exit(main())
