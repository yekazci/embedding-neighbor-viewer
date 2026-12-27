"""Arm T1: numpy brute force on the raw float64 exports (reporting-env python). Tie-inclusive rule.

For each query: squared distances to ALL cells (query at 0), threshold = k-th smallest (query counted), neighbours = every
other cell with squared distance <= threshold. Independent of every other arm (own data path: the raw .f64 files).

    PY=/path/to/reporting_env/bin/python3
    $PY -I -B tests/neighbour_exactness_verification/scripts/arm_t1_numpy.py --run-dir <run> [--datasets a,b] [--arm-name T1]
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import canonical as C  # noqa: E402


def neighbours_fn(x: np.ndarray, qi: int, k: int):
    d2 = ((x - x[qi]) ** 2).sum(axis=1)
    thr = np.partition(d2, k - 1)[k - 1]                  # query counted at 0 -> k includes the query
    idx = np.flatnonzero(d2 <= thr)
    return idx[idx != qi], d2


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--datasets", default=",".join(C.DATASETS))
    ap.add_argument("--arm-name", default="T1")
    a = ap.parse_args()
    run_id = os.path.basename(os.path.normpath(a.run_dir))
    for ds in a.datasets.split(","):
        barcodes, ref, umap, tsne = C.load_inputs_fn(a.run_dir, ds)
        pos = {b: i for i, b in enumerate(barcodes)}
        queries = C.load_queries_fn(ds)
        src = os.path.join(a.run_dir, "02_inputs", ds)
        for emb_name, emb in (("umap", umap), ("tsne", tsne)):
            for k in C.KS[ds]:
                rows = []
                for space, x in (("picture", emb), ("reference", ref)):
                    for q in queries:
                        idx, d2 = neighbours_fn(x, pos[q], k)
                        order = sorted(idx, key=lambda j: (d2[j], barcodes[j]))
                        for r, j in enumerate(order, 1):
                            rows.append(dict(run_id=run_id, dataset=ds, embedding=emb_name, space=space, k=k, query_barcode=q,
                                             arm=a.arm_name, neighbour_barcode=barcodes[j], rank=r, reported_distance=float(d2[j]),
                                             arm_self_included=True, source_file=src))
                n = C.write_table_fn(C.table_path_fn(a.run_dir, a.arm_name, ds, emb_name, k), rows)
                print(f"{a.arm_name} {ds} {emb_name} k={k}: {n} rows")
    return 0


if __name__ == "__main__":
    sys.exit(main())
