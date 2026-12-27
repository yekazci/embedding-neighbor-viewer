"""Arm T7: scikit-learn (brute / kd_tree / ball_tree) and scipy cKDTree exact searches, run in scanpy_env.

Arm names: T7_brute, T7_kd, T7_ball, T7_ckd. Each returns exactly k cells (query included when it is its own nearest), arbitrary at ties.

    PYSC=/path/to/scanpy_env/bin/python3
    export TMPDIR=$PWD/temp/scratch NUMBA_CACHE_DIR=$PWD/temp/scratch/numba MPLCONFIGDIR=$PWD/temp/scratch/mpl
    $PYSC -I -B tests/neighbour_exactness_verification/scripts/arm_t7_sklearn.py --run-dir <run> [--datasets a,b]
"""
import argparse
import os
import sys

import numpy as np
from scipy.spatial import cKDTree
from sklearn.neighbors import NearestNeighbors

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import canonical as C  # noqa: E402


def search_fn(method: str, x: np.ndarray, qi: np.ndarray, k: int):
    """Return (index matrix, distance matrix) of the k nearest cells of each query, as the library reports them."""
    if method == "T7_ckd":
        dist, idx = cKDTree(x).query(x[qi], k=k)
        return idx, dist
    algo = {"T7_brute": "brute", "T7_kd": "kd_tree", "T7_ball": "ball_tree"}[method]
    return NearestNeighbors(n_neighbors=k, algorithm=algo).fit(x).kneighbors(x[qi])[::-1]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--datasets", default=",".join(d for d in C.DATASETS))
    a = ap.parse_args()
    run_id = os.path.basename(os.path.normpath(a.run_dir))
    for ds in a.datasets.split(","):
        barcodes, ref, umap, tsne = C.load_inputs_fn(a.run_dir, ds)
        pos = {b: i for i, b in enumerate(barcodes)}
        qi = np.array([pos[q] for q in C.load_queries_fn(ds)])
        src = os.path.join(a.run_dir, "02_inputs", ds)
        for method in ("T7_brute", "T7_kd", "T7_ball", "T7_ckd"):
            for emb_name, emb in (("umap", umap), ("tsne", tsne)):
                for k in C.KS[ds]:
                    rows = []
                    for space, x in (("picture", emb), ("reference", ref)):
                        idx_m, dist_m = search_fn(method, x, qi, k)
                        for r, q in enumerate(qi):
                            keep = idx_m[r] != q
                            pairs = sorted(zip((dist_m[r][keep] ** 2).tolist(), [barcodes[j] for j in idx_m[r][keep]]))
                            for rk, (d2, b) in enumerate(pairs, 1):
                                rows.append(dict(run_id=run_id, dataset=ds, embedding=emb_name, space=space, k=k,
                                                 query_barcode=barcodes[q], arm=method, neighbour_barcode=b, rank=rk,
                                                 reported_distance=d2, arm_self_included=bool((~keep).any()), source_file=src))
                    C.write_table_fn(C.table_path_fn(a.run_dir, method, ds, emb_name, k), rows)
            print(f"{method} {ds} done")
    return 0


if __name__ == "__main__":
    sys.exit(main())
