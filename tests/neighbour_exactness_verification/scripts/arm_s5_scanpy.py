"""Arm S5: scanpy.pp.neighbors with its DEFAULT settings (scanpy_env). n_neighbors = k (scanpy counts the cell itself and does not
store it, so k-1 other cells per row). Exact search below 4,096 cells, approximate (pynndescent) above: recall only for those.

    PYSC=/path/to/scanpy_env/bin/python3
    export TMPDIR=$PWD/temp/scratch NUMBA_CACHE_DIR=$PWD/temp/scratch/numba MPLCONFIGDIR=$PWD/temp/scratch/mpl
    $PYSC -I -B tests/neighbour_exactness_verification/scripts/arm_s5_scanpy.py --run-dir <run> [--datasets a,b] [--arm-suffix _rep2]
"""
import argparse
import os
import sys

import anndata
import numpy as np
import scanpy as sc

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import canonical as C  # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--datasets", default=",".join(d for d in C.DATASETS))
    ap.add_argument("--arm-suffix", default="")
    a = ap.parse_args()
    arm = "S5" + a.arm_suffix
    run_id = os.path.basename(os.path.normpath(a.run_dir))
    for ds in a.datasets.split(","):
        barcodes, ref, umap, tsne = C.load_inputs_fn(a.run_dir, ds)
        pos = {b: i for i, b in enumerate(barcodes)}
        qi = [pos[q] for q in C.load_queries_fn(ds)]
        src = os.path.join(a.run_dir, "02_inputs", ds)
        for emb_name, emb in (("umap", umap), ("tsne", tsne)):
            for k in C.KS[ds]:
                rows = []
                for space, x in (("picture", emb), ("reference", ref)):
                    ad = anndata.AnnData(np.zeros((len(barcodes), 1), dtype="float32"))
                    ad.obsm["X_test"] = x.copy()
                    sc.pp.neighbors(ad, n_neighbors=k, use_rep="X_test")
                    dm = ad.obsp["distances"].tocsr()
                    for q in qi:
                        sl = slice(dm.indptr[q], dm.indptr[q + 1])
                        pairs = sorted((float(d) ** 2, barcodes[j]) for j, d in zip(dm.indices[sl], dm.data[sl]) if j != q)
                        for rk, (d2, b) in enumerate(pairs, 1):
                            rows.append(dict(run_id=run_id, dataset=ds, embedding=emb_name, space=space, k=k, query_barcode=barcodes[q],
                                             arm=arm, neighbour_barcode=b, rank=rk, reported_distance=d2, arm_self_included=False,
                                             source_file=src))
                C.write_table_fn(C.table_path_fn(a.run_dir, arm, ds, emb_name, k), rows)
        print(f"{arm} {ds} done")
    return 0


if __name__ == "__main__":
    sys.exit(main())
