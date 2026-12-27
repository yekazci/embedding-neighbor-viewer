"""Arm T1-digests: per-cell digests of the neighbour sets of ALL cells, by numpy brute force on the raw float64 exports.

Same scheme as arm_v1_node.js: digest = first 16 hex of sha256 of the sorted neighbour barcodes (query excluded) joined by "\n";
tie-inclusive rule (every cell at squared distance <= the k-th smallest, query counted). Writes
    <run>/03_arms/T1_digests/<dataset>__<embedding>/digests.tsv      (barcode k space n_neighbours digest)

    $PY -I -B tests/neighbour_exactness_verification/scripts/arm_t1_digests.py --run-dir <run> [--datasets a,b]
"""
import argparse
import hashlib
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import canonical as C  # noqa: E402


def digest_fn(names) -> str:
    return hashlib.sha256("\n".join(sorted(names)).encode()).hexdigest()[:16]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--datasets", default=",".join(d for d in C.DATASETS))
    ap.add_argument("--chunk", type=int, default=64)
    a = ap.parse_args()
    for ds in a.datasets.split(","):
        barcodes, ref, umap, tsne = C.load_inputs_fn(a.run_dir, ds)
        bc = np.array(barcodes)
        n = len(barcodes)
        ks = C.KS[ds]
        for emb_name, emb in (("umap", umap), ("tsne", tsne)):
            out = os.path.join(a.run_dir, "03_arms", "T1_digests", f"{ds}__{emb_name}", "digests.tsv")
            if os.path.exists(out):
                raise FileExistsError(out)
            os.makedirs(os.path.dirname(out), exist_ok=True)
            with open(out, "w") as fh:
                fh.write("barcode\tk\tspace\tn_neighbours\tdigest\n")
                for space, x in (("picture", emb), ("reference", ref)):
                    for start in range(0, n, a.chunk):
                        rows = np.arange(start, min(start + a.chunk, n))
                        d2 = ((x[rows][:, None, :] - x[None, :, :]) ** 2).sum(axis=2)
                        for k in ks:
                            thr = np.partition(d2, k - 1, axis=1)[:, k - 1]
                            mask = d2 <= thr[:, None]
                            mask[np.arange(len(rows)), rows] = False
                            for r, i in enumerate(rows):
                                names = bc[mask[r]]
                                fh.write(f"{barcodes[i]}\t{k}\t{space}\t{len(names)}\t{digest_fn(names)}\n")
            print(f"T1_digests {ds} {emb_name}: done")
    return 0


if __name__ == "__main__":
    sys.exit(main())
