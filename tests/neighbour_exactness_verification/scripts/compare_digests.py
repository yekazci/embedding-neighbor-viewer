"""All-cell digest comparison (criterion C): T1_digests (numpy brute force) vs V1 (the page's own JavaScript) for EVERY cell, keyed by
(barcode, k, space); equal number of neighbours and equal digest required. Exit 0 identical, 3 otherwise.

    $PY -I -B tests/neighbour_exactness_verification/scripts/compare_digests.py --run-dir <run> [--datasets a,b] [--out <tsv>]
V1 digests are expected at <run>/03_arms/V1_digests/<dataset>__<embedding>/digests.tsv (copied there by the run procedure).
"""
import argparse
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import canonical as C  # noqa: E402


def load_fn(path):
    out = {}
    for r in csv.DictReader(open(path), delimiter="\t"):
        key = (r["barcode"], r["k"], r["space"])
        if key in out:
            raise ValueError(f"duplicate {key} in {path}")
        out[key] = (r["n_neighbours"], r["digest"])
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--datasets", default=",".join(d for d in C.DATASETS))
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    rows, ok = [], True
    for ds in a.datasets.split(","):
        for emb in C.EMBEDDINGS:
            p1 = os.path.join(a.run_dir, "03_arms", "T1_digests", f"{ds}__{emb}", "digests.tsv")
            p2 = os.path.join(a.run_dir, "03_arms", "V1_digests", f"{ds}__{emb}", "digests.tsv")
            if not (os.path.exists(p1) and os.path.exists(p2)):
                continue
            t, v = load_fn(p1), load_fn(p2)
            only_t, only_v = set(t) - set(v), set(v) - set(t)
            diff = [k for k in set(t) & set(v) if t[k] != v[k]]
            good = not (only_t or only_v or diff)
            ok &= good
            rows.append(dict(dataset=ds, embedding=emb, keys_t1=len(t), keys_v1=len(v), only_t1=len(only_t), only_v1=len(only_v), differing=len(diff),
                             verdict="PASS" if good else "FAIL"))
            print(f"[{'PASS' if good else 'FAIL'}] {ds} {emb}: {len(t)} (cell,k,space) digests; only T1 {len(only_t)}, only V1 {len(only_v)}, differing {len(diff)}")
    if a.out:
        with open(a.out, "w") as fh:
            fh.write("\t".join(rows[0]) + "\n" if rows else "")
            for r in rows:
                fh.write("\t".join(str(x) for x in r.values()) + "\n")
    return 0 if ok and rows else 3


if __name__ == "__main__":
    sys.exit(main())
