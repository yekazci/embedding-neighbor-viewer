"""Arm T2: numpy brute force on the coordinates DECODED FROM THE BUILT PAGE's JSON payload (what the page actually carries), with the
page's own cell-id list as barcodes. Tie-inclusive rule. Independent of T1's data path (raw .f64 exports) and of the page's JavaScript.

Pages are expected at <run>/04_pages/<dataset>__<embedding>.html.

    $PY -I -B tests/neighbour_exactness_verification/scripts/arm_t2_page_numpy.py --run-dir <run> [--datasets a,b]
"""
import argparse
import base64
import json
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import canonical as C  # noqa: E402


def read_page_fn(path: str):
    html = open(path, encoding="utf-8").read()
    m = re.search(r'<script id="viewer-data" type="application/json">(.*?)</script>', html, re.S)
    d = json.loads(m.group(1))
    n, dref = d["n"], d["dRef"]
    emb = np.frombuffer(base64.b64decode(d["emb_b64"]), dtype="<f8").reshape(n, 2)
    ref = np.frombuffer(base64.b64decode(d["ref_b64"]), dtype="<f8").reshape(n, dref)
    return d["ids"], emb, ref


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--datasets", default=",".join(d for d in C.DATASETS))
    a = ap.parse_args()
    run_id = os.path.basename(os.path.normpath(a.run_dir))
    for ds in a.datasets.split(","):
        queries = C.load_queries_fn(ds)
        for emb_name in C.EMBEDDINGS:
            page = os.path.join(a.run_dir, "04_pages", f"{ds}__{emb_name}.html")
            ids, emb, ref = read_page_fn(page)
            pos = {b: i for i, b in enumerate(ids)}
            for k in C.KS[ds]:
                rows = []
                for space, x in (("picture", emb), ("reference", ref)):
                    for q in queries:
                        d2 = ((x - x[pos[q]]) ** 2).sum(axis=1)
                        thr = np.partition(d2, k - 1)[k - 1]
                        idx = [j for j in np.flatnonzero(d2 <= thr) if j != pos[q]]
                        for rk, j in enumerate(sorted(idx, key=lambda j: (d2[j], ids[j])), 1):
                            rows.append(dict(run_id=run_id, dataset=ds, embedding=emb_name, space=space, k=k, query_barcode=q, arm="T2",
                                             neighbour_barcode=ids[j], rank=rk, reported_distance=float(d2[j]), arm_self_included=True,
                                             source_file=page))
                C.write_table_fn(C.table_path_fn(a.run_dir, "T2", ds, emb_name, k), rows)
            print(f"T2 {ds} {emb_name} done")
    return 0


if __name__ == "__main__":
    sys.exit(main())
