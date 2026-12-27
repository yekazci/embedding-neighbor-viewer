"""The neighbour rule of the hover viewer versus the neighbour matrices stored in the OLD KnnSleepwalk pages.

In an old page the neighbour set of cell i in a panel is the set of ZEROS in row i of that panel's embedded N x N
matrix. This applies the viewer's rule (every cell at distance <= the k-th smallest among all cells, the cell itself
counted; tied cells are all included) to the full-precision data of the corresponding NEW page and compares the sets for
EVERY cell and BOTH panels. A Python MIRROR of viewer_core.js: the JavaScript is NOT executed.

Pairs: the eight 2,700-cell old pages, and (with --include-10k, about 2-3 minutes and ~15 GB RAM) the 1 GB 10,008-cell
UMAP page that browsers cannot open. Old pages built with the approximate RANN search (--rann) pick arbitrarily among
cells tied at the k-th distance; the data checked here have NO such ties (counted and printed), so the sets agree.

Run with the reporting interpreter by absolute path (never activated), from the project root:
    PY=/path/to/reporting_env/bin/python3
    $PY -I tests/test_knn_hover_viewer_vs_old_pages.py [--include-10k]
Exit codes: 0 all agree, 2 missing inputs, 3 disagreement.
"""
import os
import re
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import test_knn_hover_viewer_page_data as T  # noqa: E402

PAIRS = [  # old KnnSleepwalk page, new viewer page, k
    ("temp/gbonilla/run_k10/gbonilla_umap.html", "temp/knn_viewer/gbonilla2700_umap.html", 10),
    ("temp/gbonilla/run_k10/gbonilla_tsne.html", "temp/knn_viewer/gbonilla2700_tsne.html", 10),
    ("temp/gbonilla/run_k100/gbonilla_k100_umap.html", "temp/knn_viewer/gbonilla2700_umap.html", 100),
    ("temp/gbonilla/run_k100/gbonilla_k100_tsne.html", "temp/knn_viewer/gbonilla2700_tsne.html", 100),
    ("temp/pbmc3k/run_html/pbmc3k_umap.html", "temp/knn_viewer/pbmc3k_umap.html", 10),
    ("temp/pbmc3k/run_html/pbmc3k_tsne.html", "temp/knn_viewer/pbmc3k_tsne.html", 10),
    ("temp/pbmc3k/run_html_k100/pbmc3k_k100_umap.html", "temp/knn_viewer/pbmc3k_umap.html", 100),
    ("temp/pbmc3k/run_html_k100/pbmc3k_k100_tsne.html", "temp/knn_viewer/pbmc3k_tsne.html", 100),
]
BIG = ("temp/gbonilla_10k/run_html_try/gbonilla10k_html_umap.html", "temp/knn_viewer/gbonilla10k_umap.html", 10)


def old_matrices_fn(path: str, n: int) -> np.ndarray:
    txt = open(path, encoding="utf-8").read()
    line = re.search(r"^distance = (\[\[\[.*\]\]\]);$", txt, re.M).group(1)    # the data line, not 'distance = undefined;'
    del txt
    flat = re.sub(r",+", ",", line.replace("[", ",").replace("]", ",")).strip(",")
    del line
    nums = np.fromstring(flat, dtype=np.float32, sep=",")
    del flat
    if nums.size != 2 * n * n:
        raise ValueError(f"{path}: {nums.size} numbers, expected {2 * n * n}")
    return nums.reshape(2, n, n)


def main() -> int:
    pairs = PAIRS + ([BIG] if "--include-10k" in sys.argv else [])
    missing = [p for old, new, _ in pairs for p in (old, new) if not os.path.exists(p)]
    if missing:
        print("ERROR: missing inputs:", *sorted(set(missing)), sep="\n  ", file=sys.stderr)
        return 2
    ok = True
    cache = {}
    for old, new, k in pairs:
        t0 = time.time()
        ids, emb, ref = T.read_page_fn(new)
        n = len(ids)
        masks = (T.neighbour_mask_fn(emb, k), T.neighbour_mask_fn(ref, k))
        mats = old_matrices_fn(old, n)
        res, sizes = [], []
        for panel in (0, 1):
            zeros = mats[panel] == 0
            res.append(int((zeros != masks[panel]).any(axis=1).sum()))
            sizes.append((int(zeros.sum(axis=1).min()), int(zeros.sum(axis=1).max())))
        tied = [int((m.sum(axis=1) != k).sum()) for m in masks]
        good = res == [0, 0]
        ok &= good
        print(f"[{'PASS' if good else 'FAIL'}] {os.path.basename(old):<30} k={k:<3} {n:>6} cells: sets differing: picture {res[0]}, "
              f"reference {res[1]} | set sizes {sizes[0]} / {sizes[1]} | cells with a tie-enlarged set: {tied[0]} / {tied[1]} ({time.time() - t0:.0f}s)")
    print("OLD PAGES AND THE VIEWER RULE AGREE ON EVERY CELL" if ok else "DIFFERENCES FOUND")
    return 0 if ok else 3


if __name__ == "__main__":
    sys.exit(main())
