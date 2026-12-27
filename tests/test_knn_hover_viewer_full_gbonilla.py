"""Full-scale check of the annotation hover viewer on ALL 43,269 Garcia-Bonilla cells.

Python MIRROR (not the JavaScript) of the neighbour rule of viewer_core.js (every cell at distance <= the k-th smallest among
all cells, the cell itself counted; tied cells all included) applied by brute force to the full-precision data decoded from each
built page, for EVERY cell, k = 10 and 100, both spaces. Compared with an independent implementation, the kd-tree search
RANN::nn2 in R (analysis/11_neighbour_check_gbonilla_full.R, temp/gbonilla_full/per_cell_rann.csv): the shared-neighbour count of
every cell must agree, any difference must be explained by an exact distance tie (RANN picks arbitrarily among tied cells).
Also writes the numbers the page's "Distortion by group" button should show (kept in picture, same-group shares) per annotation
column, group and k: temp/gbonilla_full/expected_group_summary.csv.

Run with the reporting interpreter by absolute path (never activated), from the project root (several minutes, a few GB RAM):
    PY=/path/to/reporting_env/bin/python3
    $PY -I tests/test_knn_hover_viewer_full_gbonilla.py
Exit codes: 0 all agree, 2 missing inputs, 3 disagreement.
"""
import os
import sys
import time

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import test_knn_hover_viewer_annotation_data as A  # noqa: E402  (group_table_fn, read_payload_fn)

PAGES = [("gbonilla_full_umap_annot", "umap"), ("gbonilla_full_tsne_annot", "tsne")]
KS = (10, 100)
RANN_CSV = "temp/gbonilla_full/per_cell_rann.csv"
OUT = "temp/gbonilla_full/expected_group_summary.csv"


def full_stats_fn(emb, ref, annotations, ks, chunk=100):
    n = emb.shape[0]
    cols = {a["name"]: np.asarray(a["codes"]) for a in annotations}
    st = {k: {"n_e": np.empty(n, np.int64), "n_r": np.empty(n, np.int64), "n_s": np.empty(n, np.int64),
              "same_e": {c: np.full(n, np.nan) for c in cols}, "same_r": {c: np.full(n, np.nan) for c in cols}} for k in ks}
    for start in range(0, n, chunk):
        rows = np.arange(start, min(start + chunk, n))
        d2e = ((emb[rows][:, None, :] - emb[None, :, :]) ** 2).sum(axis=2)
        d2r = ((ref[rows][:, None, :] - ref[None, :, :]) ** 2).sum(axis=2)
        for k in ks:
            me = d2e <= np.partition(d2e, k - 1, axis=1)[:, k - 1][:, None]
            mr = d2r <= np.partition(d2r, k - 1, axis=1)[:, k - 1][:, None]
            n_e, n_r = me.sum(axis=1) - 1, mr.sum(axis=1) - 1
            s = st[k]
            s["n_e"][rows], s["n_r"][rows], s["n_s"][rows] = n_e, n_r, (me & mr).sum(axis=1) - 1
            for c, codes in cols.items():
                same = codes[None, :] == codes[rows][:, None]
                lab = codes[rows] >= 0
                s["same_e"][c][rows] = np.where(lab & (n_e > 0), ((same & me).sum(axis=1) - 1) / np.maximum(n_e, 1), np.nan)
                s["same_r"][c][rows] = np.where(lab & (n_r > 0), ((same & mr).sum(axis=1) - 1) / np.maximum(n_r, 1), np.nan)
    return st


def main() -> int:
    missing = [p for p in [RANN_CSV, *[f"temp/knn_viewer/{n}.html" for n, _ in PAGES]] if not os.path.exists(p)]
    if missing:
        print("ERROR: missing inputs:", *missing, sep="\n  ", file=sys.stderr)
        return 2
    rann = pd.read_csv(RANN_CSV)
    ok = True
    rows_out = []
    for name, emb_name in PAGES:
        t0 = time.time()
        p, emb, ref = A.read_payload_fn(f"temp/knn_viewer/{name}.html")
        ids = p["ids"]
        n = int(p["n"])
        st = full_stats_fn(emb, ref, p["annotations"], KS)
        for k in KS:
            s = st[k]
            mine = pd.DataFrame({"cell": ids, "n_shared_js": s["n_s"], "tie_js": (s["n_e"] != k - 1) | (s["n_r"] != k - 1)})
            tab = rann[(rann["embedding"] == emb_name) & (rann["k"] == k)]
            merged = mine.merge(tab, on="cell", how="outer", validate="one_to_one", indicator=True)
            all_there = (merged["_merge"] == "both").all() and len(merged) == n
            diff = merged["n_shared_js"] != merged["n_shared"]
            unexplained = int((diff & ~merged["tie_js"] & ~merged["tie_picture"] & ~merged["tie_reference"]).sum())
            good = bool(all_there and unexplained == 0)
            ok &= good
            print(f"[{'PASS' if good else 'FAIL'}] {name:<26} k={k:<3} {n} cells: cells present in both {bool(all_there)}; "
                  f"n_shared differs for {int(diff.sum())} cells ({unexplained} unexplained by ties); "
                  f"cells with a tie-enlarged set in the viewer rule: {int(mine['tie_js'].sum())}; "
                  f"RANN tie flags: picture {int(tab['tie_picture'].sum())}, reference {int(tab['tie_reference'].sum())}")
            frac = np.where(s["n_r"] > 0, s["n_s"] / np.maximum(s["n_r"], 1), np.nan)
            for ann in p["annotations"]:
                gt = A.group_table_fn(ann, frac, s["same_e"][ann["name"]], s["same_r"][ann["name"]], k)
                gt.insert(0, "column", ann["name"])
                gt.insert(0, "embedding", emb_name)
                gt.insert(0, "page", name)
                rows_out.append(gt)
        print(f"      ({time.time() - t0:.0f}s)")
    result = pd.concat(rows_out, ignore_index=True)
    for c in ("kept", "same_picture", "same_reference"):
        result[c] = result[c].round(4)
    if not os.path.exists(OUT):
        result.to_csv(OUT, index=False)
        print(f"wrote {OUT} ({len(result)} rows)")
    else:
        print(f"{OUT} exists; not overwritten")
    ex = result[(result["page"] == "gbonilla_full_umap_annot") & (result["column"] == "main_cell_types") & (result["k"] == 10)]
    print("\nexpected 'Distortion by group' table: gbonilla_full_umap_annot, main_cell_types, k = 10")
    print(ex[["group", "cells", "kept", "same_picture", "same_reference"]].to_string(index=False))
    print("\nALL AGREE" if ok else "\nDISAGREEMENT FOUND")
    return 0 if ok else 3


if __name__ == "__main__":
    sys.exit(main())
