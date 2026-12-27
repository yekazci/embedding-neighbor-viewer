"""Check the DATA inside each built hover-viewer page against the validated overlap tables.

What this is: a Python MIRROR of the neighbour rule implemented in r_scripts/knn_hover_viewer/viewer_core.js
(Euclidean distance; the set of a cell = every cell whose distance is <= the k-th smallest distance among all
cells, the cell itself counted at distance 0 -- KnnSleepwalk's exact mode; cells tied at the k-th distance are all
included, so the set has exactly k cells unless there are ties). It decodes the float64 payload out of each built page, applies that rule to EVERY cell
for k = 10 and k = 100 in both spaces, and compares n_embedding / n_reference / n_shared / frac_reference_preserved
per cell with the staged overlap tables (themselves recomputed independently in pandas earlier).

What this is NOT: it does not execute the JavaScript. It shows that (1) the page's embedded data are the right
data and (2) the rule the JavaScript is meant to implement reproduces the validated tables cell by cell. Whether
the JavaScript itself does the same is checked by eye in a browser (and later by an automated node test).

Also writes the by-eye check sheet (temp/knn_viewer/check_sheet.csv): a few cells per page with the numbers the page
should display for k = 10 and k = 100.

Run with the reporting interpreter by absolute path (never activated), from the project root:
    PY=/path/to/reporting_env/bin/python3
    $PY -I tests/test_knn_hover_viewer_page_data.py
Exit codes: 0 all agree, 2 missing inputs, 3 disagreement.
"""
import base64
import json
import os
import re
import sys

import numpy as np
import pandas as pd

PAGES = [
    # page, embedding name in the overlap tables, {k: overlap table}
    ("temp/knn_viewer/gbonilla2700_umap.html", "umap", {10: "temp/gbonilla/run_k10/gbonilla_overlap.csv", 100: "temp/gbonilla/run_k100/gbonilla_k100_overlap.csv"}),
    ("temp/knn_viewer/gbonilla2700_tsne.html", "tsne", {10: "temp/gbonilla/run_k10/gbonilla_overlap.csv", 100: "temp/gbonilla/run_k100/gbonilla_k100_overlap.csv"}),
    ("temp/knn_viewer/gbonilla10k_umap.html", "umap", {10: "temp/gbonilla_10k/run_k10/gbonilla10k_overlap.csv", 100: "temp/gbonilla_10k/run_k100/gbonilla10k_k100_overlap.csv"}),
    ("temp/knn_viewer/gbonilla10k_tsne.html", "tsne", {10: "temp/gbonilla_10k/run_k10/gbonilla10k_overlap.csv", 100: "temp/gbonilla_10k/run_k100/gbonilla10k_k100_overlap.csv"}),
    ("temp/knn_viewer/pbmc3k_umap.html", "umap", {10: "temp/pbmc3k/run_nohtml/pbmc3k_overlap.csv", 100: "temp/pbmc3k/run_html_k100/pbmc3k_k100_overlap.csv"}),
    ("temp/knn_viewer/pbmc3k_tsne.html", "tsne", {10: "temp/pbmc3k/run_nohtml/pbmc3k_overlap.csv", 100: "temp/pbmc3k/run_html_k100/pbmc3k_k100_overlap.csv"}),
]
KS = (10, 100)
SLIDE7_CELL = "BRS02R3TGTCCTACCCCG"   # the cell shown on slide 7 (Garcia-Bonilla 2,700 cells, UMAP, k = 10: 4 of 9 shared)


def read_page_fn(path: str):
    html = open(path, encoding="utf-8").read()
    m = re.search(r'<script id="viewer-data" type="application/json">(.*?)</script>', html, re.S)
    if m is None:
        raise ValueError(f"{path}: no viewer-data block")
    p = json.loads(m.group(1))
    n, d = int(p["n"]), int(p["dRef"])
    dec = lambda b64, cols: np.frombuffer(base64.b64decode(b64), dtype="<f8").reshape(n, cols)
    return p["ids"], dec(p["emb_b64"], 2), dec(p["ref_b64"], d)


def neighbour_order_fn(coords: np.ndarray, k_max: int, chunk: int = 250) -> np.ndarray:
    """For every cell: the cell itself first, then its k_max-1 nearest OTHER cells (distance, then lower index)."""
    n = coords.shape[0]
    out = np.empty((n, k_max), dtype=np.int64)
    sq = (coords**2).sum(axis=1)
    for start in range(0, n, chunk):
        rows = np.arange(start, min(start + chunk, n))
        # exact squared distances, computed directly (not via the expanded form) to keep ties honest
        d2 = ((coords[rows][:, None, :] - coords[None, :, :]) ** 2).sum(axis=2)
        d2[np.arange(len(rows)), rows] = np.inf                      # the cell itself is placed first separately
        order = np.argsort(d2, axis=1, kind="stable")[:, : k_max - 1]  # stable: ties -> lower index first
        out[rows, 0] = rows
        out[rows, 1:] = order
    return out


def neighbour_mask_fn(coords: np.ndarray, k: int, chunk: int = 250) -> np.ndarray:
    """Boolean n x n: mask[i, j] is True when cell j is in the neighbour set of cell i (self included).

    Same rule as kNearest in viewer_core.js: distance <= the k-th smallest squared distance among ALL cells, the cell
    itself (distance 0) counted. Ties at the k-th distance are all included."""
    n = coords.shape[0]
    mask = np.empty((n, n), dtype=bool)
    for start in range(0, n, chunk):
        rows = np.arange(start, min(start + chunk, n))
        d2 = ((coords[rows][:, None, :] - coords[None, :, :]) ** 2).sum(axis=2)
        kth = np.partition(d2, k - 1, axis=1)[:, k - 1]
        mask[rows] = d2 <= kth[:, None]
    return mask


def per_cell_table_fn(ids, mask_e, mask_r) -> pd.DataFrame:
    n_e = mask_e.sum(axis=1) - 1
    n_r = mask_r.sum(axis=1) - 1
    n_s = (mask_e & mask_r).sum(axis=1) - 1
    return pd.DataFrame({"cell": ids, "n_embedding_js": n_e, "n_reference_js": n_r, "n_shared_js": n_s,
                         "frac_js": np.where(n_r > 0, n_s / np.maximum(n_r, 1), np.nan)})


def main() -> int:
    missing = [p for page, _, tabs in PAGES for p in [page, *tabs.values()] if not os.path.exists(p)]
    if missing:
        print("ERROR: missing inputs:", *sorted(set(missing)), sep="\n  ", file=sys.stderr)
        return 2

    ok = True
    sheet_rows = []
    for page, emb_name, tabs in PAGES:
        ids, emb, ref = read_page_fn(page)
        masks = {k: (neighbour_mask_fn(emb, k), neighbour_mask_fn(ref, k)) for k in KS}
        for k in KS:
            mine = per_cell_table_fn(ids, *masks[k])
            tab = pd.read_csv(tabs[k])
            tab = tab[tab["embedding"] == emb_name]
            merged = mine.merge(tab, on="cell", how="left", validate="one_to_one")   # join cardinality asserted
            if merged["n_shared"].isna().any() or len(merged) != len(ids):
                print(f"[FAIL] {os.path.basename(page)} k={k}: cells missing from the overlap table")
                ok = False
                continue
            bad_shared = int((merged["n_shared_js"] != merged["n_shared"]).sum())
            # the validated tables report n_embedding / n_reference = k - 1 unless distance ties inflate a set
            bad_counts = int(((merged["n_embedding"] != merged["n_embedding_js"]) | (merged["n_reference"] != merged["n_reference_js"])).sum())
            frac_diff = float((merged["frac_js"] - merged["frac_reference_preserved"]).abs().max())
            good = bad_shared == 0 and bad_counts == 0 and frac_diff < 1e-12
            ok &= good
            print(f"[{'PASS' if good else 'FAIL'}] {os.path.basename(page):<28} k={k:<3} {len(ids):>6} cells: "
                  f"n_shared mismatches {bad_shared}, set-size mismatches {bad_counts}, max |frac diff| {frac_diff:.1e}")
            if k == 10:
                tab10 = merged
        # by-eye check sheet: low / quartiles / median / high overlap at k = 10, plus the slide-7 cell where relevant
        m10 = tab10.sort_values(["frac_js", "cell"]).reset_index(drop=True)
        picks = {"lowest": 0, "25th pct": int(0.25 * (len(m10) - 1)), "median": int(0.50 * (len(m10) - 1)),
                 "75th pct": int(0.75 * (len(m10) - 1)), "highest": len(m10) - 1}
        pick_cells = {label: m10.loc[i, "cell"] for label, i in picks.items()}
        if SLIDE7_CELL in set(ids):
            pick_cells["slide 7 cell"] = SLIDE7_CELL
        full = {k: per_cell_table_fn(ids, *masks[k]).set_index("cell") for k in KS}
        for label, cell in pick_cells.items():
            sheet_rows.append({"page": os.path.basename(page), "which": label, "cell": cell,
                               "k10_shared": int(full[10].loc[cell, "n_shared_js"]), "k10_of": 9,
                               "k100_shared": int(full[100].loc[cell, "n_shared_js"]), "k100_of": 99})

    sheet = pd.DataFrame(sheet_rows)
    out = "temp/knn_viewer/check_sheet.csv"
    if not os.path.exists(out):
        sheet.to_csv(out, index=False)
        print(f"wrote {out} ({len(sheet)} rows)")
    else:
        print(f"{out} exists; not overwritten")
    print("ALL AGREE" if ok else "DISAGREEMENT FOUND")
    return 0 if ok else 3


if __name__ == "__main__":
    sys.exit(main())
