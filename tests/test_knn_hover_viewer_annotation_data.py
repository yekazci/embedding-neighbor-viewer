"""Check the ANNOTATION data and the per-group numbers of the annotation version of the hover viewer.

Python MIRROR (not the JavaScript): for each staged annotation page (temp/knn_viewer/*_annot.html) it decodes the
payload, applies the neighbour rule of viewer_core.js (every cell at distance <= the k-th smallest,
the cell itself counted; tied cells are all included) to every cell for k = 10 and 100, and computes what the page's "Distortion by group" button should show:
  * kept       = mean over a group's cells of  n_shared / n_reference  (share of the real, reference-space neighbours
                 that are also neighbours in the picture);
  * same group = mean over a group's LABELLED cells of the share of the cell's neighbours that carry its own label,
                 in the picture and in the reference space (NaN cells ignored, as aggregateByLabel in viewer_core.js).
For the Garcia-Bonilla pages the 'kept' numbers and group sizes are compared with the validated grouped tables
(temp/gbonilla*/overlap_by_group.csv, recomputed independently in pandas earlier) for main_cell_types, treatment and
sample, for every group. All expected numbers are written to temp/knn_viewer/expected_group_summary.csv, the sheet to
compare with the page by eye.

Run with the reporting interpreter by absolute path (never activated), from the project root:
    PY=/path/to/reporting_env/bin/python3
    $PY -I tests/test_knn_hover_viewer_annotation_data.py
Exit codes: 0 all agree, 2 missing inputs, 3 disagreement.
"""
import base64
import json
import os
import re
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import test_knn_hover_viewer_page_data as T  # noqa: E402  (neighbour_order_fn, same rule as viewer_core.js)

PAGES = [
    ("gbonilla2700_umap_annot", "umap", "temp/gbonilla/overlap_by_group.csv"),
    ("gbonilla2700_tsne_annot", "tsne", "temp/gbonilla/overlap_by_group.csv"),
    ("gbonilla10k_umap_annot", "umap", "temp/gbonilla_10k/overlap_by_group.csv"),
    ("gbonilla10k_tsne_annot", "tsne", "temp/gbonilla_10k/overlap_by_group.csv"),
    ("pbmc3k_umap_annot", "umap", None),
    ("pbmc3k_tsne_annot", "tsne", None),
]
COMPARE_COLUMNS = ["main_cell_types", "treatment", "sample"]
KS = (10, 100)
OUT = "temp/knn_viewer/expected_group_summary.csv"


def read_payload_fn(path: str):
    html = open(path, encoding="utf-8").read()
    m = re.search(r'<script id="viewer-data" type="application/json">(.*?)</script>', html, re.S)
    p = json.loads(m.group(1))
    n, d = int(p["n"]), int(p["dRef"])
    dec = lambda b64, cols: np.frombuffer(base64.b64decode(b64), dtype="<f8").reshape(n, cols)
    return p, dec(p["emb_b64"], 2), dec(p["ref_b64"], d)


def group_table_fn(ann: dict, frac, same_e, same_r, k: int) -> pd.DataFrame:
    levels, codes = ann["levels"], np.asarray(ann["codes"])
    df = pd.DataFrame({"code": codes, "frac": frac, "same_e": same_e, "same_r": same_r})
    rows = [{"group": "All cells", "cells": len(df), "kept": df["frac"].mean(),
             "same_picture": df["same_e"].mean(), "same_reference": df["same_r"].mean()}]   # mean() skips NaN like the page
    for code, g in df.groupby("code"):
        name = "(unlabelled)" if code < 0 else levels[int(code)]
        rows.append({"group": name, "cells": len(g), "kept": g["frac"].mean(),
                     "same_picture": g["same_e"].mean(), "same_reference": g["same_r"].mean()})
    out = pd.DataFrame(rows)
    out.insert(0, "k", k)
    return out


def main() -> int:
    missing = [p for name, _, tab in PAGES for p in [f"temp/knn_viewer/{name}.html", tab] if p and not os.path.exists(p)]
    if missing:
        print("ERROR: missing inputs:", *sorted(set(missing)), sep="\n  ", file=sys.stderr)
        return 2

    ok = True
    all_rows = []
    for name, emb_name, tab_path in PAGES:
        p, emb, ref = read_payload_fn(f"temp/knn_viewer/{name}.html")
        n = int(p["n"])
        ref_tab = pd.read_csv(tab_path) if tab_path else None
        for k in KS:
            me, mr = T.neighbour_mask_fn(emb, k), T.neighbour_mask_fn(ref, k)     # boolean n x n, self included
            n_e, n_r = me.sum(axis=1) - 1, mr.sum(axis=1) - 1
            frac = np.where(n_r > 0, ((me & mr).sum(axis=1) - 1) / np.maximum(n_r, 1), np.nan)
            for ann in p["annotations"]:
                codes = np.asarray(ann["codes"])
                labelled = codes >= 0
                same = codes[None, :] == codes[:, None]                            # same label (a cell counts for itself)
                same_e = np.where(labelled & (n_e > 0), ((same & me).sum(axis=1) - 1) / np.maximum(n_e, 1), np.nan)
                same_r = np.where(labelled & (n_r > 0), ((same & mr).sum(axis=1) - 1) / np.maximum(n_r, 1), np.nan)
                gt = group_table_fn(ann, frac, same_e, same_r, k)
                gt.insert(0, "column", ann["name"])
                gt.insert(0, "embedding", emb_name)
                gt.insert(0, "page", name)
                all_rows.append(gt)
                if ref_tab is not None and ann["name"] in COMPARE_COLUMNS:
                    sub = ref_tab[(ref_tab["embedding"] == emb_name) & (ref_tab["k"] == k) & (ref_tab["grouping"] == ann["name"])]
                    mine = gt[gt["group"] != "All cells"].rename(columns={"group": "group"})
                    merged = mine.merge(sub, on="group", how="outer", validate="one_to_one", indicator=True)
                    both = (merged["_merge"] == "both").all()
                    d_n = int((merged["cells"] != merged["n_cells"]).sum()) if both else -1
                    d_f = float((merged["kept"] - merged["mean_frac_preserved"]).abs().max()) if both else float("inf")
                    all_row = ref_tab[(ref_tab["embedding"] == emb_name) & (ref_tab["k"] == k) & (ref_tab["grouping"] == "all_cells")]
                    d_all = abs(float(gt.loc[gt["group"] == "All cells", "kept"].iloc[0]) - float(all_row["mean_frac_preserved"].iloc[0]))
                    good = both and d_n == 0 and d_f < 1e-12 and d_all < 1e-12
                    ok &= bool(good)
                    print(f"[{'PASS' if good else 'FAIL'}] {name:<26} {ann['name']:<16} k={k:<3} {len(mine):>2} groups: "
                          f"group-size mismatches {d_n}, max |kept diff| {d_f:.1e}, all-cells diff {d_all:.1e}")

    result = pd.concat(all_rows, ignore_index=True)
    for c in ("kept", "same_picture", "same_reference"):
        result[c] = result[c].round(4)
    if not os.path.exists(OUT):
        result.to_csv(OUT, index=False)
        print(f"wrote {OUT} ({len(result)} rows)")
    else:
        print(f"{OUT} exists; not overwritten")

    ex = result[(result["page"] == "gbonilla2700_umap_annot") & (result["column"] == "main_cell_types") & (result["k"] == 10)]
    print("\nexpected 'Distortion by group' table: gbonilla2700_umap_annot, main_cell_types, k = 10")
    print(ex[["group", "cells", "kept", "same_picture", "same_reference"]].to_string(index=False))
    print("\nALL AGREE" if ok else "\nDISAGREEMENT FOUND")
    return 0 if ok else 3


if __name__ == "__main__":
    sys.exit(main())
