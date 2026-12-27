"""Compare the three versions of the 80-cell demo (pbmc_small) at the DATA level.

Versions: 1 = OLD KnnSleepwalk pages (dense matrices), 2 = NEW plain viewer, 3 = NEW viewer with annotation picture.
For UMAP and t-SNE and k = 10 and 20 this checks, for every cell:
  * the dot POSITIONS in the old page (stored there rounded to 4 decimals) equal the new pages' coordinates rounded to 4;
  * versions 2 and 3 embed identical coordinates, reference matrix and cell ids;
  * the neighbour set of cell i in an old page (the zeros of row i of each embedded matrix, picture and reference panel)
    equals the set given by the viewer's rule (every cell at distance <= the k-th smallest, the cell itself counted;
    cells tied at the k-th distance are ALL included) applied to the new page's full-precision data (a Python MIRROR
    of viewer_core.js; the JavaScript is NOT executed). The old pages must have been built in KnnSleepwalk's EXACT mode
    (no --rann): the approximate RANN search picks arbitrarily among tied cells.
It also writes temp/pbmc_small/expected_neighbours.csv: for each cell, the neighbours the OLD page highlights (cell numbers
1-80 in the order of the data, and cell ids), to compare with what the new pages highlight.

Run with the reporting interpreter by absolute path (never activated), from the project root:
    PY=/path/to/reporting_env/bin/python3
    $PY -I tests/test_knn_hover_viewer_demo_pages.py
Exit codes: 0 all agree, 2 missing inputs, 3 disagreement.
"""
import json
import os
import re
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import test_knn_hover_viewer_page_data as T  # noqa: E402

PAGES = "temp/pbmc_small/pages"
OUT = "temp/pbmc_small/expected_neighbours.csv"
KS = (10, 20)
EMBS = ("umap", "tsne")


def old_page_fn(path: str):
    txt = open(path, encoding="utf-8").read()
    emb = json.loads(re.search(r"^embedding = (\[\[\[.*\]\]\]);$", txt, re.M).group(1))
    flat = re.search(r"^distance = (\[\[\[.*\]\]\]);$", txt, re.M).group(1)
    mats = np.array(json.loads(flat), dtype=np.float32)            # (2 panels, n, n): 0 = neighbour, 1000 = not
    emb = np.array(emb, dtype=float)                                # (panels, n, 2) or (1, n, 2)
    return emb[0], mats


def main() -> int:
    needed = [f"{PAGES}/1_OLD_knnsleepwalk_{e}_k{k}.html" for e in EMBS for k in KS]
    needed += [f"{PAGES}/2_NEW_viewer_{e}.html" for e in EMBS] + [f"{PAGES}/3_NEW_viewer_annotation_{e}.html" for e in EMBS]
    needed += [f"{PAGES}/4_NEW_viewer_ringtoggle_{e}.html" for e in EMBS] + [f"{PAGES}/4_NEW_viewer_annotation_ringtoggle_{e}.html" for e in EMBS]
    missing = [p for p in needed if not os.path.exists(p)]
    if missing:
        print("ERROR: missing inputs:", *missing, sep="\n  ", file=sys.stderr)
        return 2

    ok = True
    sheet = []
    for e in EMBS:
        ids2, emb2, ref2 = T.read_page_fn(f"{PAGES}/2_NEW_viewer_{e}.html")
        ids3, emb3, ref3 = T.read_page_fn(f"{PAGES}/3_NEW_viewer_annotation_{e}.html")
        same23 = ids2 == ids3 and np.array_equal(emb2, emb3) and np.array_equal(ref2, ref3)
        ok &= same23
        print(f"[{'PASS' if same23 else 'FAIL'}] {e}: versions 2 and 3 embed identical ids, coordinates and reference matrix")
        for label, f4 in (("4 (plain + ring switch)", f"{PAGES}/4_NEW_viewer_ringtoggle_{e}.html"),
                          ("4 (annotation + ring switch)", f"{PAGES}/4_NEW_viewer_annotation_ringtoggle_{e}.html")):
            ids4, emb4, ref4 = T.read_page_fn(f4)
            html4 = open(f4, encoding="utf-8").read()
            opts = json.loads(re.search(r'<script id="viewer-data" type="application/json">(.*?)</script>', html4, re.S).group(1)).get("options", {})
            same4 = ids4 == ids2 and np.array_equal(emb4, emb2) and np.array_equal(ref4, ref2) and opts.get("ring_toggle") is True
            ok &= same4
            print(f"[{'PASS' if same4 else 'FAIL'}] {e}: version {label} embeds the same ids, coordinates and reference matrix as version 2, switch enabled")
        n = len(ids2)
        for k in KS:
            masks = (T.neighbour_mask_fn(emb2, k), T.neighbour_mask_fn(ref2, k))
            emb_old, mats = old_page_fn(f"{PAGES}/1_OLD_knnsleepwalk_{e}_k{k}.html")
            pos_ok = bool(np.array_equal(np.round(emb2, 4), emb_old))
            ok &= pos_ok
            res, tied = [], []
            for panel in (0, 1):
                zeros = mats[panel] == 0
                res.append(int((zeros != masks[panel]).any(axis=1).sum()))
                tied.append(int((zeros.sum(axis=1) != k).sum()))          # cells whose set holds more than k cells (ties)
            good = pos_ok and res == [0, 0]
            ok &= good
            print(f"[{'PASS' if good else 'FAIL'}] {e} k={k}: dot positions old == new: {pos_ok}; cells with a different neighbour set: "
                  f"picture panel {res[0]}, reference panel {res[1]} (of {n}); cells whose set is larger than k because of ties: "
                  f"picture {tied[0]}, reference {tied[1]}")
            for i in range(n):
                for panel, space in ((0, "picture"), (1, "reference")):
                    nb = [int(j) for j in np.where(mats[panel][i] == 0)[0] if j != i]
                    sheet.append({"embedding": e, "k": k, "cell_number": i + 1, "cell_id": ids2[i], "space": space,
                                  "neighbour_numbers": ";".join(str(j + 1) for j in nb),
                                  "neighbour_ids": ";".join(ids2[j] for j in nb)})
    if not os.path.exists(OUT):
        pd.DataFrame(sheet).to_csv(OUT, index=False)
        print(f"wrote {OUT} ({len(sheet)} rows)")
    else:
        print(f"{OUT} exists; not overwritten")
    print("ALL AGREE" if ok else "DISAGREEMENT FOUND")
    return 0 if ok else 3


if __name__ == "__main__":
    sys.exit(main())
