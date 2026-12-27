"""Arm K2: the neighbour sets stored in the ORIGINAL KnnSleepwalk HTML pages (zeros of the query row of the embedded N x N matrices).

An old page carries NO cell ids: only coordinates (rounded to 4 decimals) and two dense matrices (panel 0 = picture, panel 1 = reference;
0 = neighbour, 1000 = not). Positions are therefore mapped to barcodes through the run's cell order, AFTER checking that the page's
embedded coordinates equal the frozen raw coordinates rounded to 4 decimals for every cell (a refusal otherwise).
Arm names: K2e (page built in exact mode) and K2r (page built with --rann: RANN, arbitrary choice at ties).
The 1 GB 10,008-cell page needs ~15 GB RAM and a few minutes: only with --include-10k (approval-gated in the plan).

    $PY -I -B tests/neighbour_exactness_verification/scripts/arm_k2_oldpages.py --run-dir <run> [--datasets a,b] [--include-10k]
"""
import argparse
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import canonical as C  # noqa: E402

PAGES = [  # (dataset, embedding, k, arm, path)
    ("gbonilla2700", "umap", 10, "K2r", "temp/gbonilla/run_k10/gbonilla_umap.html"),
    ("gbonilla2700", "tsne", 10, "K2r", "temp/gbonilla/run_k10/gbonilla_tsne.html"),
    ("gbonilla2700", "umap", 100, "K2r", "temp/gbonilla/run_k100/gbonilla_k100_umap.html"),
    ("gbonilla2700", "tsne", 100, "K2r", "temp/gbonilla/run_k100/gbonilla_k100_tsne.html"),
    ("pbmc3k", "umap", 10, "K2r", "temp/pbmc3k/run_html/pbmc3k_umap.html"),
    ("pbmc3k", "tsne", 10, "K2r", "temp/pbmc3k/run_html/pbmc3k_tsne.html"),
    ("pbmc3k", "umap", 100, "K2r", "temp/pbmc3k/run_html_k100/pbmc3k_k100_umap.html"),
    ("pbmc3k", "tsne", 100, "K2r", "temp/pbmc3k/run_html_k100/pbmc3k_k100_tsne.html"),
    ("pbmc_small", "umap", 10, "K2e", "temp/pbmc_small/old_exact_k10/ps_umap.html"),
    ("pbmc_small", "tsne", 10, "K2e", "temp/pbmc_small/old_exact_k10/ps_tsne.html"),
    ("pbmc_small", "umap", 20, "K2e", "temp/pbmc_small/old_exact_k20/ps_umap.html"),
    ("pbmc_small", "tsne", 20, "K2e", "temp/pbmc_small/old_exact_k20/ps_tsne.html"),
    ("pbmc_small", "umap", 10, "K2r", "temp/pbmc_small/old_k10/ps_umap.html"),
    ("pbmc_small", "tsne", 10, "K2r", "temp/pbmc_small/old_k10/ps_tsne.html"),
    ("pbmc_small", "umap", 20, "K2r", "temp/pbmc_small/old_k20/ps_umap.html"),
    ("pbmc_small", "tsne", 20, "K2r", "temp/pbmc_small/old_k20/ps_tsne.html"),
]
BIG = [("gbonilla10k", "umap", 10, "K2r", "temp/gbonilla_10k/run_html_try/gbonilla10k_html_umap.html")]


def parse_numbers_fn(line: str) -> np.ndarray:
    flat = re.sub(r",+", ",", line.replace("[", ",").replace("]", ",")).strip(",")
    return np.fromstring(flat, dtype=np.float64, sep=",")


def read_page_fn(path: str, n: int):
    """-> (embedding n x 2 (panel 0), matrices 2 x n x n float32)"""
    emb = mats = None
    with open(path, encoding="utf-8") as fh:
        for ln in fh:
            if ln.startswith("embedding = [[["):
                emb = parse_numbers_fn(ln[len("embedding = "):].rstrip().rstrip(";"))
                if emb.size != 2 * 2 * n:
                    raise ValueError(f"{path}: {emb.size} embedding numbers, expected {4 * n}")
                emb = emb.reshape(2, n, 2)[0]
            elif ln.startswith("distance = [[["):
                nums = parse_numbers_fn(ln[len("distance = "):].rstrip().rstrip(";")).astype(np.float32)
                if nums.size != 2 * n * n:
                    raise ValueError(f"{path}: {nums.size} matrix numbers, expected {2 * n * n}")
                mats = nums.reshape(2, n, n)
    if emb is None or mats is None:
        raise ValueError(f"{path}: embedding/distance lines not found")
    return emb, mats


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--datasets", default=",".join(d for d in C.DATASETS))
    ap.add_argument("--include-10k", action="store_true")
    a = ap.parse_args()
    run_id = os.path.basename(os.path.normpath(a.run_dir))
    wanted = set(a.datasets.split(","))
    for ds, emb_name, k, arm, path in PAGES + (BIG if a.include_10k else []):
        if ds not in wanted:
            continue
        barcodes, ref, umap, tsne = C.load_inputs_fn(a.run_dir, ds)
        n = len(barcodes)
        pos = {b: i for i, b in enumerate(barcodes)}
        page_emb, mats = read_page_fn(path, n)
        frozen = umap if emb_name == "umap" else tsne
        err = float(np.abs(page_emb - np.round(frozen, 4)).max())
        if err > 1.01e-4:
            print(f"REFUSED {path}: page coordinates differ from the frozen coordinates (max abs diff {err:.3g})", file=sys.stderr)
            return 3
        rows = []
        for space, panel in (("picture", 0), ("reference", 1)):
            for q in C.load_queries_fn(ds):
                zeros = np.flatnonzero(mats[panel][pos[q]] == 0)
                for rk, j in enumerate(sorted(j for j in zeros if j != pos[q]), 1):
                    rows.append(dict(run_id=run_id, dataset=ds, embedding=emb_name, space=space, k=k, query_barcode=q, arm=arm,
                                     neighbour_barcode=barcodes[j], rank=rk, reported_distance="NA", arm_self_included=True, source_file=path))
        C.write_table_fn(C.table_path_fn(a.run_dir, arm, ds, emb_name, k), rows)
        print(f"{arm} {ds} {emb_name} k={k}: {len(rows)} rows (page coordinates match the frozen ones to {err:.2g})")
        del mats
    return 0


if __name__ == "__main__":
    sys.exit(main())
