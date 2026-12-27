"""Negative controls for the neighbour-exactness verification: deliberately damaged tables / pages that MUST be detected.

Part A (tables): a correct exact table is built here for each dataset (own brute force), damaged in one specific way, written as arm "T1" of a
scratch run, and judged by compare.py. A control is DETECTED when compare.py reports at least one FAIL unit (exit code 3).
Part B (viewer harness, with --page): copies of a built page with a deliberately broken piece of the page's script; the UI harness must
report failed checks. Part C: the ingest tool must REFUSE a corrupted / truncated export (needs --sample-export).

    $PY -I -B tests/neighbour_exactness_verification/scripts/negative_controls.py --inputs-run <run with 02_inputs> --work-dir <scratch dir> \
        [--page <built page.html> --node <node> --sample-export <export.tsv>] --out <negative_controls.tsv>
"""
import argparse
import csv
import os
import shutil
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import canonical as C  # noqa: E402

DATASETS = ("pbmc_small", "pbmc3k", "gbonilla2700")


def exact_sets_fn(x, qi, k, tie="inclusive"):
    d2 = ((x - x[qi]) ** 2).sum(axis=1)
    thr = np.partition(d2, k - 1)[k - 1]
    if tie == "inclusive":
        idx = [j for j in np.flatnonzero(d2 <= thr) if j != qi]
    else:                                               # exactly k-1 others, ties broken by the LOWER index (the wrong rule for this project)
        order = sorted((j for j in range(len(d2)) if j != qi), key=lambda j: (d2[j], j))
        idx = order[:k - 1]
    return sorted(idx, key=lambda j: (d2[j], j)), d2


def build_fn(inputs, ds, emb_name, k, q_list, mod):
    barcodes, ref, umap, tsne = inputs
    emb = umap if emb_name == "umap" else tsne
    pos = {b: i for i, b in enumerate(barcodes)}
    rows = []
    for space, x0 in (("picture", emb), ("reference", ref)):
        for q in q_list:
            qi = pos[q]
            x = mod.get("x", lambda s, a: a)(space, x0)
            idx, _ = exact_sets_fn(x, qi, k, mod.get("tie", "inclusive"))
            d2 = ((x0 - x0[qi]) ** 2).sum(axis=1)
            names = [barcodes[j] for j in idx]
            names = mod.get("names", lambda s, nm, qq, bc, p: nm)(space, names, q, barcodes, pos)
            for rk, b in enumerate(names, 1):
                rows.append(dict(run_id="neg", dataset=ds, embedding=emb_name, space=space, k=k, query_barcode=q, arm="T1", neighbour_barcode=b,
                                 rank=rk, reported_distance=float(d2[pos[b]]) if b in pos else "NA", arm_self_included=True, source_file="negctl"))
    return rows


def far_cell_fn(barcodes, pos, near):
    for b in reversed(barcodes):
        if b not in near:
            return b


CONTROLS = {
    "swap_one_neighbour": dict(names=lambda s, nm, q, bc, p: nm[:-1] + [far_cell_fn(bc, p, set(nm) | {q})]),
    "k_off_by_one_fewer": dict(names=lambda s, nm, q, bc, p: nm[:-1]),
    "self_missing_one_extra": dict(names=lambda s, nm, q, bc, p: nm + [far_cell_fn(bc, p, set(nm) | {q})]),
    "row_order_shifted": dict(names=lambda s, nm, q, bc, p: [bc[(p[b] + 1) % len(bc)] for b in nm]),
    "wrong_space_swapped": "SWAP",
    "9_pcs_instead_of_10": dict(x=lambda s, a: a[:, :9] if s == "reference" else a),
    "5_pcs_instead_of_10": dict(x=lambda s, a: a[:, :5] if s == "reference" else a),
    "coordinates_rounded_4dp": dict(x=lambda s, a: np.round(a, 4) if s == "picture" else a),
    "lower_index_tie_break": dict(tie="lower"),
}


def judge_fn(work, name, ds, tables_by_k, inputs_run):
    run = os.path.join(work, name, ds)
    shutil.rmtree(run, ignore_errors=True)
    os.makedirs(os.path.join(run, "02_inputs"))
    os.symlink(os.path.abspath(os.path.join(inputs_run, "02_inputs", ds)), os.path.join(run, "02_inputs", ds))
    for (emb_name, k), rows in tables_by_k.items():
        C.write_table_fn(C.table_path_fn(run, "T1", ds, emb_name, k), rows)
    p = subprocess.run([sys.executable, "-I", "-B", os.path.join(HERE, "compare.py"), "--run-dir", run, "--datasets", ds, "--arms", "T1"],
                       capture_output=True, text=True)
    n_fail = 0
    path = os.path.join(run, "06_comparison", "py", "validity.tsv")
    if os.path.exists(path):
        n_fail = sum(1 for r in csv.DictReader(open(path), delimiter="\t") if r["verdict"] == "FAIL")
    return n_fail, p.stdout.strip()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--inputs-run", required=True)
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--page", default=None)
    ap.add_argument("--node", default=None)
    ap.add_argument("--sample-export", default=None)
    a = ap.parse_args()
    results = []
    for name, mod in CONTROLS.items():
        tot_fail, detail = 0, []
        for ds in DATASETS:
            inputs = C.load_inputs_fn(a.inputs_run, ds)
            qs = C.load_queries_fn(ds)
            tables = {}
            for emb_name in C.EMBEDDINGS:
                for k in C.KS[ds]:
                    if mod == "SWAP":
                        pic = build_fn(inputs, ds, emb_name, k, qs, {})
                        for r in pic:
                            r["space"] = "reference" if r["space"] == "picture" else "picture"
                        rows = pic
                    else:
                        rows = build_fn(inputs, ds, emb_name, k, qs, mod)
                    tables[(emb_name, k)] = rows
            nf, out = judge_fn(a.work_dir, name, ds, tables, a.inputs_run)
            tot_fail += nf
            detail.append(f"{ds}:{nf}")
        results.append(dict(part="A", control=name, detected="yes" if tot_fail > 0 else "NO", fail_units=tot_fail, detail=";".join(detail)))
    # Part B: broken page scripts must make the harness fail
    if a.page and a.node:
        html = open(a.page, encoding="utf-8").read()
        breaks = {
            "page_marks_wrong_bit_for_picture_neighbours": ("marks[curEmbSet[t]] |= 1;", "marks[curEmbSet[t]] |= 2;"),
            "page_skips_first_reference_neighbour": ("for (t = 1; t < curRefSet.length; t++) { marks[curRefSet[t]] |= 2; }",
                                                    "for (t = 2; t < curRefSet.length; t++) { marks[curRefSet[t]] |= 2; }"),
        }
        for name, (old, new) in breaks.items():
            if html.count(old) != 1:
                results.append(dict(part="B", control=name, detected="NOT-RUN", fail_units="", detail=f"marker occurs {html.count(old)} times"))
                continue
            path = os.path.join(a.work_dir, f"broken_{name}.html")
            open(path, "w", encoding="utf-8").write(html.replace(old, new))
            p = subprocess.run([a.node, os.path.join(os.path.dirname(HERE), "..", "js_ui_harness", "run_viewer_ui_harness.js"), path,
                                "--cells", "5", "--k", "10", "--brute"], capture_output=True, text=True)
            line = [ln for ln in p.stdout.splitlines() if ln.startswith("checks:")]
            nfail = int(line[0].split(",")[1].split()[0]) if line else -1
            results.append(dict(part="B", control=name, detected="yes" if nfail > 0 else "NO", fail_units=nfail, detail=line[0] if line else p.stderr[:120]))
    # Part C: corrupted / truncated exports must be refused
    if a.sample_export:
        txt = open(a.sample_export, encoding="utf-8").read()
        cases = {"export_truncated": "\n".join(txt.split("\n")[:-6]) + "\n", "export_one_digit_changed": txt.replace("0.6674088", "0.6674089", 1),
                 "export_crc_removed": "\n".join(txt.rstrip("\n").split("\n")[:-1]) + "\n"}
        scratch = os.path.join(a.work_dir, "ingest_ctl")
        os.makedirs(os.path.join(scratch, "02_inputs"), exist_ok=True)
        for name, body in cases.items():
            f = os.path.join(a.work_dir, f"{name}.tsv")
            open(f, "w", encoding="utf-8").write(body)
            p = subprocess.run([sys.executable, "-I", "-B", os.path.join(HERE, "ingest_viewer_exports.py"), "--kind", "v2", "--run-dir", scratch,
                                "--dataset", "pbmc_small", "--embedding", "umap", "--input", f, "--arm-name", "V2_" + name], capture_output=True, text=True)
            results.append(dict(part="C", control=name, detected="yes" if p.returncode == 3 else "NO", fail_units=p.returncode, detail=p.stderr.strip()[:100]))
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["part", "control", "detected", "fail_units", "detail"], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(results)
    for r in results:
        print(f"[{r['part']}] {r['control']:<48} detected: {r['detected']:<8} ({r['detail']})")
    return 0 if all(r["detected"] == "yes" for r in results) else 3


if __name__ == "__main__":
    sys.exit(main())
