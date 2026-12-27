"""Turn the raw outputs of OUR PAGE (arms V1, V1b, V2) into canonical arm tables (see canonical.py).

  --kind v1   raw TSV of arm_v1_node.js  (barcode k space neighbour_barcode squared_distance)        -> arm V1
  --kind v1b  raw TSV of the UI harness --emit-tsv (barcode k space neighbour_barcode n_picture n_reference n_shared) -> arm V1b
  --kind v2   TSV exported by the page's Export panel in a REAL browser, with '#' header lines and a final '#crc32' line -> arm V2

For v2 the CRC-32 of everything before the last line is recomputed (zlib.crc32); a missing/wrong CRC, an '#error' line, a query
without a header or a header count that does not match the listed rows is REFUSED (truncated pastes are detected).
v1b and v2 also write <03_arms>/<arm>/<dataset>__<embedding>/readouts.tsv (the page's own counts per query and k).

    $PY -I -B tests/neighbour_exactness_verification/scripts/ingest_viewer_exports.py --kind v2 --run-dir <run> \
        --dataset gbonilla10k --embedding umap --input <run>/05_viewer_exports/gbonilla10k__umap.tsv
"""
import argparse
import csv
import os
import sys
import zlib
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import canonical as C  # noqa: E402

ARM = {"v1": "V1", "v1b": "V1b", "v2": "V2"}


def parse_fn(kind: str, path: str):
    """-> (rows as dicts barcode,k,space,neighbour,d2|None; readouts {(barcode,k): (n_pic,n_ref,n_shared)})"""
    rows, readouts = [], {}
    if kind == "v2":
        text = open(path, encoding="utf-8").read()
        lines = text.split("\n")
        if lines[-1] == "":
            lines = lines[:-1]
        if not lines or not lines[-1].startswith("#crc32\t"):
            raise ValueError("no final #crc32 line (truncated export?)")
        body = "\n".join(lines[:-1]) + "\n"
        want = lines[-1].split("\t")[1].strip()
        got = format(zlib.crc32(body.encode("utf-8")) & 0xFFFFFFFF, "08x")
        if want != got:
            raise ValueError(f"CRC mismatch: file says {want}, recomputed {got}")
        queries = {}
        for ln in lines[:-1]:
            f = ln.split("\t")
            if ln.startswith("#error"):
                raise ValueError("export contains an error line: " + ln)
            if ln.startswith("#query"):
                kv = dict(x.split("=") for x in f[3:])
                queries[(f[1], int(f[2]))] = [int(kv["n_embedding"]), int(kv["n_reference"]), int(kv["n_shared"])]
                readouts[(f[1], int(f[2]))] = tuple(queries[(f[1], int(f[2]))])
            elif ln.startswith("#") or ln.startswith("barcode\t"):
                continue
            else:
                rows.append(dict(barcode=f[0], k=int(f[1]), space=f[2], neighbour=f[3], d2=float(f[4])))
        count = defaultdict(lambda: [0, 0])
        for r in rows:
            count[(r["barcode"], r["k"])][0 if r["space"] == "picture" else 1] += 1
        for key, (ne, nr, _) in queries.items():
            if count[key] != [ne, nr]:
                raise ValueError(f"query {key}: header says {ne}/{nr} neighbours, rows list {count[key]}")
        for key in count:
            if key not in queries:
                raise ValueError(f"rows for {key} without a #query header")
    else:
        with open(path, newline="") as fh:
            rd = csv.DictReader(fh, delimiter="\t")
            for r in rd:
                if kind == "v1":
                    rows.append(dict(barcode=r["barcode"], k=int(r["k"]), space=r["space"], neighbour=r["neighbour_barcode"], d2=float(r["squared_distance"])))
                else:
                    rows.append(dict(barcode=r["barcode"], k=int(r["k"]), space=r["space"], neighbour=r["neighbour_barcode"], d2=None))
                    readouts[(r["barcode"], int(r["k"]))] = (int(r["n_picture"]), int(r["n_reference"]), int(r["n_shared"]))
    return rows, readouts


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--kind", required=True, choices=list(ARM))
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--embedding", required=True, choices=C.EMBEDDINGS)
    ap.add_argument("--input", required=True)
    ap.add_argument("--arm-name", default=None)
    a = ap.parse_args()
    arm = a.arm_name or ARM[a.kind]
    run_id = os.path.basename(os.path.normpath(a.run_dir))
    try:
        rows, readouts = parse_fn(a.kind, a.input)
    except ValueError as e:
        print(f"REFUSED {a.input}: {e}", file=sys.stderr)
        return 3
    queries = set(C.load_queries_fn(a.dataset))
    unknown = {r["barcode"] for r in rows} - queries
    if unknown:
        print(f"REFUSED: barcodes that are not frozen query cells: {sorted(unknown)[:3]}", file=sys.stderr)
        return 3
    by = defaultdict(list)
    for r in rows:
        by[(r["k"], r["space"], r["barcode"])].append(r)
    ks_found = sorted({k for k, _, _ in by})
    expected_ks = set(C.KS[a.dataset])
    if not set(ks_found) <= expected_ks:
        print(f"REFUSED: k values {ks_found} outside the frozen set {sorted(expected_ks)}", file=sys.stderr)
        return 3
    for k in ks_found:
        out = []
        for space in C.SPACES:
            for q in sorted(queries):
                lst = by.get((k, space, q), [])
                lst.sort(key=lambda r: ((r["d2"] if r["d2"] is not None else 0.0), r["neighbour"]))
                for rk, r in enumerate(lst, 1):
                    out.append(dict(run_id=run_id, dataset=a.dataset, embedding=a.embedding, space=space, k=k, query_barcode=q, arm=arm,
                                    neighbour_barcode=r["neighbour"], rank=rk, reported_distance=r["d2"] if r["d2"] is not None else "NA",
                                    arm_self_included=True, source_file=a.input))
        C.write_table_fn(C.table_path_fn(a.run_dir, arm, a.dataset, a.embedding, k), out)
    if readouts:
        path = os.path.join(a.run_dir, "03_arms", arm, f"{a.dataset}__{a.embedding}", "readouts.tsv")
        with open(path, "w") as fh:
            fh.write("query_barcode\tk\tn_picture\tn_reference\tn_shared\n")
            for (b, k), (x, y, z) in sorted(readouts.items()):
                fh.write(f"{b}\t{k}\t{x}\t{y}\t{z}\n")
    print(f"{arm} {a.dataset} {a.embedding}: ks {ks_found}, {len(rows)} neighbour rows, {len({(r['barcode'], r['k']) for r in rows})} (query,k) pairs")
    return 0


if __name__ == "__main__":
    sys.exit(main())
