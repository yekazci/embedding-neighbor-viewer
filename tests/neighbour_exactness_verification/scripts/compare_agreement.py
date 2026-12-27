"""Require that the two comparators (compare.py -> validity.tsv, compare.R -> verdicts_r.tsv) agree on EVERY unit: same keys, same verdict,
same recall (to 1e-12). Exit 0 agree, 3 disagree.

    $PY -I -B tests/neighbour_exactness_verification/scripts/compare_agreement.py --py <.../py/validity.tsv> --r <.../r/verdicts_r.tsv> [--out <tsv>]
"""
import argparse
import csv
import sys


def load_fn(path, key_cols, recall_col="recall"):
    out = {}
    for r in csv.DictReader(open(path), delimiter="\t"):
        key = tuple(r[c] for c in key_cols)
        if key in out:
            raise ValueError(f"duplicate key {key} in {path}")
        rec = r.get(recall_col, "")
        out[key] = (r["verdict"], None if rec in ("", "NA") else float(rec))
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--py", required=True)
    ap.add_argument("--r", required=True)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    kp = ("arm", "dataset", "embedding", "space", "k", "query")
    py = load_fn(a.py, kp)
    r = load_fn(a.r, ("arm", "dataset", "embedding", "space", "k", "query"))
    only_py, only_r = set(py) - set(r), set(r) - set(py)
    diff = [(k, py[k], r[k]) for k in set(py) & set(r)
            if py[k][0] != r[k][0] or (py[k][1] is None) != (r[k][1] is None) or (py[k][1] is not None and abs(py[k][1] - r[k][1]) > 1e-12)]
    print(f"python units {len(py)}, R units {len(r)}; only in python {len(only_py)}, only in R {len(only_r)}, differing verdict/recall {len(diff)}")
    for k, p, q in diff[:10]:
        print("  DIFF", k, "python", p, "R", q)
    if a.out:
        with open(a.out, "w") as fh:
            fh.write(f"units_python\t{len(py)}\nunits_r\t{len(r)}\nonly_python\t{len(only_py)}\nonly_r\t{len(only_r)}\ndiffering\t{len(diff)}\n")
    return 0 if not (only_py or only_r or diff) else 3


if __name__ == "__main__":
    sys.exit(main())
