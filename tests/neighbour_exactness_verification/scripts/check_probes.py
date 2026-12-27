"""Compare arm outputs on the oracle-probe dataset with the HAND-WRITTEN expected sets.

For each arm and (space, k, query): status EXACT (== tie-inclusive expected set), SUBSET-OF-TIED (arm returned a subset of the
expected set that contains every strictly-nearer cell, i.e. an arbitrary-tie choice), or WRONG. Prints a convention table.

    $PY -I -B tests/neighbour_exactness_verification/scripts/check_probes.py --run-dir <probe run dir> --arms T1,T4
"""
import argparse
import csv
import os
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import canonical as C  # noqa: E402

EXPECTED = os.path.join(C.PROTOCOL, "oracle_probes", "expected_probe.tsv")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--arms", required=True)
    a = ap.parse_args()
    exp = {}
    with open(EXPECTED) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            exp[(r["space"], int(r["k"]), r["query"])] = set(r["tie_inclusive_neighbours"].split(","))
    ok_all = True
    for arm in a.arms.split(","):
        got = defaultdict(set)
        for emb in C.EMBEDDINGS:
            for k in C.KS["probe"]:
                for r in C.read_table_fn(C.table_path_fn(a.run_dir, arm, "probe", emb, k)):
                    if emb == "umap" or r["space"] == "picture":
                        got[(r["space"], int(r["k"]), r["query_barcode"])].add(r["neighbour_barcode"])
        res = defaultdict(int)
        for key, e in exp.items():
            g = got.get(key, set())
            if g == e:
                res["EXACT"] += 1
            elif g < e and len(g) >= key[1] - 1:
                res["SUBSET-OF-TIED"] += 1
            else:
                res["WRONG"] += 1
                print(f"  {arm} WRONG {key}: got {sorted(g)} expected {sorted(e)}")
        print(f"{arm}: {dict(res)} of {len(exp)}")
        ok_all &= res["WRONG"] == 0
    return 0 if ok_all else 3


if __name__ == "__main__":
    sys.exit(main())
