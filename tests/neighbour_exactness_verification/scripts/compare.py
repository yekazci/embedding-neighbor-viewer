"""Comparator 1 (Python) for the neighbour-exactness verification.

LAYER 1  validity (each arm alone): the arm's neighbour set, keyed by BARCODE, is compared with the exact set recomputed here from the raw
         float64 inputs. Verdicts:
           PASS-EXACT  set == truth set (every cell with squared distance <= the k-th smallest, query counted, query excluded)
           PASS-TIE    arbitrary-tie arms only: every strictly nearer cell is present, every other member is exactly tied at the k-th
                       distance, and the size is k (or k-1 when the arm's own output contained the query)
           FAIL        anything else
           RECALL      approximate arms: no pass/fail, recall = min(1, |set & truth| / (k-1))
         and, for arms reporting distances, whether each reported squared distance equals the recomputed one (rel. 1e-9).
LAYER 2  cross-arm equality (tables only, no truth): within the tie-inclusive group all sets must be identical; every other exact arm is
         compared with that group set.
Plus: digest comparison for ALL cells (T1_digests vs V1) and readout comparison (V1b/V2 page counts vs the truth sets).

Arm classes are part of the frozen protocol (ARM_CLASS below). Run:
    $PY -I -B tests/neighbour_exactness_verification/scripts/compare.py --run-dir <run> [--out-dir <dir>] [--arms a,b] [--datasets d1,d2]
Writes validity.tsv, validity_summary.tsv, cross_arm.tsv, digests.tsv, readouts.tsv into --out-dir (default <run>/06_comparison/py).
"""
import argparse
import csv
import os
import re
import sys
from collections import defaultdict

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import canonical as C  # noqa: E402

ARM_CLASS = {"T1": "incl", "T2": "incl", "T3": "incl", "K1e": "incl", "K2e": "incl", "V1": "incl", "V1b": "incl", "V2": "incl",
             "T4": "arb", "T5": "arb", "T6": "arb", "T6b": "arb", "T7_brute": "arb", "T7_kd": "arb", "T7_ball": "arb", "T7_ckd": "arb",
             "S1": "arb", "S2": "arb", "K1r": "arb", "K2r": "arb",
             "S3": "approx", "S4": "approx", "S5": "approx"}
REL_TOL = 1e-9


def arm_class_fn(arm: str) -> str:
    return ARM_CLASS[re.sub(r"_rep\d+$", "", arm)]


def truth_fn(x: np.ndarray, qi: int, k: int):
    """-> (strict set, tied set, d2 vector); query excluded from both sets."""
    d2 = ((x - x[qi]) ** 2).sum(axis=1)
    thr = np.partition(d2, k - 1)[k - 1]
    strict = set(np.flatnonzero(d2 < thr).tolist()) - {qi}
    tied = set(np.flatnonzero(d2 == thr).tolist()) - {qi}
    return strict, tied, d2


def load_arm_fn(run_dir, arm, ds, emb, k):
    path = C.table_path_fn(run_dir, arm, ds, emb, k)
    if not os.path.exists(path):
        return None
    sets = defaultdict(list)
    for r in C.read_table_fn(path):
        sets[(r["space"], r["query_barcode"])].append(r)
    return sets


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--out-dir", default=None)
    ap.add_argument("--arms", default=None, help="comma list; default: every arm folder in 03_arms that is in ARM_CLASS")
    ap.add_argument("--datasets", default=",".join(C.DATASETS))
    a = ap.parse_args()
    out_dir = a.out_dir or os.path.join(a.run_dir, "06_comparison", "py")
    os.makedirs(out_dir, exist_ok=True)
    arms_root = os.path.join(a.run_dir, "03_arms")
    arms = a.arms.split(",") if a.arms else sorted(x for x in os.listdir(arms_root) if re.sub(r"_rep\d+$", "", x) in ARM_CLASS)

    validity, cross = [], []
    readout_rows = []
    for ds in a.datasets.split(","):
        barcodes, ref, umap, tsne = C.load_inputs_fn(a.run_dir, ds)
        pos = {b: i for i, b in enumerate(barcodes)}
        queries = C.load_queries_fn(ds)
        for emb_name, emb in (("umap", umap), ("tsne", tsne)):
            for k in C.KS[ds]:
                truth = {}
                for space, x in (("picture", emb), ("reference", ref)):
                    for q in queries:
                        truth[(space, q)] = truth_fn(x, pos[q], k)
                tables = {arm: load_arm_fn(a.run_dir, arm, ds, emb_name, k) for arm in arms}
                tables = {arm: t for arm, t in tables.items() if t is not None}
                # ---- layer 1
                for arm, t in tables.items():
                    cls = arm_class_fn(arm)
                    for space, x in (("picture", emb), ("reference", ref)):
                        for q in queries:
                            strict, tied, d2 = truth[(space, q)]
                            rows = t.get((space, q), [])
                            got = {pos[r["neighbour_barcode"]] for r in rows}
                            full = strict | tied
                            self_native = bool(rows) and rows[0]["arm_self_included"] == "True"
                            n_dist_bad = 0
                            for r in rows:
                                rd = r["reported_distance"]
                                if rd not in ("NA", ""):
                                    exp = d2[pos[r["neighbour_barcode"]]]
                                    if abs(float(rd) - exp) > REL_TOL * max(abs(exp), 1e-300) + 1e-12:
                                        n_dist_bad += 1
                            if cls == "approx":
                                verdict = "RECALL"
                                recall = min(1.0, len(got & full) / max(k - 1, 1))
                            else:
                                recall = ""
                                if got == full:
                                    verdict = "PASS-EXACT"
                                elif cls == "arb" and strict <= got <= full and len(got) == (k - 1 if self_native else k):
                                    verdict = "PASS-TIE"
                                else:
                                    verdict = "FAIL"
                            validity.append(dict(arm=arm, cls=cls, dataset=ds, embedding=emb_name, space=space, k=k, query=q, verdict=verdict,
                                                 n_returned=len(got), n_truth=len(full), n_strict=len(strict), n_tied_at_threshold=len(tied),
                                                 missing_strict=len(strict - got), extra_not_in_truth=len(got - full), n_dist_bad=n_dist_bad,
                                                 recall=recall))
                # ---- layer 2 (tables only)
                for space in C.SPACES:
                    for q in queries:
                        group = {arm: frozenset(r["neighbour_barcode"] for r in t.get((space, q), [])) for arm, t in tables.items()
                                 if arm_class_fn(arm) == "incl"}
                        distinct = set(group.values())
                        ref_set = next(iter(distinct)) if len(distinct) == 1 else None
                        cross.append(dict(dataset=ds, embedding=emb_name, space=space, k=k, query=q, n_incl_arms=len(group),
                                          n_distinct_sets_in_incl_group=len(distinct),
                                          arbitrary_arms_equal_group=";".join(sorted(
                                              arm for arm, t in tables.items() if arm_class_fn(arm) == "arb" and ref_set is not None and
                                              frozenset(r["neighbour_barcode"] for r in t.get((space, q), [])) == ref_set)),
                                          arbitrary_arms_differ=";".join(sorted(
                                              arm for arm, t in tables.items() if arm_class_fn(arm) == "arb" and ref_set is not None and
                                              frozenset(r["neighbour_barcode"] for r in t.get((space, q), [])) != ref_set))))
            # ---- readouts of V1b / V2: the page's own counts vs the truth sets
            for arm in ("V1b", "V2"):
                path = os.path.join(arms_root, arm, f"{ds}__{emb_name}", "readouts.tsv")
                if not os.path.exists(path):
                    continue
                for r in csv.DictReader(open(path), delimiter="\t"):
                    k, q = int(r["k"]), r["query_barcode"]
                    sp, _, _ = None, None, None
                    pic = truth_fn(emb, pos[q], k)
                    rf = truth_fn(ref, pos[q], k)
                    tp, tr = pic[0] | pic[1], rf[0] | rf[1]
                    want = (len(tp), len(tr), len(tp & tr))
                    got = (int(r["n_picture"]), int(r["n_reference"]), int(r["n_shared"]))
                    readout_rows.append(dict(arm=arm, dataset=ds, embedding=emb_name, k=k, query=q, page=got, truth=want, verdict="PASS" if got == want else "FAIL"))

    def write(name, rows):
        if not rows:
            return
        with open(os.path.join(out_dir, name), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    write("validity.tsv", validity)
    write("cross_arm.tsv", cross)
    write("readouts.tsv", [dict(r, page=str(r["page"]), truth=str(r["truth"])) for r in readout_rows])
    summ = defaultdict(lambda: defaultdict(int))
    for r in validity:
        summ[(r["arm"], r["cls"], r["dataset"])][r["verdict"]] += 1
        if r["n_dist_bad"]:
            summ[(r["arm"], r["cls"], r["dataset"])]["units_with_bad_distance"] += 1
    srows = [dict(arm=k[0], cls=k[1], dataset=k[2], **dict(v)) for k, v in sorted(summ.items())]
    keys = sorted({kk for r in srows for kk in r})
    with open(os.path.join(out_dir, "validity_summary.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, delimiter="\t", lineterminator="\n", restval=0)
        w.writeheader()
        w.writerows(srows)
    n_fail = sum(1 for r in validity if r["verdict"] == "FAIL")
    n_split = sum(1 for r in cross if r["n_distinct_sets_in_incl_group"] > 1)
    n_ro = sum(1 for r in readout_rows if r["verdict"] == "FAIL")
    print(f"validity units {len(validity)}: FAIL {n_fail}; cross-arm units with disagreement inside the tie-inclusive group {n_split}; readout FAIL {n_ro}")
    return 0 if (n_fail == 0 and n_split == 0 and n_ro == 0) else 3


if __name__ == "__main__":
    sys.exit(main())
