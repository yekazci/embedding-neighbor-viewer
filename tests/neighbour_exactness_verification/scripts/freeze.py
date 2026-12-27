"""Freeze / verify the SHA-256 manifest of everything that defines the test (pre-registration).

--write   writes 00_protocol/freeze.sha256 (sha256sum format) covering: 00_protocol/* (except freeze.sha256 itself), scripts/*, the UI harness,
          the viewer assets, builder and CLI, and the run's 02_inputs (raw exports + manifest); refuses to overwrite.
--verify  recomputes and compares; exit 0 identical, 3 something changed (listed).

    $PY -I -B tests/neighbour_exactness_verification/scripts/freeze.py --run-dir <run> (--write | --verify)
"""
import argparse
import glob
import hashlib
import os
import sys

ROOT = "tests/neighbour_exactness_verification"
FREEZE = os.path.join(ROOT, "00_protocol", "freeze.sha256")


def files_fn(run_dir: str):
    out = []
    for pat in (f"{ROOT}/00_protocol/**/*", f"{ROOT}/scripts/*", "tests/js_ui_harness/run_viewer_ui_harness.js",
                "r_scripts/knn_hover_viewer/*", "r_scripts/knn_hover_viewer.R", "r_scripts/run_knn_hover_viewer_cli.R",
                f"{run_dir}/02_inputs/**/*"):
        out += [f for f in glob.glob(pat, recursive=True) if os.path.isfile(f)]
    skip = ("__pycache__", ".ipynb_checkpoints")
    return sorted({f for f in out if f != FREEZE and not any(s in f for s in skip) and not f.endswith(".pyc")})


def sha_fn(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-dir", required=True)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--write", action="store_true")
    g.add_argument("--verify", action="store_true")
    a = ap.parse_args()
    now = {f: sha_fn(f) for f in files_fn(a.run_dir)}
    if a.write:
        if os.path.exists(FREEZE):
            print(f"ERROR: {FREEZE} exists; a frozen protocol is never overwritten (new run folder instead)", file=sys.stderr)
            return 2
        with open(FREEZE, "w") as fh:
            for f, h in now.items():
                fh.write(f"{h}  {f}\n")
        print(f"froze {len(now)} files -> {FREEZE}")
        return 0
    old = dict((ln.split("  ", 1)[1].rstrip("\n"), ln.split("  ", 1)[0]) for ln in open(FREEZE))
    changed = [f for f in old if f in now and now[f] != old[f]]
    missing = [f for f in old if f not in now]
    added = [f for f in now if f not in old]
    print(f"{len(old)} frozen files: changed {len(changed)}, missing {len(missing)}, added since freeze {len(added)}")
    for lab, lst in (("CHANGED", changed), ("MISSING", missing), ("ADDED", added)):
        for f in lst[:20]:
            print(f"  {lab}: {f}")
    return 0 if not (changed or missing) else 3


if __name__ == "__main__":
    sys.exit(main())
