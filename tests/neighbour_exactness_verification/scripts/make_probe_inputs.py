"""Write the 10-cell oracle-probe dataset in the same raw format as export_inputs.R (see 00_protocol/oracle_probes/README.md).

    PY=/path/to/reporting_env/bin/python3
    $PY -I -B tests/neighbour_exactness_verification/scripts/make_probe_inputs.py --run-dir <probe run dir>
Writes <run-dir>/02_inputs/probe/{barcodes.txt,reference10.f64,umap.f64,tsne.f64}; refuses to overwrite.
"""
import argparse
import os
import sys

import numpy as np

REF_X = [0, 1, 3, 3, 5, 6, 6, 9, 10, 15]
PIC = [(0, 0), (0, 1), (1, 0), (0, -1), (-1, 0), (3, 0), (3, 3), (-3, 0), (0, 5), (0, -5)]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-dir", required=True)
    a = ap.parse_args()
    d = os.path.join(a.run_dir, "02_inputs", "probe")
    if os.path.exists(d):
        print(f"ERROR: {d} exists", file=sys.stderr)
        return 2
    os.makedirs(d)
    ref = np.zeros((10, 10))
    ref[:, 0] = REF_X
    pic = np.array(PIC, dtype="<f8")
    with open(os.path.join(d, "barcodes.txt"), "w") as fh:
        fh.write("\n".join(f"P{i:02d}" for i in range(10)) + "\n")
    ref.astype("<f8").tofile(os.path.join(d, "reference10.f64"))
    pic.tofile(os.path.join(d, "umap.f64"))
    pic.tofile(os.path.join(d, "tsne.f64"))
    print("wrote", d)
    return 0


if __name__ == "__main__":
    sys.exit(main())
