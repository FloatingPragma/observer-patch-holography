"""Regenerate the rounded harmonic potentials. The cold readers certify their residuals."""

from argparse import ArgumentParser
import gzip
import json
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from count_rate import SCALE  # noqa: E402
from read_triangle import HOMES, load  # noqa: E402


def propose():
    proposals = {}
    for level, case in load(HERE / "switch-books.json.gz").items():
        sites = {int(k): v for k, v in case["sites"].items()}
        homes = sorted(sites)
        index = {h: i for i, h in enumerate(homes)}
        n = len(homes)
        near = np.asarray([[index.get(v, n) for v in sites[h]["near"]] for h in homes])
        ii = np.repeat(np.arange(n), 3)
        jj = near.reshape(-1)
        keep = jj < n
        lap = coo_matrix(
            (-np.ones(keep.sum()), (ii[keep], jj[keep])), shape=(n, n)
        ).tocsc()
        lap.setdiag(3)
        solve = splu(lap)
        columns = {}
        for h in HOMES if level == "202" else (case["rim"][0], case["rim"][4]):
            target = (near == index[h]).sum(axis=1)
            w = np.rint(solve.solve(target.astype(float)) * SCALE).astype(np.int64)
            columns[h] = w.tolist()
        proposals[level] = columns
    return proposals


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    raw = json.dumps(propose(), sort_keys=True, separators=(",", ":")).encode()
    out = HERE / "potentials.json.gz"
    if args.record:
        out.write_bytes(gzip.compress(raw, mtime=0))
    else:
        # Sparse solvers may round a coordinate on different sides of a
        # half-integer. Validate the committed witness in the cold reader.
        original = load(out)
        for level, columns in json.loads(raw).items():
            for k, values in columns.items():
                assert (
                    max(
                        abs(a - b)
                        for a, b in zip(values, original[level][k], strict=True)
                    )
                    <= 1
                )
    print(
        "Rounded potentials regenerated for the two complete screens and the bounded survey."
    )
