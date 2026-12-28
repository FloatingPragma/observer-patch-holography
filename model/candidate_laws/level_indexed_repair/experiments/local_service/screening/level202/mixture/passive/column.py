"""Reproduce the passive receipt column on the previously measured contacts."""

import argparse
import gzip
import json
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import coo_matrix, eye
from scipy.sparse.linalg import spsolve

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from forecast import GATES, calibration


def column(scale):
    ids, edges, *_ = calibration()
    n = len(ids)
    reporter = ids.index(19)
    doors = np.asarray(edges)
    home, side = np.where(doors < n)
    adjacency = coo_matrix(
        (np.ones(len(home)), (home, doors[home, side])), shape=(n, n)
    ).tocsc()
    operator = 3 * eye(n, format="csc") - adjacency
    free = np.setdiff1d(np.arange(n), GATES)
    arrivals = np.sum(doors[free] == reporter, axis=1)
    values = np.zeros(n)
    values[free] = spsolve(operator[free, :][:, free], arrivals)
    return np.rint(values * scale).astype(np.int64)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    scale = json.loads(gzip.decompress((HERE.parent / "columns.json.gz").read_bytes()))[
        "scale"
    ]
    result = column(scale)
    path = HERE / "column.json.gz"
    if args.record:
        raw = json.dumps(
            {"scale": scale, "values": result.tolist()}, separators=(",", ":")
        )
        path.write_bytes(gzip.compress(raw.encode(), mtime=0))
    stored = json.loads(gzip.decompress(path.read_bytes()))
    assert stored["scale"] == scale
    assert np.max(np.abs(result - np.asarray(stored["values"]))) <= 1
    print("The passive receipt column reproduces to one rounding unit.")
