"""Independent sparse solve on the previously measured, grounded contact roster."""

from argparse import ArgumentParser
import gzip
import json
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import coo_matrix, eye
from scipy.sparse.linalg import spsolve

HERE = Path(__file__).resolve().parent
BOUNDARY = HERE.parents[2]
LEVEL = BOUNDARY.parents[2] / "local_service/screening/level202"
sys.path.insert(0, str(LEVEL))
from forecast import calibration  # noqa: E402

sys.path.insert(0, str(BOUNDARY / "six_receivers"))
from read_modes import GATES, RING  # noqa: E402

SCALE = 2**34


def solve():
    ids, doors, *_ = calibration()
    n = len(ids)
    near = np.asarray(doors)
    a, k = np.where(near < n)
    adjacency = coo_matrix((np.ones(len(a)), (a, near[a, k])), shape=(n, n)).tocsc()
    laplace = 3 * eye(n, format="csc") - adjacency
    rhs = np.zeros((n, len(RING + GATES)))
    for k, home in enumerate(RING + GATES):
        rhs[ids.index(home), k] = 1
    sol = spsolve(laplace, rhs)
    assert np.max(np.abs(laplace @ sol - rhs)) < 1e-10
    return np.rint(SCALE * sol.T).astype(np.int64)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    path = HERE / "green-columns.json.gz"
    values = solve()
    if args.record:
        raw = json.dumps(
            dict(scale=SCALE, columns=values.tolist()), separators=(",", ":")
        ).encode()
        path.write_bytes(gzip.compress(raw, mtime=0))
    stored = json.loads(gzip.decompress(path.read_bytes()))
    assert stored["scale"] == SCALE
    assert np.max(np.abs(np.asarray(stored["columns"]) - values)) <= 1
    print("Twelve grounded response columns reproduced within one rounding unit.")
