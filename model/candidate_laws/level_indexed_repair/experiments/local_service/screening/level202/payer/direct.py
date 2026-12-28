"""Solve for the payer named on gate 0's next absorbed unit."""

import argparse
import gzip
import json
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import coo_matrix, eye
from scipy.sparse.linalg import spsolve

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from forecast import GATES, calibration

SCALE = 2**40


def solve():
    ids, edges, *_ = calibration()
    n = len(ids)
    grid = np.asarray(edges)
    row, side = np.where(grid < n)
    transition = coo_matrix((np.ones(len(row)), (row, grid[row, side])), shape=(n, n))
    operator = (3 * eye(n) - transition).tocsc()
    interior = np.setdiff1d(np.arange(n), GATES)
    # Both physical stations absorb. In the interior, the inhomogeneous
    # term counts only a door into 0 with the specified issuing neighbour.
    rhs = np.zeros((n, 2))
    for k, payer in enumerate((3, 7)):
        rhs[payer, k] = edges[payer].count(0)
        assert rhs[payer, k] == 1
    vals = np.zeros((n, 2))
    vals[interior] = spsolve(operator[interior, :][:, interior], rhs[interior])
    assert np.max(np.abs((operator @ vals - rhs)[interior])) < 1e-12
    # These two boundary markers encode the arrival from 3 or 7. Actual
    # payments into the other waiting station go to a zero boundary.
    vals[list(GATES), :] = np.eye(2)
    return np.rint(SCALE * vals.T).astype(np.int64)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    opts = cli.parse_args()
    if not __debug__:
        cli.error("enable assertions")
    out = solve()
    p = HERE / "ports.json.gz"
    if opts.record:
        p.write_bytes(
            gzip.compress(
                json.dumps(
                    dict(scale=SCALE, columns=out.tolist()), separators=(",", ":")
                ).encode(),
                mtime=0,
            )
        )
    archive = json.loads(gzip.decompress(p.read_bytes()))
    assert (
        archive["scale"] == SCALE
        and np.max(np.abs(np.asarray(archive["columns"]) - out)) <= 1
    )
    print("Two payer-specific Dirichlet columns reproduced.")
