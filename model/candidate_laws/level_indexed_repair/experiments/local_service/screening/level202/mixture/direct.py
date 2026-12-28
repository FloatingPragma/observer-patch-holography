"""Solve the two zero-boundary Dirichlet systems directly, omitting held rows and columns."""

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
from forecast import calibration, GATES

SCALE = 2**40


def solve():
    ids, doors, *_ = calibration()
    n = len(ids)
    edges = np.asarray(doors)
    i, k = np.where(edges < n)
    adj = coo_matrix((np.ones(len(i)), (i, edges[i, k])), shape=(n, n)).tocsc()
    assert (adj - adj.T).nnz == 0
    inner = np.setdiff1d(np.arange(n), GATES)
    L = 3 * eye(n, format="csc") - adj
    h = np.zeros((n, 2))
    h[list(GATES), :] = np.eye(2)
    h[inner, :] = spsolve(L[inner, :][:, inner], -L[inner, :][:, list(GATES)].toarray())
    assert np.max(np.abs((L @ h)[inner])) < 1e-12
    return np.rint(h.T * SCALE).astype(np.int64)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("enable assertions")
    columns = solve()
    p = HERE / "columns.json.gz"
    if args.record:
        raw = json.dumps(
            dict(scale=SCALE, columns=columns.tolist()), separators=(",", ":")
        ).encode()
        p.write_bytes(gzip.compress(raw, mtime=0))
    archive = json.loads(gzip.decompress(p.read_bytes()))
    assert (
        archive["scale"] == SCALE
        and np.max(np.abs(columns - np.asarray(archive["columns"]))) <= 1
    )
    print("Direct grounded solves reproduce the two columns to one rounding unit.")
