"""Propose compact potential and flow certificates. Exact checks live in read.py."""

import gzip
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

HERE = Path(__file__).resolve().parent
CONTACT = run_path(str(HERE / "contacts.py"))


def solve(nodes, edges, grounded):
    ground = CONTACT["GROUND"]
    index = {u: i for i, u in enumerate(nodes)}
    entries = []
    for u, v in edges:
        i = index[u]
        entries.append((i, i, 1))
        if v != ground:
            j = index[v]
            entries.extend(((i, j, -1), (j, i, -1), (j, j, 1)))
    iy, ix, values = zip(*entries)
    matrix = coo_matrix((values, (iy, ix)), shape=(len(nodes), len(nodes))).tocsc()
    # With no known collector a Neumann solve may set any one potential to zero.
    keep = np.arange(len(nodes)) if grounded else np.arange(1, len(nodes))
    inverse = splu(matrix[keep, :][:, keep])
    potentials = []
    for left, right in combinations(CONTACT["CENTRES"], 2):
        demand = np.zeros(len(nodes))
        demand[index[left]], demand[index[right]] = 1, -1
        voltage = np.zeros(len(nodes))
        voltage[keep] = inverse.solve(demand[keep])
        potentials.append(np.rint(CONTACT["SCALE"] * voltage).astype("int64").tolist())
    return potentials


def candidate(radius):
    neighbours = CONTACT["nearby"](radius)
    nodes = sorted(neighbours)
    out = {}
    for name, wired in (("wired", True), ("free", False)):
        edges = CONTACT["network"](neighbours, wired)
        grounded = any(v == CONTACT["GROUND"] for _, v in edges)
        out[name] = solve(nodes, edges, grounded)
    return out


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    path = HERE / "potentials.json.gz"
    if sys.argv[1:]:
        if path.exists():
            raise FileExistsError(path)
        data = {r: candidate(r) for r in (24, 48, 72)}
        path.write_bytes(
            gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0)
        )
    else:
        # Different sparse solver builds may round the last integer differently.
        # Every generated certificate has to satisfy the same exact acceptance bounds.
        audit = run_path(str(HERE / "read.py"))["audit"]
        audit({str(r): candidate(r) for r in (24, 48, 72)})
