"""Collect the actual three finite openings and propose integer Green witnesses."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np
from scipy.sparse import coo_matrix, eye
from scipy.sparse.linalg import splu

HERE = Path(__file__).resolve().parent
SELECT = run_path(str(HERE.parent / "selection.py"))
PREPARE = run_path(str(HERE.parents[1] / "acquire.py"))["A"]["prepare"]
SCALE = 2**47


def propose(level, panels):
    doors, sites = {}, set()
    for key, rows in panels.items():
        mesh = PREPARE(level, seed=int(key.split("/")[1]))
        current = {int(u): mesh.near[u].tolist() for u in np.flatnonzero(mesh.active)}
        assert not doors or current == doors
        doors = current
        for s, _, _, b, h, *_ in rows.values():
            sites.update((s, b, h))
    names = sorted(doors)
    index = {u: i for i, u in enumerate(names)}
    n = len(index)
    near = [[index.get(v, n) for v in doors[u]] for u in names]
    assert all(v == mesh.sink or v in doors for row in doors.values() for v in row)
    nz = [(i, j) for i, row in enumerate(near) for j in row if j != n]
    i, j = zip(*nz, strict=True)
    adj = coo_matrix((np.ones(len(i)), (i, j)), shape=(n, n)).tocsc()
    assert (adj != adj.T).nnz == 0
    solve = splu(3 * eye(n, format="csc") - adj)
    barrier = np.rint(8 * solve.solve(np.ones(n))).astype(np.int64).tolist()
    columns = {}
    for u in sorted(sites):
        rhs = np.zeros(n)
        rhs[index[u]] = 1
        columns[u] = np.rint(SCALE * solve.solve(rhs)).astype(np.int64).tolist()
    return dict(
        sink=mesh.sink, names=names, near=near, barrier=barrier, columns=columns
    )


def main():
    selected = SELECT["selections"]()
    result = {"scale": SCALE, "levels": {}}
    for level in (2, 3, 202):
        panels = {k: v for k, v in selected.items() if k.startswith(f"{level}/")}
        result["levels"][level] = propose(level, panels)
    raw = json.dumps(result, separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "witness.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as record:
            record.write(gzip.compress(raw, mtime=0))
    stored = json.loads(gzip.decompress(path.read_bytes()))
    # Floating point can propose different valid roundings across sparse solvers.
    for level, panel in result["levels"].items():
        previous = stored["levels"][str(level)]
        assert all(panel[k] == previous[k] for k in ("names", "sink", "near"))
    assert stored["scale"] == SCALE
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions.")
    result = main()
    check = run_path(str(HERE / "read.py"))["compare"]
    check(json.loads(json.dumps(result)))
