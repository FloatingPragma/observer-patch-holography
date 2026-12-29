"""Solve the three grounded dipoles on each survey's static contact chart."""

from pathlib import Path
from runpy import run_path
from math import lcm
import gzip
import json
import sys

from flint import fmpz_mat

HERE = Path(__file__).resolve().parent
FIXED = run_path(str(HERE.parent / "acquire.py"))
PREP = FIXED["PREP"]
opening = run_path(str(PREP["ADAPTIVE"]))["LAB"]["RIG"]["opening"]


def solve(width, book):
    mesh, loc, _ = opening(0, 1, width)
    n = mesh.sink
    names = [2 * h + i for h in mesh.names for i in (0, 1)]
    assert len(names) == n
    doors = mesh.near[:n].tolist()
    operator = fmpz_mat(n, n)
    for i, out in enumerate(doors):
        operator[i, i] = 3
        for j in out:
            if j != n:
                operator[i, j] -= 1
    w, *sites = book["landmarks"][:4]
    rhs = fmpz_mat(n, 3)
    for k, h in enumerate(sites):
        rhs[loc(h), k] = 1
        rhs[loc(w), k] = -1
    x = operator.solve(rhs)
    columns = {}
    for k, h in enumerate(sites):
        d = lcm(*(int(x[i, k].denominator) for i in range(n)))
        columns[str(h)] = dict(
            den=d,
            num=[
                int(x[i, k].numerator) * (d // int(x[i, k].denominator))
                for i in range(n)
            ],
        )
    return dict(names=names, doors=doors, landmarks=[w, *sites], dipoles=columns)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing certificate.")
    old = FIXED["load"](HERE.parent / "books.json.gz")
    out = {w: solve(int(w), book) for w, book in old.items()}
    raw = json.dumps(out, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "dipoles.json.gz"
    if sys.argv[1:]:
        with dest.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print("Exact grounded dipoles reproduced on both static W survey charts.")
