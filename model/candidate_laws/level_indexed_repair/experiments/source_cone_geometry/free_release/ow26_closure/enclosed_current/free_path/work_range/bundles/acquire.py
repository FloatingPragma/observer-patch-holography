"""Propose Green columns for receiving screens missing from the older price certificate."""

from array import array
import gzip
from pathlib import Path
from runpy import run_path
import sys

import numpy as np
from scipy.sparse import coo_matrix, eye
from scipy.sparse.linalg import splu

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "routes.py"))
SCALE = 2**32


def main(record):
    frozen = R["geometry"]()
    selected = R["pairs"](frozen)
    path = HERE / "columns.bin.gz"
    stream = bytearray()
    for level in sorted(frozen["levels"]):
        panel = frozen["levels"][level]
        names = panel["names"]
        n = len(names)
        ix = {u: i for i, u in enumerate(names)}
        pairs = [(i, j) for i, row in enumerate(panel["near"]) for j in row if j != n]
        rr, cc = zip(*pairs, strict=True)
        A = coo_matrix((np.ones(len(rr)), (rr, cc)), shape=(n, n)).tocsc()
        solve = splu(3 * eye(n, format="csc") - A)
        sites = [
            u for u in R["needed"](selected, level) if str(u) not in panel["columns"]
        ]
        for u in sites:
            rhs = np.zeros(n)
            rhs[ix[u]] = 1
            z = np.rint(SCALE * solve.solve(rhs)).astype(np.int64)
            col = array("q", z.tolist())
            assert col.itemsize == 8
            if sys.byteorder != "little":
                col.byteswap()
            stream.extend(col.tobytes())
        print(level, len(sites), "additional full-graph certificates")
    if record:
        with path.open("xb") as out:
            out.write(gzip.compress(bytes(stream), mtime=0))
    read = run_path(str(HERE / "read.py"))
    assert len(gzip.decompress(path.read_bytes())) == len(stream)
    read["analyze"](frozen, selected, bytes(stream), False)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions.")
    main(bool(sys.argv[1:]))
