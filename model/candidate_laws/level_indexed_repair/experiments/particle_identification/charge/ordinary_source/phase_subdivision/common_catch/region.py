"""Record the wider donor comparison, including carried pages and reader dates."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
R = A["R"]
DONORS = [19590, 17272, 17164, 17236, 19612, 17154, 19606, 17162, 17262]
LENGTHS = [1748, 1764, 1750, 1772, 1746, 1744, 1748, 1752, 1766]


def series(start, donors, lengths):
    opening = {}
    shots = {}
    assert start.debit.sum() == 83561081 and start.settled
    assert np.array_equal(start.stock[:-1], start.a.active[:-1])
    for u, n in zip(donors, lengths, strict=True):
        case = A["shot"](start, u, n)
        shots[u] = case
        print(u, case["through"], case["cut"]["record"]["marks"], flush=True)
        for x in case["books"]:
            if x not in opening:
                opening[x] = R["local"](start, x)
    return opening, shots


def collect(donors=DONORS, lengths=LENGTHS):
    start = R["Settlement"](R["prepare"](5, placement=1, seed=87491, stock=4)).advance()
    opening, shots = series(start, donors, lengths)
    return dict(opening=opening, cases=shots, bea=int(start.a.bea))


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    payload = json.dumps(collect(), sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "region.json.gz"
    if sys.argv[1:]:
        with archive.open("xb") as stream:
            stream.write(gzip.compress(payload, mtime=0))
    assert payload == gzip.decompress(archive.read_bytes())
