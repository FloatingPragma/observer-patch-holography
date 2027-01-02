"""Shared release labels. A, B, C, D are always the last four books."""

from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ZERO = (0, 0, 0, 0)


def openings():
    data = decompress((HERE.parent / "books.json.gz").read_bytes())
    assert sha256(data).hexdigest() == "264a80bc1e7e97ea3a82ae38d42497f719d4813bf87177f1c2fc5c1645bc4028"
    cases = [r for r in json.loads(data) if r["funds"] == 5400]
    assert len(cases) == 12
    return cases


def order(row):
    # Return U, B, W, D with U opposite D.
    return (2, 1, 0, 3) if row["sites"][-1] in row["doors"][-4] else (0, 1, 2, 3)


def sources(row):
    """Two pairs of controls follow the four single additions."""
    for i in range(4):
        yield tuple(int(j == i) for j in range(4))
    yield (0, 3, 0, 0)
    yield (1, 0, 1, 0)
    for path in [(3, 0, 1, 0), (0, 1, 0, 3)]:
        yield tuple(path[i] for i in order(row))
