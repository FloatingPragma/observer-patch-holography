"""Prepare two grounded apertures and retain the compact working books."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3]))
from engine import Settlement  # noqa: E402
from opening import prepare  # noqa: E402

LAYOUTS = [
    (2, [12, 25, 2, 7, 0, 33], (96, 4)),
    (202, [6, 19, 8, 3, 0, 5], (12, 10)),
    (202, [171, 134, 101, 76, 107, 138], (179, 51)),
]


def measure(level, path, extra, funds, reverse):
    a = prepare(level, seed=1477, reverse_priority=reverse)
    sites = (path[1:] if funds == 1800 else path) + [extra]
    assert a.active[sites].all()
    active = np.zeros_like(a.active)
    active[sites] = True
    near = np.full_like(a.near, a.sink)
    priority = np.full_like(a.priority, -1)
    for u in sites:
        peers = [int(v) for v in a.priority[u] if v >= 0 and active[v]]
        priority[u, : len(peers)] = peers
        near[u] = [v if active[v] else a.sink for v in a.near[u]]
    stock = active.astype(np.int32)
    stock[sites[0]] += funds
    opening = replace(
        a,
        active=active,
        near=near,
        priority=priority,
        stock=stock,
        mask=np.zeros_like(a.mask),
    )
    bank = Settlement(opening).advance()
    other = Settlement(opening).advance(reverse=True)
    assert bank.settled and other.settled and np.array_equal(bank.tape, other.tape)
    assert np.array_equal(bank.stock[sites], np.ones(len(sites)))
    assert bank.stock[a.sink] == funds
    return dict(
        level=level,
        sites=sites,
        addresses=[a.address(u) for u in sites],
        reverse=reverse,
        funds=funds,
        sink=a.sink,
        doors=near[sites].tolist(),
        inlets=priority[sites].tolist(),
        first=a.hand[sites].tolist(),
        books=[bank.words(u).tobytes().hex() for u in sites],
    )


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Usage: python -IB acquire.py [--record]")
    rows = [
        measure(level, path, d, funds, reverse)
        for level, path, variants in LAYOUTS
        for d in variants
        for funds in (5400, 1800, 60)
        for reverse in (False, True)
    ]
    data = (json.dumps(rows, sort_keys=True, separators=(",", ":")) + "\n").encode()
    archive = HERE / "books.json.gz"
    if sys.argv[1:]:
        with archive.open("xb") as f:
            f.write(gzip.compress(data, mtime=0))
    assert data == gzip.decompress(archive.read_bytes())
    print(len(rows), "sets of working books, both traversals")


if __name__ == "__main__":
    main()
