"""One initial release on three absorbing paths. Retain every working book."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from engine import Settlement  # noqa: E402
from opening import prepare  # noqa: E402

PATHS = [
    (2, [25, 2, 7, 0, 33]),
    (202, [19, 8, 3, 0, 5]),
    (202, [134, 101, 76, 107, 138]),
]
BUDGETS = [(600, 0), (120, 0), (600, 300)]


def measure(level, sites, seed, reverse, left, right):
    a = prepare(level, seed=seed, reverse_priority=reverse)
    assert a.active[sites].all()
    active = np.zeros_like(a.active)
    active[sites] = True
    near = np.full_like(a.near, a.sink)
    priority = np.full_like(a.priority, -1)
    for i, u in enumerate(sites):
        peers = [int(v) for v in a.priority[u] if v >= 0 and active[v]]
        assert sorted(peers) == sorted(
            v for j, v in enumerate(sites) if abs(i - j) == 1
        )
        priority[u, : len(peers)] = peers
        near[u] = [v if active[v] else a.sink for v in a.near[u]]
    stock = active.astype(np.int32)
    stock[sites[0]] += left
    stock[sites[-1]] += right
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
    assert np.array_equal(bank.stock[sites], np.ones(5))
    assert bank.stock[a.sink] == left + right
    return dict(
        level=level,
        sites=sites,
        addresses=[a.address(u) for u in sites],
        seed=seed,
        reverse=reverse,
        funds=[left, right],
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
        measure(level, sites, seed, order, *funds)
        for level, sites in PATHS
        for seed in (1477, 2026)
        for order in (False, True)
        for funds in BUDGETS
    ]
    archive = HERE / "books.json.gz"
    data = (json.dumps(rows, sort_keys=True, separators=(",", ":")) + "\n").encode()
    if sys.argv[1:]:
        with archive.open("xb") as out:
            out.write(gzip.compress(data, mtime=0))
    assert data == gzip.decompress(archive.read_bytes())
    print(len(rows), "complete sets of books, both traversals")


if __name__ == "__main__":
    main()
