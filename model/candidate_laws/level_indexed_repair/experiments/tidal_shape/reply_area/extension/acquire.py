"""Buy turns in the original and two extended apertures. Save all signed words."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3]))
from continuation import advance_reserved, reserve  # noqa: E402
from engine import Settlement  # noqa: E402
from opening import prepare  # noqa: E402

# Level, U,B,W,D, extra at D, extra at U, selected exit numbers of U,B,W.
LAYOUTS = [
    (2, [7, 0, 33, 96], 129, 4, [0, 2, 1]),
    (2, [33, 0, 7, 4], 67, 38, [0, 2, 0]),
    (202, [3, 0, 5, 12], 27, 10, [0, 2, 1]),
    (202, [5, 0, 3, 10], 23, 14, [0, 2, 0]),
    (202, [76, 107, 138, 179], 224, 51, [1, 2, 1]),
    (202, [138, 107, 76, 51], 30, 103, [0, 2, 1]),
]


def measure(level, readers, selected, extra, priority, reverse):
    a = prepare(level, seed=1477, reverse_priority=priority)
    sites = readers + ([] if extra is None else [extra])
    assert a.active[sites].all()
    active = np.zeros_like(a.active)
    active[sites] = True
    near = np.full_like(a.near, a.sink)
    incoming = np.full_like(a.priority, -1)
    for u in sites:
        peers = [int(v) for v in a.priority[u] if v >= 0 and active[v]]
        incoming[u, : len(peers)] = peers
        near[u] = [v if active[v] else a.sink for v in a.near[u]]
    assert all(near[u, j] == a.sink for u, j in zip(readers[:3], selected, strict=True))
    opening = replace(
        a,
        active=active,
        near=near,
        priority=incoming,
        mask=np.zeros_like(a.mask),
        stock=2 * active.astype(np.int32),
    )
    bank = Settlement(opening).advance(reverse=reverse)
    assert bank.settled and bank.stock[a.sink] == len(sites)
    prime = [bank.words(h).tobytes() for h in sites]

    def purchase(h, budget, train=False):
        child = reserve(bank, {h: budget})
        for _ in range(budget if train else 1):
            advance_reserved(child, {h: 1 if train else budget}, reverse=reverse)
            assert child.settled
        assert not child.remaining and child.stock[a.sink] == len(sites) + budget
        result = []
        for v, old in zip(sites, prime, strict=True):
            word = child.words(v).tobytes()
            assert child.stock[v] == 1 and word.startswith(old)
            result.append(word[len(old) :].hex())
        return result

    m = 55 if extra is None else 144
    return dict(
        level=level,
        sites=sites,
        addresses=[a.address(u) for u in sites],
        priority=priority,
        sink=a.sink,
        doors=near[sites].tolist(),
        incoming=incoming[sites].tolist(),
        first=a.hand[sites].tolist(),
        selected=selected,
        prime=[w.hex() for w in prime],
        full=[purchase(h, m) for h in readers],
        short=[purchase(h, m - 1) for h in readers],
        trains=[purchase(h, m, True) for h in (readers[0], readers[3])],
    )


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Usage: python -IB acquire.py [--record]")
    rows = []
    for level, readers, d, u, selected in LAYOUTS:
        for priority in (False, True):
            for extra in (None, d, u):
                row = measure(level, readers, selected, extra, priority, False)
                assert row == measure(level, readers, selected, extra, priority, True)
                rows.append(row)
    raw = (json.dumps(rows, sort_keys=True, separators=(",", ":")) + "\n").encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as file:
            file.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(len(rows), "aperture records, both traversal orders")


if __name__ == "__main__":
    main()
