"""Reproduce the registered receipt books with the native settlement engine."""

from dataclasses import replace
from gzip import compress, decompress
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parents[1] / "acquire.py"))
SWAP = run_path(str(HERE.parents[4] / "collective_current/two_remaining/nearby.py"))["swap"]

LAYOUTS = [
    (2, [25, 2, 7, 0, 33, 96, 129, 64]),
    (202, [19, 8, 3, 0, 5, 12, 27, 44]),
    (202, [134, 101, 76, 107, 138, 179, 224, 183]),
]


def opening(level, sites, reverse, turn, drive):
    a = LAB["prepare"](level, seed=1477, reverse_priority=reverse)
    active = np.zeros_like(a.active)
    active[sites] = True
    assert a.active[sites].all()
    near = np.full_like(a.near, a.sink)
    priority = np.full_like(a.priority, -1)
    hand = a.hand.copy()
    for i, u in enumerate(sites):
        ps = [v for v in a.priority[u] if v >= 0 and active[v]]
        assert set(ps) == set(sites[max(0, i-1):i] + sites[i+1:i+2])
        priority[u, :len(ps)] = ps
        near[u] = [v if active[v] else a.sink for v in a.near[u]]
        if turn:
            right = turn == 2 and drive == "L"
            nxt = i + (1 if right else -1)
            if nxt not in range(8):
                nxt = 1 if i == 0 else 6
            hand[u] = near[u].tolist().index(sites[nxt])
    stock = active.astype(np.int32)
    if drive in "LX":
        stock[sites[:2]] += 4200
    if drive in "RX":
        stock[sites[-2:]] += 4200
    if drive in "YZ":
        start = 2 if drive == "Y" else 3
        stock[sites[start:start+3]] += 120
    return replace(a, active=active, hand=hand, near=near, priority=priority,
                   stock=stock, mask=np.zeros_like(a.mask))


def pairs(drive):
    if drive in "YZ":
        mid = 3 if drive == "Y" else 4
        return [(mid, mid-3), (mid, mid+3)]
    if drive == "X":
        return [(1, 2), (0, 5), (6, 5), (7, 2)]
    left = [(1, 2), (0, 5), (0, 3), (0, 7)]
    return left if drive == "L" else [(7-i, 7-j) for i, j in left]


def observe(a, sites, drive):
    words = None
    feeds = []
    for x, y in pairs(drive):
        ap, ix = SWAP(a, sites[x], sites[y])
        assert all(ap.address(ix[u]) == a.address(u) for u in sites)
        b = LAB["Settlement"](ap).advance()
        c = LAB["Settlement"](ap).advance(reverse=True)
        assert b.settled and c.settled
        assert np.array_equal(b.tape, c.tape) and np.array_equal(b.front, c.front)
        assert np.all(b.stock[ix[sites]] == 1) and b.stock[ap.sink] == a.stock.sum() - 8
        tape = [b.words(ix[u]).tobytes().hex() for u in sites]
        if words is None:
            words = tape
        assert words == tape
        marks = []
        for t in (x, y):
            u = ix[sites[t]]
            dates = b.front[int(u % 2), :b.credit[u]]
            marks.append(np.diff(dates, prepend=0).tolist())
        feeds.append([x, y, *marks])

    def local(v):
        return sites.index(v) if v in sites else 8

    return dict(h=a.hand[sites].tolist(),
                doors=[[local(v) for v in a.near[u]] for u in sites],
                peers=[[local(v) for v in a.priority[u] if v >= 0] for u in sites],
                words=words, feeds=feeds, address=[a.address(u) for u in sites])


def cases():
    for m, (level, sites) in enumerate(LAYOUTS):
        for rev in (0, 1):
            for turn, options in enumerate(("LRXYZ", "LRX", "LR")):
                for drive in options:
                    a = opening(level, sites, rev, turn, drive)
                    yield dict(key=[m, rev, turn, drive], **observe(a, sites, drive))


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a new archive once.")
    raw = json.dumps(list(cases()), separators=(",", ":")).encode()
    file = HERE / "books.json.gz"
    if sys.argv[1:]:
        with file.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(file.read_bytes()) == raw
    print("Both traversals agree for all 60 openings and 216 registrations.")
