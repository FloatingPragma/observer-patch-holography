"""Nested absolute collars of the single enrolled ordinary source opening."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
from unittest.mock import patch
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))
GRID, REGION, HOME = (BASE[k] for k in ("GRID", "REGION", "HOME"))
PATHS = BASE["PATHS"]
WIDTHS = 44, 48, 52
SEED = 1490
PROGRAMS = {
    "blank": [],
    "both": PATHS[0] + PATHS[1],
    "twoLeft": PATHS[0][-1:],
    "right": PATHS[1],
}


def opening(radius):
    # Recompute the actual Level 202 graph including all currently admitted payees.
    build = BASE["mesh"].__wrapped__
    with patch.dict(build.__globals__, RADIUS=radius):
        a, ids, dist = build()
    stock = a.stock.copy()
    draw = np.random.default_rng(SEED).integers(
        3, size=2 * (max(a.names) + 1), dtype=np.int32
    )
    hand = a.hand.copy()
    for u, i in ids.items():
        hand[i] = draw[u]
    a = replace(a, seed=SEED, stock=stock, hand=hand)
    assert all(
        a.near[ids[u], a.hand[ids[u]]] == ids[v] for path in PATHS for u, v in path
    )
    return a, ids, dist


def physical_row(a, ids, u):
    i = ids[u]

    def name(j):
        return None if j < 0 or j == a.sink else 2 * a.names[int(j) // 2] + int(j) % 2

    return [
        int(a.stock[i]),
        int(a.hand[i]),
        int(a.mask[i]),
        bool(a.active[i]),
        [name(j) for j in a.near[i]],
        [name(j) for j in a.priority[i] if j >= 0],
    ]


def same_opening(small, large):
    a, old, dist = small
    b, new, _ = large
    shifts = []
    restored = []
    protected = GRID["protected"](202)
    assert not protected.intersection(dist)
    for u in old:
        p, q = physical_row(a, old, u), physical_row(b, new, u)
        assert p[:4] == q[:4]
        assert p[3] == (not GRID["drains"](202, u))
        assert p[:3] == [4 * int(p[3]), p[1], 0]
        assert [v for v in q[5] if v in p[5]] == p[5] and sorted(q[5]) == q[5]
        for k, (x, y) in enumerate(zip(p[4], q[4], strict=True)):
            full = GRID["door"](202, u, k)[0]
            if x != y:
                assert x is None and y == full and y not in old
                restored.append([u, k, y])
            if y is not None:
                assert y == full
        shifted = [v for v in p[5] if p[5].index(v) != q[5].index(v)]
        if shifted:
            shifts.append([u, shifted])
    return {"homes": len(dist), "restored": restored, "renumbered": shifts}


def run(opened, width, label):
    a, ids, dist = opened
    b = BASE["SETTLE"](a)
    tickets = []
    for u, v in PROGRAMS[label]:
        t = BASE["PAY"](b, ids[u])
        assert t and list(map(int, t[:2])) == [u, v]
        tickets.append(t)
    b.advance()
    assert b.settled and not b.mask.any()
    sites = set(BASE["IDS"].values()) | {int(u) for t in tickets for u in t[:2]}
    books = {str(u): b.words(ids[u]).tobytes().hex() for u in sorted(sites)}
    counts = {q: {} for q in WIDTHS if q <= width}
    collector = {}
    scaffold = 0
    for u, i in ids.items():
        if u // 2 not in dist:
            scaffold += sum(
                int(b.sent[i, k]) for k in range(3) if a.near[i, k] == a.sink
            )
            continue
        if not a.active[i]:
            continue
        for k in range(3):
            v, _ = GRID["door"](202, u, k)
            real = GRID["drains"](202, v)
            cuts = [
                q
                for q in counts
                if (dist[u // 2] <= q) != (dist.get(v // 2, width + 1) <= q)
            ]
            if not real and not cuts:
                continue
            number = int(b.sent[i, k])
            assert b.words(i).tobytes().count(bytes([k])) == number
            if a.near[i, k] != a.sink:
                j = ids[v]
                slot = 3 + list(a.priority[j]).index(i)
                assert b.words(j).tobytes().count(bytes([slot])) == number
            else:
                assert real or v // 2 not in dist
            if real:
                collector[f"{u}/{v}"] = number
            for q in cuts:
                counts[q][f"{u}/{v}"] = number
    own_edge = sum(n for edge, n in counts[width].items() if edge not in collector)
    assert int(b.stock[a.sink]) == scaffold + sum(collector.values()) + own_edge, (
        int(b.stock[a.sink]),
        scaffold,
        sum(collector.values()),
        own_edge,
    )
    return dict(
        payments=tickets,
        books=books,
        cross=counts,
        collectors=collector,
        scaffold=scaffold,
        sunk=int(b.stock[a.sink]),
    )


def main():
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    original = json.loads(
        gzip.decompress((HERE.parent / "books.json.gz").read_bytes())
    )["ordinary"][str(SEED)]["arms"]
    archive = {"comparisons": {}, "runs": {}}
    opened = {w: opening(w) for w in WIDTHS}
    for i, low in enumerate(WIDTHS):
        for high in WIDTHS[i + 1 :]:
            archive["comparisons"][f"{low}/{high}"] = same_opening(
                opened[low], opened[high]
            )
    for w in WIDTHS:
        runs = {}
        for label in PROGRAMS:
            row = run(opened[w], w, label)
            if w == 44:
                assert {"payments": row["payments"], "books": row["books"]} == original[
                    label
                ]
            runs[label] = row
            print(w, label, flush=True)
        archive["runs"][str(w)] = runs
    raw = json.dumps(archive, sort_keys=True, separators=(",", ":")).encode()
    fname = HERE / "books.json.gz"
    if sys.argv[1:] and not fname.exists():
        fname.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(fname.read_bytes()) == raw


if __name__ == "__main__":
    main()
