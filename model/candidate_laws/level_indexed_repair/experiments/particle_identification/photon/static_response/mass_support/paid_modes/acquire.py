"""Submit each nonnegative half of a spatial harmonic as an actual grant batch."""

from collections import Counter
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parents[1] / "target_work/balanced_sources/acquire.py"))
S, SERVICE = LAB["S"], LAB["SERVICE"]
SHAPES = ((2, 1, -1, -2, -1, 1), (2, -1, -1, 2, -1, -1), (2, -2, 2, -2, 2, -2))


def program():
    yield "blank", [0] * 6
    for shift in (0, 1):
        for mode, s in enumerate(SHAPES, 1):
            for sign in (1, -1):
                yield (
                    f"{shift}/{mode}/{sign}",
                    [40 * max(0, sign * s[(i - shift) % 6]) for i in range(6)],
                )


def acquire(width):
    paper = json.loads(
        gzip.decompress((HERE.parents[1] / "books.json.gz").read_bytes())
    )
    mesh, ids, _ = LAB["LAB"]["apparatus"](width)
    sites = paper["sites"][:12]
    indices = [ids[u] for u in sites]
    local = {i: u for u, i in ids.items()}
    chart = {
        str(u): [list(S.chart(u)), [local[i] for i in mesh.priority[ids[u]] if i >= 0]]
        for u in sites
    }
    assert all(chart[str(u)] == paper["chart"][str(u)] for u in sites)
    stock = np.zeros_like(mesh.stock)
    stock[[ids[u] for u in paper["sites"]]] = 1
    hand = np.zeros_like(mesh.hand)
    hand[indices] = paper["initial"]
    cold = S.Settlement(replace(mesh, stock=stock, hand=hand)).advance()
    assert cold.settled and not (cold.credit + cold.debit).any()
    arms = list(program())
    budget = Counter({i: sum(g[j] for _, g in arms) for j, i in enumerate(indices[:6])})
    result = {}
    for reverse in (False, True):
        b = S.reserve(cold, budget)
        runs = {}
        active = indices[:6][::-1] if reverse else indices[:6]
        for name, grants in arms[::-1] if reverse else arms:
            old = SERVICE["counts"](b)
            clock = int(b.credit[indices[0]])
            S.advance_reserved(b, dict(zip(indices[:6], grants, strict=True)), limit=0)
            while True:
                tasks = [j for j in active for _ in range(min(3, int(b.stock[j]) - 1))]
                if not tasks:
                    break
                assert SERVICE["mounted"](b, tasks) == 0
            word = SERVICE["delta"](b, old)
            assert set(word) <= set(chart) and not b.stock[mesh.sink]
            runs[name] = dict(
                grants=grants, clock=[clock, int(b.credit[indices[0]])], books=word
            )
        assert not b.remaining
        result[str(int(reverse))] = runs
    return dict(sites=sites, initial=paper["initial"], chart=chart, runs=result)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = acquire(4)
    assert acquire(6) == data
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:] and not dest.exists():
        with dest.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print("Opposed batch counts and the held rotation replay on both physical collars.")
