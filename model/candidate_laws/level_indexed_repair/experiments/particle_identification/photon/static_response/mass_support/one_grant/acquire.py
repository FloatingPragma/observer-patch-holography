"""One true grant after one real motor tick, on independently enrolled door trees."""

from dataclasses import replace
import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BENCH = run_path(str(HERE.parent / "timed_modes/acquire.py"))
S, SERVICE = BENCH["S"], BENCH["SERVICE"]
SCHEDULES = ("clock-first", "science-first", "divided")


def rooted(h):
    for start in range(6):
        u = start
        seen = set()
        while u < 6:
            if u in seen:
                return False
            seen.add(u)
            u = ((u - 1) % 6, (u + 1) % 6, u + 6)[(h[u] - 1) % 3]
    return True


def acquire(level):
    static = BENCH["STATIC"]
    reference = json.loads(
        gzip.decompress(
            (static / ("small.json.gz" if level == 1 else "books.json.gz")).read_bytes()
        )
    )
    if level == 1:
        mesh = BENCH["SMALL"]["prepare"](1, placement=1, stock=1)
        ids = {u: u for u in range(mesh.sink)}
    else:
        mesh, ids, _ = BENCH["API"]["LAB"]["apparatus"](4)
    inv = {v: k for k, v in ids.items()}
    sites = reference["sites"]
    names = [*sites[:12], sites[12]]
    motor = ids[names[12]]
    for idx in mesh.near[motor]:
        u = inv[int(idx)]
        if u not in names:
            names.append(u)
    loc = [ids[u] for u in names]
    ring = loc[:6]
    assert len(loc) == 15 and set(mesh.near[motor]).isdisjoint(ring)
    ixs = {v: i for i, v in enumerate(loc)}
    chart = [
        [
            [ixs.get(int(k)) for k in mesh.near[j]],
            [ixs.get(int(k)) for k in mesh.priority[j] if k >= 0],
        ]
        for j in loc
    ]
    offset = [chart[i][0].index((i - 1) % 6) for i in range(6)]
    assert all(
        [chart[i][0][(offset[i] + j) % 3] for j in range(3)]
        == [(i - 1) % 6, (i + 1) % 6, i + 6]
        for i in range(6)
    )
    stock = np.zeros_like(mesh.stock)
    stock[[ids[u] for u in sites]] = 1
    hands = np.zeros_like(mesh.hand)
    hands[loc[:12]] = reference["initial"]
    mesh = replace(mesh, stock=stock, mask=np.zeros_like(mesh.mask))
    count = 16
    trees = [h for h in product(range(3), repeat=6) if rooted(h)]
    assert len(trees) == 320
    codebook = {}
    words = {s: [] for s in SCHEDULES}
    for h in trees:
        hands[ring] = [(a + b) % 3 for a, b in zip(h, offset, strict=True)]
        cold = S.Settlement(replace(mesh, hand=hands.copy())).advance()
        assert cold.settled and not (cold.credit + cold.debit).any()
        for src in range(6):
            for sched in SCHEDULES:
                q = ring[src]
                b = S.reserve(cold, {q: 1, motor: 3 * count})
                S.advance_reserved(b, {motor: 3 * count}, limit=0)
                while not b.credit[loc[6]]:
                    assert SERVICE["mounted"](b, [motor]) == 0
                assert (
                    b.credit[loc[6]] == 1 and not (b.debit[ring] + b.credit[ring]).any()
                )
                S.advance_reserved(b, {q: 1}, limit=0)
                n = 0
                while True:
                    active = [j for j in ring if b.stock[j] > 1]
                    if not active:
                        break
                    assert len(active) == 1 and n < 20
                    n += 1
                    beat = [motor] * (1 if sched == "divided" else 3)
                    actions = (
                        active + beat if sched == "science-first" else beat + active
                    )
                    assert SERVICE["mounted"](b, actions) == 0
                remaining = 3 * count - int(b.debit[motor])
                if remaining:
                    assert (
                        remaining > 0
                        and SERVICE["mounted"](b, [motor] * remaining) == 0
                    )
                assert not b.remaining and all(b.stock[j] == 1 for j in ring)
                assert sum(int(b.credit[j]) for j in loc[6:12]) == count + 1
                raw = tuple(b.words(j).tobytes().hex() for j in loc)
                assert sum(map(len, raw)) == 2 * int((b.debit + b.credit).sum())
                words[sched].append(codebook.setdefault(raw, len(codebook)))
    return dict(names=names, chart=chart, ticks=count, books=list(codebook), runs=words)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates missing books.")
    for level in (1, 202):
        data = acquire(level)
        raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
        dest = HERE / f"level{level}.json.gz"
        if sys.argv[1:] and not dest.exists():
            with dest.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(dest.read_bytes()) == raw
        print(
            "Single-source clock and full bilateral books verified at level",
            level,
            flush=True,
        )
