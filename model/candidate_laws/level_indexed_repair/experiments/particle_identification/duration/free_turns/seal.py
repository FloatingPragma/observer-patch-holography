"""Interrupt the relays of a clock report while both endpoints stay funded."""

import argparse
from dataclasses import replace
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "radar.py"))
OPEN = LAB["LAB"]


def prepare(level, priority, left, right, third, seed, shift):
    t = 2*4**level
    base = OPEN["prepare"](level, seed=seed, reverse_priority=bool(priority))
    a = replace(base, bea=2*t+3)
    near, far = (([256, 104, 258], [336, 360, 362]) if level == 2 else
                 ([2*t+96, 3*t+8, 2*t+98], [38, 46, 56]))
    if shift:
        near[0] = 274 if level == 2 else 2*t+114
    a.sources[:] = near[:2] + [near[2] if third else far[0]] + far[1:]
    a.mask[:] = 0
    assert a.active[a.sources].all()
    a.mask[a.sources] = [1, 2, 4, 8, 16]
    sites = {0, t+1, 3*t, a.bea, 2*t+24}
    for path, inward, spare, guard in (
        ((7, 4, 29, 30, 27, 10, 15, 12), left, 2, 18),
        ((2*t+1, 2*t+6, 2*t+5, 4*t+2, 4*t+7, 4*t+4, 4*t+29, 4*t+30), right, 4*t, 2*t+28)
    ):
        sites.update((spare, guard))
        a.stock[[spare, guard]] = 6
        for i, u in enumerate(path):
            sites.add(u)
            skip = spare if i == 0 else guard if i == 2 and not inward else path[i-1]
            a.hand[u] = (a.near[u].tolist().index(skip)+1) % 3
            if u % 2:
                a.stock[u] = 1
        a.stock[path[-1]] -= 1
    assert len(sites) == 25 and a.active[list(sites)].all()
    return a, sorted(sites)


def capture(a, sites, reverse):
    b = OPEN["P"].Settlement(a)
    pages = []
    # Observe each completed group without changing the execution.
    while b.credit[a.bea] < 21 and not b.settled:
        previous = int(b.credit[a.bea])
        b.advance(limit=1, reverse=reverse)
        if b.credit[a.bea] != previous:
            pages.append([int(b.credit[a.bea]), b.page[a.bea].tolist()])
    b.advance(reverse=reverse)
    traffic = sha256(memoryview(b.start).cast("B"))
    traffic.update(memoryview(b.tape & 7))
    return dict(LAB["evidence"](a, sites, b), pages=pages, traffic=traffic.hexdigest())


def collect(shift):
    records = {}
    seeds = (1477, 613) if shift else (1477,)
    for seed, level, priority in product(seeds, (2, 3, 4), (0, 1)):
        rows = {}
        for left, right, third in product((0, 1), repeat=3):
            a, sites = prepare(level, priority, left, right, third, seed, shift)
            data = capture(a, sites, False)
            assert capture(a, sites, True) == data
            if not shift:
                del data["traffic"]  # Original capture kept only the complete digest.
            rows[f"{left}/{right}/{third}"] = data
        chart = {str(h): [a.near[h].tolist(), a.priority[h].tolist()] for h in sites}
        key = f"{level}/{priority}"
        records[f"{seed}/{key}" if shift else key] = dict(chart=chart, rows=rows)
        print(seed, level, priority, flush=True)
    return records


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    parser.add_argument("--shift", action="store_true")
    args = parser.parse_args()
    path = HERE / ("shift_seal.json.gz" if args.shift else "seal.json.gz")
    LAB["archive"](path, collect(args.shift), args.record)
