"""Relocate the intact B-to-A preparation and read the same local inquiry."""

from dataclasses import replace
from itertools import product
from pathlib import Path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from trial import apparatus, physical, measure, prices, LEADS, ENDS  # noqa: E402

UNIT = 2 * 4**10
OUTLETS = (32677315, 33358365, 33360935)


def moved(width, priority, delta):
    src, index, pilots, parked = apparatus(width, priority, 1)
    nearby = {u for u in index if u // UNIT == 15}
    assert set(parked) <= nearby
    target = physical.native_map({u + delta for u in nearby})
    ids = {2 * h + b: 2 * i + b for i, h in enumerate(target.names) for b in (0, 1)}
    stock = np.zeros_like(target.stock)
    hand = target.hand.copy()
    for u in nearby:
        hand[ids[u + delta]] = src.a.hand[index[u]]
    for u in parked:
        assert not physical.drain((u + delta) // 2)
        stock[ids[u + delta]] = 1
    order = target.priority.copy() if priority else np.sort(target.near, axis=1)
    order[order == target.sink] = -1
    ready = physical.Settlement(
        replace(target, hand=hand, stock=stock, priority=order)
    ).advance()
    return ready, ids, pilots


def run(width, tile):
    delta = (tile - 15) * UNIT
    rosters = [{}, {}]
    cases = {}
    controls = []
    for p in (0, 1):
        roster = rosters[p]
        ready, ids, pilots = moved(width, p, delta)

        def pay(bank, *grants):
            bank, step = measure(bank, ids, [u + delta for u in grants], roster)
            return bank, {u - delta: word for u, word in step["books"].items()}

        if tile == 17:
            for u in OUTLETS:
                assert ready.stock[ids[u + delta]] == 0
                panel = prices(ready, ids, {u + delta}, roster)[u + delta]
                for entry in panel:
                    entry[4] -= delta
                controls.append(panel)
        for x, y in product(range(2), repeat=2):
            start, prep = pay(ready, pilots[0][x], pilots[1][y])
            rows = {}
            for route in LEADS[1]:
                bank, launch = pay(start, route[0])
                probes = []
                for _ in range(46):
                    bank, book = pay(bank, ENDS[0])
                    probes.append(book)
                rows[route[0]] = dict(launch=launch, probes=probes)
            cases[f"{p}/{x}/{y}"] = dict(prep=prep, rows=rows)
    records = [
        {u - delta: [[v - delta for v in vs] for vs in row] for u, row in r.items()}
        for r in rosters
    ]
    return dict(rosters=records, cases=cases, controls=controls)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit(
            "Enable assertions. Optional --record creates missing records."
        )
    for tile in (17, 272):
        result = run(9, tile)
        assert result == run(13, tile)
        data = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
        path = HERE / f"tile{tile}.json.gz"
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as target:
                target.write(gzip.compress(data, mtime=0))
        assert gzip.decompress(path.read_bytes()) == data
        print(tile, "agrees on both collars", flush=True)
