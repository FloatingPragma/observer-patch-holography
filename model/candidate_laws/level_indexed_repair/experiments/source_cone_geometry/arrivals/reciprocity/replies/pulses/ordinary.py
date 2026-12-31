"""Ordinary stock and reversed devices. Full law, no added measurement bits."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))


def pairs(near, sink):
    ends = {u for u in near if sink in near[u]}
    for u in sorted(ends):
        for l in near[u]:
            for h in near.get(l, ()):
                for r in near.get(h, ()):
                    for v in near.get(r, ()):
                        if v in ends and len({u, l, h, r, v}) == 5:
                            yield h, l, r


def record(a, sites):
    bank = A["Settlement"](a).advance()
    other = A["Settlement"](a).advance(reverse=True)
    assert bank.settled and other.settled and bank.fingerprint() == other.fingerprint()
    # Full books allow every position in the window, including sparse readings.
    return dict(words={h: bytes(bank.words(h)).hex() for h in sorted(sites)},
                digest=bank.fingerprint())


def capture():
    assert A["VERSION"] == "level_indexed_repair/0.1"
    for seed in (9239, 79333):
        for flip in (False, True):
            a = A["prepare"](level=3, placement=1, seed=seed, stock=4, reverse_priority=flip)
            near = {u: a.near[u].tolist() for u in np.flatnonzero(a.active).tolist()}
            centers = {h for h, l, r in pairs(near, a.sink)}
            trials = {"ordinary": record(a, centers)}
            for mode in ("short", "long"):
                cells = {275, 524, 273, 520, 609}
                if mode == "long":
                    cells.update((560, 567))
                supplies = {v for u in cells for v in near[u] if v in near and v not in cells}
                for n in range(8 if mode == "long" else 1):
                    stock = a.active.astype(np.int32)
                    stock[list(supplies)] += 3*(312 if mode == "long" else 360)
                    stock[275] += n
                    stock[0] += int(a.stock.sum()-stock.sum())
                    assert stock[0] >= 1 and stock.sum() == a.stock.sum() == 10200
                    trials[f"{mode}/{n}"] = record(replace(a, stock=stock), {527})
            print(seed, flip, len(centers), flush=True)
            yield dict(seed=seed, reverse=flip, near=near, sink=a.sink,
                       priority={h: a.priority[h].tolist() for h in centers}, trials=trials)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        sys.exit("Enable assertions. Use --record only for a new archive.")
    A["save"](HERE / "ordinary.json.gz", list(capture()), bool(sys.argv[1:]))
