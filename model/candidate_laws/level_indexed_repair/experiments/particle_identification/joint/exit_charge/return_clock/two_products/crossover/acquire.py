"""Acquire the complete guide survey and priced copies of four crossed releases."""

from dataclasses import replace
import gzip
from itertools import product
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PAIR = runpy.run_path(str(HERE.parent / "acquire.py"))
LAB, S, PROBE, NATIVE, RING, RIM = (
    PAIR[key] for key in ("LAB", "S", "PROBE", "NATIVE", "RING", "RIM")
)
SITES = RING + RIM
SOURCE = RING[2]
STANDARDS = {"202012": 2, "222212": 2, "222012": 3, "222112": 3}


def release(bank, ids):
    """Return only changes to the observers' books in each ordinary service."""
    grants = [ids[SOURCE]] * 2
    working = S.reserve(bank, grants)
    S.advance_reserved(working, grants, limit=0)
    cuts = []
    while not working.settled:
        start = NATIVE["counts"](working)
        working.advance(limit=1)
        entries = NATIVE["delta"](working, start)
        if entries:
            cuts.append(entries)
    return cuts


def acquire(width):
    mesh, ids, stock = LAB["apparatus"](width)
    groups = []
    for reverse in (False, True):
        priority = mesh.priority
        if reverse:
            priority = np.sort(mesh.near, axis=1)
            priority[priority == mesh.sink] = -1
        roster, survey, cases = {}, {}, {}
        for other in product(range(3), repeat=5):
            opening = (*other[:2], 2, *other[2:])
            key = "".join(map(str, opening))
            hand = np.zeros_like(mesh.hand)
            hand[[ids[u] for u in RING]] = opening

            def prepare(doors):
                bank = S.Settlement(
                    replace(mesh, stock=stock, hand=doors, priority=priority)
                ).advance()
                assert bank.settled and not NATIVE["counts"](bank).any()
                return bank

            cold = prepare(hand)
            survey[key] = release(cold, ids)
            if key not in STANDARDS:
                continue
            preset = hand.copy()
            preset[ids[SOURCE]] = 1
            after_emission = prepare(preset)
            menu = {
                "blank": (cold, []),
                "pair": (cold, [SOURCE] * 2),
                "catchers": (cold, [RIM[STANDARDS[key]], RIM[4]]),
                "entries": (after_emission, [RING[1], RING[3]]),
                "first": (after_emission, [RING[1]]),
                "second": (after_emission, [RING[3]]),
            }
            cases[key] = {
                name: PROBE["record"](bank, ids, SITES, roster, funds)
                for name, (bank, funds) in menu.items()
            }
        groups.append(dict(roster=roster, survey=survey, cases=cases))
    return dict(ring=RING, rim=RIM, groups=groups)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = acquire(3)
    assert data == acquire(6)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "243 openings and 24 priced preparations agree on both collars and priorities' respective books."
    )
