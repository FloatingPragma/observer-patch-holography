"""Native one-unit flight with a paid return, a bypass and a crossed launcher."""

import argparse
from dataclasses import replace
from functools import cache
import gzip
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from acquire import DRAINS, PATHS, PAYEE, Q, SITES, measure, physical  # noqa: E402


# Each row feeds one of the three original donors. Keep the entire mounting
# fixed. Only the grant address and the paid settings change between shots.
FEEDS = (
    (
        32670826,
        32670843,
        32670836,
        32670839,
        32670832,
        32670737,
        32670742,
        32670739,
        32670748,
    ),
    (
        32676880,
        32676887,
        32676884,
        32676891,
        32676874,
        32676879,
        32676876,
        32670739,
        32670748,
    ),
    (
        32676982,
        32676979,
        32676988,
        32676965,
        32676874,
        32676879,
        32676876,
        32670739,
        32670748,
    ),
    (
        32674418,
        32674325,
        32674330,
        32674335,
        32674328,
        32674307,
        32676868,
        32676871,
        32676866,
    ),
    (
        32674326,
        32674325,
        32674330,
        32674335,
        32674328,
        32674307,
        32676868,
        32676871,
        32676866,
    ),
    (
        32674404,
        32674315,
        32674330,
        32674335,
        32674328,
        32674307,
        32676868,
        32676871,
        32676866,
    ),
    (
        33360916,
        33360919,
        33360914,
        33363981,
        33363992,
        33363971,
        33363974,
        33363969,
        33358336,
    ),
    (
        32674332,
        32674323,
        33360908,
        33360921,
        33360898,
        33360903,
        33360896,
        33363969,
        33358336,
    ),
    (
        33360904,
        33360911,
        33360908,
        33360921,
        33360898,
        33360903,
        33360896,
        33363969,
        33358336,
    ),
)
# Switches in order of the setting bits. Both choices fund the same
# first payee. One goes through the switch, the other goes directly.
GATES = ((32674326, 32674323), (33358361, 33358338), (33363987, 33363996))
TRAILS = (
    (33358348, 33363987, 33363996, 33363973, 33358338),
    (33358338, 33358343, 33358340, 32670723),
    (33363987, 33363990),
    (32670751, 32670746),
    (32676889, 32676894, 32676893, 32676882, 32674317, 32674318, 32674313, 32674400),
    (32676864, 32674305, 32674310),
)
PAYERS = (32676932, 32677318)
OUTLET = 32677315
SOURCES = [p[0] for p in (*PATHS, *FEEDS)]


@cache
def opening(width, priority, held=False):
    aims = dict(GATES)
    for route in (*PATHS, *FEEDS, *TRAILS[:2], *TRAILS[3:]):
        for u, v in zip(route, route[1:]):
            if u == GATES[0][0]:
                assert physical.chart(u)[1] == v
            else:
                assert aims.setdefault(u, v) == v
    aims[PATHS[0][-1]] = PAYEE
    aims[PAYEE] = 33358365
    assert physical.drain(33358365 // 2)
    for u in PAYERS:
        aims[u] = OUTLET
    assert OUTLET in DRAINS and Q[PAYERS[0]] == 1 and PAYERS[1] not in Q
    vacant = {v for u, v in GATES}
    if held:
        vacant.add(32670725)
    parked = (set(aims) | SITES) - vacant
    assert all(route[-1] not in parked | vacant for route in TRAILS[2:])
    cover = set(aims) | set(aims.values()) | SITES
    for _ in range(width):
        cover |= {v for u in cover for v in physical.chart(u)}
    bare = physical.native_map(cover)
    ids = {2 * h + b: 2 * i + b for i, h in enumerate(bare.names) for b in range(2)}
    stock, hand = np.zeros_like(bare.stock), bare.hand.copy()
    for u in parked:
        stock[ids[u]] = 1
    for u, v in aims.items():
        assert not physical.drain(u // 2)
        hand[ids[u]] = physical.chart(u).index(v)
    order = bare.priority if priority else np.sort(bare.near, axis=1)
    order[order == bare.sink] = -1
    mesh = replace(bare, stock=stock, hand=hand, priority=order)
    return physical.Settlement(mesh).advance(), ids, sorted(parked)


def acquire(width, held=False):
    rosters = [{}, {}]
    cases = {}
    fills = [32670725, 32670748] if held else [None]
    sources = [p[0] for p in FEEDS[3:]] if held else SOURCES
    for r, x, mode, fill in product(range(2), range(2), range(5), fills):
        a, b = divmod(max(mode - 1, 0), 2)
        bank, ids, parked = opening(width, r, held)
        settings = [g[1 - bit] for g, bit in zip(GATES, (x, a, b))]
        setup = [*settings, PAYERS[x]] + ([PAYEE] if mode else [])
        if held:
            setup.append(fill)
        ready, initial = measure(bank, ids, setup, rosters[r])
        assert all(ready.stock[ids[u]] == 1 for u in SITES)
        exposures = {}
        for source in [None, *sources]:
            grants = [] if source is None else [source]
            after, flight = measure(ready, ids, grants, rosters[r])
            assert all(after.stock[ids[u]] == 1 for u in SITES)
            _, probe = measure(after, ids, sorted(SITES), rosters[r])
            exposures[str(source or "blank")] = dict(flight=flight, probe=probe)
        tests = {}
        for u in (
            [] if held else [PAYEE, 33358361, *(route[-2] for route in TRAILS[2:])]
        ):
            _, tests[u] = measure(ready, ids, [u], rosters[r])
        key = f"{r}/{x}/{mode}" + (f"/{fill}" if held else "")
        cases[key] = dict(setup=initial, shots=exposures, standards=tests)
    return dict(
        cases=cases,
        parked=parked,
        rosters=rosters,
        paths=PATHS,
        support=sorted(Q),
        sites=sorted(SITES),
        outlets=sorted(DRAINS),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    parser.add_argument("--held", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification requires assertions.")
    data = acquire(5, args.held)
    assert data == acquire(8, args.held)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    out = HERE / ("held.json.gz" if args.held else "books.json.gz")
    if args.record and not out.exists():
        out.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print("Both physical collars agree for all", len(data["cases"]), "setups.")
