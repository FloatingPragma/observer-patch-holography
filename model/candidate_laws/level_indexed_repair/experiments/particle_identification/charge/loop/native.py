"""Two simultaneous intakes or two separated launches on one physical hexagon."""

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
sys.path.insert(0, str(HERE.parent / "return"))
from run import FEEDS, PATHS, Q, SITES, DRAINS, physical, measure  # noqa: E402

LEFT, RIGHT = FEEDS[3:6], FEEDS[6:]
X, Y = 32670726, 32670751
ARMS = ((X, 32670723, 32670744, Y), (X, 32670725, 32670748, Y))
STOP = (32670746, 32670739)
TASK = (32670741, 32670742)
GATES = ((32676866, 32670725, X), (33358336, 32670721, X))


@cache
def opening(width, reverse, marks):
    directions = {}
    for route in (
        *LEFT,
        *RIGHT,
        *GATES,
        ARMS[0],
        ARMS[1][2:],
        (Y, STOP[0]),
        *zip(STOP, TASK),
    ):
        for u, v in zip(route, route[1:]):
            assert directions.setdefault(u, v) == v
    # A first issue on the occupied lead and at each fork turns these hands.
    for u, target in (
        (X, 32670725),
        (32670725, 32670748),
        (Y, 32670748),
        (32670748, STOP[1]),
    ):
        doors = physical.chart(u)
        assert doors[(doors.index(directions[u]) + 1) % 3] == target
    parked = SITES | (set(directions) - set(STOP))
    assert not parked.intersection((*STOP, *TASK))
    cover = parked | set(STOP) | set(TASK)
    for _ in range(width):
        cover |= {v for u in cover for v in physical.chart(u)}
    bare = physical.native_map(cover)
    ids = {2 * h + b: 2 * i + b for i, h in enumerate(bare.names) for b in (0, 1)}
    stock = np.zeros_like(bare.stock)
    hand, mask = bare.hand.copy(), bare.mask.copy()
    for u in parked:
        stock[ids[u]] = 1
    for u, v in directions.items():
        hand[ids[u]] = physical.chart(u).index(v)
    if marks:
        mask[ids[GATES[0][0]]] = 1
        mask[ids[GATES[1][0]]] = 2
    if marks == 2:
        mask[ids[32670748]] = 4
    order = bare.priority if reverse else np.sort(bare.near, axis=1)
    order[order == bare.sink] = -1
    mesh = replace(bare, stock=stock, hand=hand, mask=mask, priority=order)
    return physical.Settlement(mesh).advance(), ids, sorted(parked)


def acquire(width, within=False):
    shots = {}
    rosters = [{}, {}]
    menu = {
        "blank": [],
        "deposit": [list(STOP)],
        "first": [[STOP[0]]],
        "last": [[STOP[1]]],
    }
    for lead in (*LEFT, *RIGHT):
        menu[str(lead[0])] = [[lead[0]]]
    for left, right in product(LEFT, RIGHT):
        u, v = left[0], right[0]
        menu[f"{u}/{v}/joint"] = [[u, v]]
        menu[f"{u}/{v}/LR"] = [[u], [v]]
        menu[f"{u}/{v}/RL"] = [[v], [u]]
    settings = product((0, 1), range(3))
    if within:
        leads = [
            sorted({u for path in group for u in path} | {gate[1]})
            for group, gate in zip((LEFT, RIGHT), GATES)
        ]
        menu = {"blank": [], **{f"{u}/{v}": [[u, v]] for u, v in product(*leads)}}
        settings = [(0, 0)]
    for r, marks in settings:
        ready, ids, parked = opening(width, r, marks)
        cases = {}
        for name, batches in menu.items():
            bank = ready
            stages = []
            for grants in batches:
                bank, stage = measure(bank, ids, grants, rosters[r])
                stages.append(stage)
            bank, task = measure(bank, ids, list(STOP), rosters[r])
            assert all(bank.stock[ids[u]] == 1 for u in SITES)
            _, probe = measure(bank, ids, sorted(SITES), rosters[r])
            cases[name] = dict(stages=stages, task=task, probe=probe)
        shots[f"{r}/{marks}"] = cases
    return dict(
        shots=shots,
        rosters=rosters,
        sites=sorted(SITES),
        outlets=sorted(DRAINS),
        parked=parked,
        support=sorted(Q),
        paths=PATHS,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    parser.add_argument("--within", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    data = acquire(5, args.within)
    assert data == acquire(8, args.within)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / ("within.json.gz" if args.within else "books.json.gz")
    if args.record and not file.exists():
        file.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(sum(map(len, data["shots"].values())), "identical trials on both collars.")
