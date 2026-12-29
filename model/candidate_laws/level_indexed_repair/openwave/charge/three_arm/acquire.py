"""Three simultaneous or separated sources on a prepared complete Level 202 sphere."""

from dataclasses import replace
from itertools import permutations
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PI = HERE.parents[2] / "experiments/particle_identification"
OLD = run_path(str(PI / "charge/loop/native.py"))
P = OLD["physical"]
PAY = run_path(str(PI / "propagation/ordinary_front/work/acquire.py"))["pay"]
ARMS = (
    (32670726, 32670723, 33358340, 33358343, 33358336, 33363969, 33360896, 33360903,
     33360898, 32674309, 32674332, 32674323, 32674326, 32674325, 32674330, 32674315, 32674318),
    (32670726, 32670725, 32670748, 32670739, 32676876, 32676879, 32676874, 32676965,
     32676988, 32676979, 32676982, 32676977, 32676936, 32674353, 32674400, 32674313, 32674318),
    (32670726, 32670721, 32676864, 32674305, 32674310, 32674307, 32676868, 32676871,
     32676866, 32676889, 32676894, 32676891, 32676884, 32676887, 32676882, 32674317, 32674318),
)
X, Y = ARMS[0][0], ARMS[0][-1]
DONORS = [p[1] for p in ARMS]


def opening(width, reverse, marks):
    directions = {X: DONORS[0], Y: P.chart(Y)[0]}
    for arm in ARMS:
        for u, v in zip(arm[1:-1], arm[2:]):
            directions[u] = v
    stops = []
    for u in DONORS:
        assert P.chart(u)[(P.chart(u).index(X) + 1) % 3] == directions[u]
        directions[u] = X
    for u in P.chart(Y):
        stops.append(P.chart(u)[(P.chart(u).index(Y) + 1) % 3])
    parked = set(directions)
    assert len(parked) == 47 and parked.isdisjoint(stops)
    for s in stops:
        directions[s] = P.chart(s)[0]
    cover = set(directions)
    for _ in range(width):
        cover |= {v for u in cover for v in P.chart(u)}
    bare = P.native_map(cover)
    ids = {2 * h + lane: 2 * i + lane for i, h in enumerate(bare.names) for lane in (0, 1)}
    stock = np.zeros_like(bare.stock)
    hand = bare.hand.copy()
    mask = np.zeros_like(bare.mask)
    for u in parked:
        stock[ids[u]] = 1
    for u, v in directions.items():
        hand[ids[u]] = P.chart(u).index(v)
    if marks:
        for j, u in enumerate(DONORS):
            mask[ids[u]] = 1 << j
    order = bare.priority if reverse else np.sort(bare.near, axis=1)
    order[order == bare.sink] = -1
    op = replace(bare, stock=stock, hand=hand, mask=mask, priority=order)
    return P.Settlement(op).advance(), ids, sorted(parked), stops


def acquire(width):
    schedules = {"joint": [DONORS], "blank": []}
    for perm in permutations(range(3)):
        schedules["".join(map(str, perm))] = [[DONORS[j]] for j in perm]
    for j, u in enumerate(DONORS):
        schedules["single" + str(j)] = [[u]]
    archive = {}
    for reverse in (False, True):
        roster, panel = {}, {}
        for marks in (False, True):
            ready, ids, parked, stops = opening(width, reverse, marks)
            for name, programme in schedules.items():
                bank = ready
                stages = []
                for batch in programme:
                    bank, stage = OLD["measure"](bank, ids, batch, roster)
                    stages.append(stage)
                assert bank.settled
                prices = {}
                for u in stops:
                    bids = []
                    for n in range(3):
                        grant = {ids[u]: n}
                        child = P.reserve(bank, grant)
                        P.advance_reserved(child, grant, limit=0)
                        t = PAY(child, ids[u])
                        bids.append(None if t is None else [int(t[0]), int(t[1]), *t[2:]])
                    prices[u] = bids
                panel[f"{int(marks)}/{name}"] = dict(stages=stages, bids=prices)
        archive[str(int(reverse))] = dict(roster=roster, shots=panel)
    return dict(arms=ARMS, parked=parked, stops=stops, archive=archive)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    a = acquire(4)
    assert a == acquire(7)
    raw = json.dumps(a, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("44 source, marking and priority settings repeat on collars four and seven.")
