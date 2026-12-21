"""Read local prices, holder marks and the terminal tag. No hidden probabilities."""

from collections import Counter
from functools import cache
import gzip
from hashlib import sha256
import json
from math import exp, pi, sqrt

import numpy as np
from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave.calorimeter import flight

from . import release

PIN = "51a5341fe71fb5692364d3fcdd23fd356099f3ae38a589101501cf1bb7c910cc"
BETA = 1 / 16
STEP = exp(-BETA / 2)


def books():
    raw = gzip.decompress(release.PATH.read_bytes())
    assert sha256(raw).hexdigest() == PIN
    runs = json.loads(raw)
    assert len(runs) == release.N
    return runs


@cache
def apparatus():
    graph = flight.apparatus()[0]
    law0 = law.ExponentialRepair(np.ones(20, int), *graph)
    return (
        [tuple(pair) for pair in law0.mesh.pair.tolist()],
        law0.face_homes,
        law0.mesh.port.tolist(),
    )


@cache
def mix(port, direction):
    u = law.pulse(port, direction * pi / 6)
    assert np.max(abs(u[:3, 3:])) < 1e-12
    return u[:3, :3]


@cache
def wait(price):
    p = exp(-BETA * price / 2)
    return sqrt((1 - p * exp(BETA)) / (1 - p))


def track(run, counts, sharp, follow):
    sign, rows, after = run
    pairs, faces, ports = apparatus()
    assert sign in (-1, 1)
    h = 0
    other = 1
    upper = set(range(1, 20))
    moves = 0
    own = []
    for idx, row in enumerate(rows):
        kind, k, choice, mask, outcome, before, paid = row[:7]
        homes = (faces if kind == 1 else pairs)[k]
        reply = flight.OUT[outcome]
        assert len(homes) == len(before) == len(paid)
        assert (reply == "waiting") == (mask + 1 != 1 << len(homes))
        assert other in upper and h not in upper
        for j, actor in enumerate(homes):
            if actor in upper:
                sharp[before[j], (mask >> j) & 1] += 1
        if h in homes:
            j = homes.index(h)
            ready = (mask >> j) & 1
            active = reply in ("strict", "odd")
            if active:
                assert kind == 0 and ready and j < 2
                turn = (ports[k], (2 * choice - 1) * (1 - 2 * j))
            else:
                assert kind != 0 or reply in ("waiting", "insufficient_reserve")
                turn = None
            own.append((h, ready, before[j], turn))
        if reply == "odd" and len(row) > 7:
            assert len(row) == 9 and (h in homes) != (other in homes)
            old = h if h in homes else other
            new = sum(homes) - old
            upper.discard(new)
            upper.discard(old)
            if row[-1] == 4:
                upper.add(old)
            if old == h:
                moves += 1
                h = new
                assert turn[1] == -sign
            else:
                other = new
                upper.add(new)
        elif reply == "strict":
            assert idx == len(rows) - 1 and homes == (0, 1) and (h, other) == homes
            assert len(row) == 11 and row[-1] in (0, 1, 2, 3)
            assert sum(paid) - sum(before) == 2
            assert paid == [before[1] + 1, before[0] + 1]
    assert flight.OUT[rows[-1][4]] == "strict"
    pending = {0, 1}
    for row in after:
        kind, k, _, mask, _, before, _ = row[:7]
        homes = (faces if kind == 1 else pairs)[k]
        for actor in pending.intersection(homes):
            j = homes.index(actor)
            assert before[j] == rows[-1][6][actor]
            follow[actor, rows[-1][actor - 2], before[j], (mask >> j) & 1] += 1
        pending.difference_update(homes)
    assert not pending
    counts.update(
        trials=1,
        offers=len(rows),
        followup=len(after),
        moves=moves,
        travelled=int(moves > 0),
        questions=len(own),
        ticks=sum(e[1] for e in own),
        away=sum(e[1] for e in own if e[0] != 0),
        turns=sum(e[3] is not None for e in own),
        mixed=int(any(e[3] and e[3][0] != 1 for e in own)),
    )
    return own, rows[-1][-1] % 3, sign, moves


def observations():
    counts, sharp, follow = Counter(), Counter(), Counter()
    stream = []
    for i, run in enumerate(books()):
        assert run[0] == 1 - 2 * (i % 2)
        stream.append(track(run, counts, sharp, follow))
    return stream, counts, sharp, follow
