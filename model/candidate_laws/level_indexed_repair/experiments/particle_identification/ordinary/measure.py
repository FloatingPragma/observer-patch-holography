"""Read a finite contact cone of the ordinary, fully funded Level 202 opening."""

from collections import Counter
from dataclasses import replace
from functools import cache
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from sphere202 import neighbours, opposite_side
from engine import Settlement
from opening import Opening, prepare

LEVEL = 202
DRAIN = 653
SOURCE = 651
READER = 697
HALVES = 18
EXPECTED = ((650, 699), (650, 650), (699, 699))
CONTROL_STOCK = 31


@cache
def collar(radius, reverse):
    distance = {DRAIN: 0}
    frontier = {DRAIN}
    for d in range(1, radius + 1):
        frontier = {v for h in frontier for v in neighbours(h)} - distance.keys()
        distance.update(dict.fromkeys(frontier, d))
    # Ada and Bea are supplied to the public implementation under their physical
    # addresses. Neither can reach the measured region in this prefix.
    bea_home = neighbours(0)[1]
    assert bea_home not in distance and 0 not in distance
    names = sorted({0, bea_home, *distance})
    ix = {h: i for i, h in enumerate(names)}
    sink = 2 * len(names)
    edges = np.full((sink + 1, 3), sink, dtype=np.int32)
    working = np.zeros(sink + 1, dtype=bool)
    for j, h in enumerate(names):
        if h % 257 == 139:
            continue
        for lane in range(2):
            u = 2 * j + lane
            working[u] = True
            for k, v in enumerate(neighbours(h)):
                if v in ix and v % 257 != 139:
                    edges[u, k] = 2 * ix[v] + 1 - lane
                target, back = opposite_side(LEVEL, h, k)
                assert opposite_side(LEVEL, target, back) == (h, k)
    pri = np.sort(edges, axis=1)
    pri[pri == sink] = -1
    if reverse:
        pri = np.sort(pri, axis=1)[:, ::-1].copy()
    mesh = Opening(
        LEVEL,
        1,
        0,
        names,
        [],
        2 * ix[bea_home] + 1,
        edges,
        sink,
        working.astype(np.int32),
        np.zeros(sink + 1, np.int32),
        working,
        np.zeros(sink + 1, np.uint8),
        pri,
        None,
    )
    return mesh, ix, distance


@cache
def initial(seed, radius, reverse):
    mesh, ix, _ = collar(radius, reverse)
    # Each physical register is earlier than 8,200 in NumPy's canonical array
    # draw. No assumption about random access to far-side hand indices.
    physical = np.random.default_rng(seed).integers(
        3, size=2 * max(ix) + 2, dtype=np.int32
    )
    slots = [2 * h + lane for h in mesh.names for lane in (0, 1)]
    hands = np.r_[physical[slots], np.int32(0)]
    return replace(mesh, seed=seed, hand=hands)


def take(
    seed,
    side,
    *,
    radius=22,
    reverse=False,
    stock=4,
    trace=False,
    apparatus=None,
    relay_delta=0,
):
    mesh = initial(seed, radius, reverse)
    _, ix, _ = collar(radius, reverse)
    src, rx = 2 * ix[SOURCE], 2 * ix[READER]
    hand = mesh.hand.copy()
    hand[src] = side
    if apparatus is not None:
        hand[2 * ix[650] + 1], hand[rx] = apparatus
    loads = stock * mesh.active.astype(np.int32)
    if relay_delta:
        assert relay_delta in (-1, 1) and collar(radius, reverse)[2][352] == 21
        loads[2 * ix[650] + 1] += relay_delta
        loads[2 * ix[352]] -= relay_delta
    opening = replace(mesh, hand=hand, stock=loads)
    bank = Settlement(opening)
    watched = [src, rx, *mesh.near[src]]
    visits = []
    if trace:
        for t in range(HALVES):
            old = bank.sent[src].copy()
            bank.advance(limit=1)
            if t % 2 == 0:
                visits.append(
                    dict(
                        clock=int(bank.credit[src]),
                        sides=(bank.sent[src] - old).tolist(),
                    )
                )
    else:
        bank.advance(limit=HALVES)
    words = bank.words(rx)
    incoming = [int(mesh.priority[rx, (w & 7) - 3]) for w in words if (w & 7) >= 3]
    payers = [mesh.names[u // 2] for u in incoming]
    assert all(u % 2 == 1 for u in incoming)
    code = tuple(payers[i - 1] if len(payers) >= i else None for i in (15, 23))
    if not trace:
        return code, payers

    def role(u):
        return f"{mesh.names[u // 2]},{u % 2}"

    return dict(
        actualOpeningHand=int(mesh.hand[src]),
        setting=side,
        receiverPayers=payers,
        code=code,
        visits=visits,
        books={role(u): bank.words(u).tobytes().hex() for u in watched},
        priority={
            role(u): [role(v) for v in mesh.priority[u] if v >= 0] for u in watched
        },
    )


def seed_test(seed, **options):
    data = [take(seed, i, **options) for i in range(3)]
    return [code for code, _ in data], [rows for _, rows in data]


def check_geometry():
    mesh, ix, dist = collar(22, False)
    assert dist[READER] == dist[SOURCE] == 2
    assert READER not in neighbours(SOURCE)
    assert set(neighbours(READER)) & set(neighbours(SOURCE)) == {650}
    # The five protected source sites lie outside the cone. The inactive residue
    # and reception priority inside it are therefore exactly the full recipe.
    placement = np.random.default_rng(1)
    faces = placement.choice(20, 5, replace=False)
    fractions = placement.random(5)
    protected = []
    for face, fraction in zip(faces, fractions, strict=True):
        num, den = float(fraction).as_integer_ratio()
        protected.append(int(face) * 4**LEVEL + num * 4**LEVEL // den)
    assert not set(protected) & ix.keys()
    for level in (1, 3, 5):
        test = prepare(level)
        expected = np.random.default_rng(1477).integers(
            3, size=test.sink + 1, dtype=np.int32
        )
        assert np.array_equal(test.hand, expected)
        # Check the bounded-length prefix matches the larger full array draw.
        assert np.array_equal(
            expected[:31],
            np.random.default_rng(1477).integers(3, size=31, dtype=np.int32),
        )
    return dict(
        homesInRadius=len(dist),
        highestPhysicalHome=max(ix),
        readerDistanceFromCentre=dist[READER],
        sourceDistanceFromCentre=dist[SOURCE],
        commonNeighbour=650,
        protectedSourceHomes=list(map(str, protected)),
    )


def run():
    geometry = check_geometry()
    panels = {}
    for seed in (1477, 1499):
        data = [take(seed, i, trace=True) for i in range(3)]
        assert tuple(tuple(x["code"]) for x in data) == EXPECTED
        assert all(
            take(seed, i, radius=23, trace=True) == row for i, row in enumerate(data)
        )
        assert len({tuple(x["visits"][4]["sides"]) for x in data}) == 3
        assert all(x["visits"][:4] == data[0]["visits"][:4] for x in data)
        panels[str(seed)] = data
    held = {}
    for seed in range(64):
        codes, payers = seed_test(seed)
        common = min(map(len, payers))
        held[str(seed)] = dict(
            codes=codes,
            shortestBook=common,
            distinguishablePrefixes=len({tuple(row[:common]) for row in payers}),
        )
    control, books = seed_test(1477, stock=CONTROL_STOCK)
    assert books[0] == books[1] == books[2]
    reverse, _ = seed_test(1477, reverse=True)
    summary = dict(
        completePredictions=sum(tuple(v["codes"]) == EXPECTED for v in held.values()),
        fullDistinctions=sum(len(set(v["codes"])) == 3 for v in held.values()),
        individuallyCorrect=sum(
            x == y for v in held.values() for x, y in zip(v["codes"], EXPECTED)
        ),
        missing=sum(None in x for v in held.values() for x in v["codes"]),
        fullBookDistinctions=sorted(
            Counter(v["distinguishablePrefixes"] for v in held.values()).items()
        ),
    )
    return dict(
        geometry=geometry,
        calibration=panels,
        held=held,
        summary=summary,
        highStock31=control,
        reversedPriority=reverse,
    )


if __name__ == "__main__":
    result = run()
    target = HERE / "records.json"
    data = json.dumps(result, indent=2) + "\n"
    if sys.argv[1:] == ["--write"]:
        target.write_text(data)
    else:
        assert target.read_text() == data
    print(json.dumps(result["summary"]))
