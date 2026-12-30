"""Reconstruct the causal fork in the joint report and bound every native shortcut."""

from collections import Counter, deque
import gzip
from itertools import combinations, permutations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PI = HERE.parents[5]
GEOM = run_path(str(PI / "levels.py"))
A, B = (158, 155, 138, 229, 252, 255), (158, 155, 148, 243, 252, 255)
P, U, V, X, Y, Q = 158, 138, 148, 229, 243, 255
INTERIOR = (U, V, X, Y)
# Physical distance, absolute visit gap, then via both in the two orders.
CROSSINGS = {
    (U, V): (2, 0, 7, 7),
    (U, Y): (3, 1, 7, 9),
    (X, V): (3, 1, 9, 7),
    (X, Y): (2, 0, 7, 7),
}


def distances(level, source, limit=5):
    door = GEOM["door"]
    lengths = {source: 0}
    queue = deque([source])
    while queue:
        u = queue.popleft()
        if lengths[u] == limit:
            continue
        for k in range(3):
            v, back = door(level, u, k)
            assert door(level, v, back) == (u, k)
            if v not in lengths:
                lengths[v] = lengths[u] + 1
                queue.append(v)
    return lengths


def geometry():
    witnesses = [visits for level in (3, 4, 202) for visits in read(level)]
    assert len(witnesses) == 6
    # Removing collector and boundary restrictions can only shorten routes.
    door = GEOM["door"]
    contacts = {}
    for route in (A, B):
        for u, v in zip(route, route[1:]):
            neighbours = [door(202, u, k)[0] for k in range(3)]
            k = neighbours.index(v)
            contacts[u, k] = door(202, u, k)
    for station, first, second in ((155, U, V), (252, Q, Y)):
        rotor = [door(202, station, k)[0] for k in range(3)]
        assert rotor[(rotor.index(first) + 1) % 3] == second
    for level in range(3, 203):
        for (u, k), (v, back) in contacts.items():
            assert door(level, u, k) == (v, back) and door(level, v, back) == (u, k)
            assert not GEOM["drains"](level, u) and not GEOM["drains"](level, v)
        d = {u: distances(level, u) for u in (P, *INTERIOR)}
        assert [d[P][u] for u in A] == [d[P][u] for u in B] == list(range(6))
        for visits in witnesses:
            # P pays on visit one, consuming the first of five available contacts.
            assert visits[P] == 1 and d[P][Q] == visits[Q] == 5
            for i in INTERIOR:
                assert d[P][i] == visits[i] and d[i][Q] == visits[Q] - visits[i]
            for (i, j), expected in CROSSINGS.items():
                assert d[i][j] == d[j][i]
                forward = d[P][i] + d[i][j] + d[j][Q]
                backward = d[P][j] + d[j][i] + d[i][Q]
                assert min(forward, backward) > visits[Q], (level, i, j, forward, backward)
                assert (d[i][j], abs(visits[i] - visits[j]), forward, backward) == expected
    assert door(2, 138, 2)[0] == 389


def read(level):
    data = json.loads(gzip.decompress((HERE / f"level{level}.json.gz").read_bytes()))
    expected = {
        "both": 7,
        "erased source": 6,
        "source held": 2,
        "one unlabelled": 3,
        "other unlabelled": 5,
        "both unlabelled": 1,
        "gate 229": 5,
        "gate 243": 3,
        "gate both": None,
        "one via 138": 3,
        "one via 148": 5,
    }
    assert len(data["rows"]) == 2 * len(expected)
    witnesses = []
    for mode, payload in expected.items():
        for reverse in (0, 1):
            logs = data["rows"][f"{mode}/{reverse}"]
            issues, receipts = [], []
            for name, book in logs.items():
                u = int(name)
                out, inc = data["charts"][name]
                if u == 252 and reverse:
                    inc = inc[::-1]
                cuts = [t for t, _ in book]
                assert cuts == sorted(set(cuts)) and all(1 <= t <= 5 for t in cuts)
                for t, words in book:
                    for w in bytes.fromhex(words):
                        op = w & 7
                        assert op < 6
                        if op < 3:
                            issues.append((t, u, out[op], w >> 3))
                        else:
                            receipts.append((t, inc[op - 3], u, w >> 3))
            assert Counter(issues) == Counter(receipts), (level, mode, reverse, "bilateral books")
            heard = [(t, u, mask) for t, u, v, mask in receipts if v == 255]
            assert heard == ([] if payload is None else [(5, 252, payload)])
            active = {
                route[2]
                for route in (A, B)
                if any(v == route[2] and t == 2 for t, _, v, _ in receipts)
            }
            single = {"source held": {138}, "one via 138": {138}, "one via 148": {148}}
            assert active == single.get(mode, {138, 148})
            if mode == "both":
                expected_issues = [
                    (1, 158, 155, 1),
                    (2, 155, 138, 1),
                    (2, 155, 148, 1),
                    (3, 138, 229, 3),
                    (3, 148, 243, 5),
                    (4, 229, 252, 3),
                    (4, 243, 252, 5),
                    (5, 252, 255, 7),
                    (5, 252, 243, 7),
                ]
                assert Counter(issues) == Counter(expected_issues)
                visits = {P: next(t for t, u, _, _ in issues if u == P)}
                for station, payer, label in (
                    (U, 155, 1), (V, 155, 1), (X, U, 3), (Y, V, 5), (Q, 252, 7)
                ):
                    t, sender, _, mask = next(row for row in receipts if row[2] == station)
                    assert (sender, mask) == (payer, label), (level, reverse, station)
                    visits[station] = t
                witnesses.append(visits)
                for sender, doors in ((155, [U, V]), (252, [Q, Y])):
                    assert [v for _, u, v, _ in issues if u == sender] == doors
                priority = data["charts"]["252"][1][:: (-1 if reverse else 1)]
                assert [u for _, u, v, _ in receipts if v == 252] == [
                    u for u in priority if u in (229, 243)
                ]
            assert [(u, v) for _, u, v, _ in issues if u == 158] == (
                [] if mode == "source held" else [(158, 155)]
            )
    print(
        f"Level {level}: both joint books identify four interior receipts; all 22 controls checked."
    )
    assert len(witnesses) == 2
    return witnesses


def embeddings():
    # Coordinates (time, x); append two zero spatial coordinates for 3+1D.
    def causal(a, b):
        return b[0] - a[0] >= abs(b[1] - a[1])

    for u, v, q, null in (
        ((1, 1), (2, 2), (3, 3), True),
        ((2, 1), (2, -1), (4, 0), False),
    ):
        p = (0, 0)
        assert all(causal(a, b) for a, b in ((p, u), (p, v), (u, q), (v, q)))
        assert (q[0] == abs(q[1])) == null
        assert (causal(u, v) or causal(v, u)) == null


def comparisons(points):
    # Null coordinates u=t+x, v=t-x with y=z=0. Distinct points are required.
    assert len(set(points.values())) == len(points) == 6, "six distinct events"
    return {
        (a, b)
        for a, b in permutations(points, 2)
        if points[a][0] <= points[b][0] and points[a][1] <= points[b][1]
    }


def six_event_order():
    events = {P, *INTERIOR, Q}
    native = {
        pair for route in (A, B)
        for pair in combinations([u for u in route if u in events], 2)
    }
    missing = {frozenset(pair) for pair in CROSSINGS}
    pairs = {frozenset(pair) for pair in combinations((P, *INTERIOR, Q), 2)}
    assert len(native) == 11 and pairs - {frozenset(pair) for pair in native} == missing

    valid = 0
    tried = set()
    for order in permutations(INTERIOR):
        tried.add(order)
        points = {u: (k, 0) for k, u in enumerate((P, *order, Q))}
        realized = comparisons(points)
        assert points[P][0] < points[Q][0] and points[P][1] == points[Q][1]
        preserves = native <= realized
        follows_branches = order.index(U) < order.index(X) and order.index(V) < order.index(Y)
        assert preserves == follows_branches, ("oriented native chains", order)
        if preserves:
            added = realized - native
            assert len(added) == 4 and {frozenset(pair) for pair in added} == missing
            valid += 1
    assert len(tried) == 24 and valid == 6

    faithful = {P: (0, 0), U: (1, 3), X: (2, 4), V: (3, 1), Y: (4, 2), Q: (5, 5)}
    assert comparisons(faithful) == native, "faithful causal comparisons"
    assert all(a < b for a, b in zip(faithful[P], faithful[Q]))  # timelike


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    geometry()
    embeddings()
    six_event_order()
    print(
        "Levels 3 through 202 exclude all four cross-branch influences. "
        "Six of 24 null orders preserve the native chains; each adds four comparisons."
    )
