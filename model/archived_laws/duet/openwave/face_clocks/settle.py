"""Integer support, free settlement and record delivery for both face-5 openings."""

from collections import Counter, deque
from copy import deepcopy
from fractions import Fraction
from itertools import product
from math import pi

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave.calorimeter.flight import apparatus
from model.candidate_laws.duet.quantum.instrument import Branch, event

FACE = (0, 1, 5, 6, 15)
SETTINGS = [
    (law.Opportunity(kind, i, bit), Fraction(str(p)) / (count * choices))
    for (kind, count, choices), p in zip(
        (("load", 30, 2), ("face", 12, 5), ("reserve", 30, 2)),
        law.OFFER_WEIGHTS,
        strict=True,
    )
    for i, bit in product(range(count), range(choices))
]
assert len(SETTINGS) == 180 and sum(p for _, p in SETTINGS) == 1


def key(sim):
    return sim.load.tobytes(), sim.reserve2.tobytes(), sim.electric.tobytes()


def unpack(k):
    return tuple(np.frombuffer(s, dtype=int) for s in k)


def opening(sign, source):
    graph, adj, diameter = apparatus()
    loads = np.ones(20, int)
    loads[0] += sign
    loads[[1, 4, 15, source]] -= sign
    sim = law.ExponentialRepair(loads, *graph)
    assert source in (12, 16) and sim.face_homes[5] == FACE
    sim.reserve2[:] = 6
    sim.reserve2[[0, 6]] = 7
    sim.energy2 = sim.total()
    sim.hands[:] = np.eye(5)[4]
    sim.hands[0] = np.eye(5)[0]
    sim.check()
    sim.budget_check()
    return sim, adj, diameter


def preparation(sim, sign, source):
    """First joint approval touching 0 or 6. All earlier refusals are retained."""
    rates = [
        sim.readiness_amplitudes(sim.store_levels(h))[0][0 if h == 0 else 4]
        for h in range(20)
    ]
    moving = event(sim, (0, 6), int(sign < 0))
    denom = 0.0
    for op, weight in SETTINGS:
        actors = sim.actors(op)
        if {0, 6}.intersection(actors):
            denom += float(weight) * np.prod([rates[h] for h in actors])
        else:
            other = deepcopy(sim)
            other.apply(op)
            assert key(other) == key(sim)
    launch = 0.0
    u = law.pulse(0, -sign * pi / 6)
    for work in range(3):
        cur = deepcopy(sim)
        labels = (0, 0, work, 4)
        move, replies = cur.compare(moving, Branch(labels))
        assert (
            move["outcome"] == "odd" and move["port"] == 0 and replies[-1]["home"] == 0
        )
        launch += np.prod(
            [r["probabilities"][j] for r, j in zip(replies, labels, strict=True)]
        )
        assert abs(cur.hands[0, 4]) > 1 - 1e-12
        assert abs(np.vdot(cur.hands[6], u[:, 0])) > 1 - 1e-12
        assert (cur.reserve2 == 6).all() and cur.load[6] == 1 + sign
    launch *= float(next(weight for op, weight in SETTINGS if op == moving)) / denom

    exits = Counter()
    touched = marked = Fraction(0)
    for op, weight in SETTINGS:
        actors = cur.actors(op)
        next_state = deepcopy(cur)
        row = next_state.apply(op)
        if 6 in actors:
            touched += weight
        if op.kind == "face" and op.index == 5:
            assert actors == FACE and row["outcome"] == "stable"
            marked += weight
            # Both waits and ready answers are allowed at this marker.
            for bits in product(range(2), repeat=5):
                record, _ = deepcopy(cur).compare(op, Branch(bits))
                assert record["before"] == record["after"]
        if key(cur) != key(next_state):
            assert op.kind == "load" and 6 in actors and weight == Fraction(13, 1200)
            if row["outcome"] == "strict":
                assert actors in ((6, 15), (6, 16))
                exits[actors[1]] += 1
            else:
                assert row["outcome"] == "odd" and actors == (0, 6)
                assert key(next_state) == key(sim)
                exits[0] += 1
        elif op.kind == "load" and 6 in actors:
            if actors == (0, 6):
                assert op == moving and row["outcome"] == "odd"
            else:
                assert (
                    actors == (6, 16)
                    and source == 12
                    and row["outcome"] == "insufficient_reserve"
                )
    assert exits == ({0: 1, 15: 2, 16: 2} if source == 16 else {0: 1, 15: 2})
    assert marked / touched == Fraction(5, 33)
    return key(cur), dict(
        launch=float(launch),
        marker_given_launch=str(marked / touched),
        exit_settings=dict(exits),
    )


def panel(sign, source):
    sim, adj, diameter = opening(sign, source)
    start = key(sim)
    arrival, details = preparation(sim, sign, source)
    transient = {start}
    queue = deque([start])
    immediate = set()
    terminal = set()
    blank = 0
    while queue:
        state = queue.popleft()
        load, q, e = unpack(state)
        assert np.max(abs(sim.cycles.T @ e)) <= 1
        if not e.any():
            assert np.array_equal(load, sim.initial) and q.sum() == 122
            blank += 1
        else:
            assert e @ e == 1 and (q == 6).all()
        # Every face has five edges, so none can release at this cut.
        for op, _ in SETTINGS:
            if op.kind == "face":
                continue
            sim.load[:], sim.reserve2[:], sim.electric[:] = load, q, e
            row = sim.apply(op)
            # Once 6 loses the launch sign, restoration before a strict
            # cancellation requires this same directed setting.
            if load[6] != 1 + sign and sim.load[6] == 1 + sign:
                assert op == event(sim, (0, 6), int(sign < 0))
                assert row["outcome"] == "odd" and not e.any()
            if row["outcome"] == "strict":
                assert max(abs(sim.cycles.T @ sim.electric)) <= 2
                assert (
                    set(sim.load - 1) == {0, -sign}
                    and np.count_nonzero(sim.load - 1) == 3
                )
                if key(sim) not in terminal:
                    assert law.sphere._consent(sim.load, np.array(adj).T, diameter) == (
                        1 if sign > 0 else 2
                    )
                immediate.add(state)
                terminal.add(key(sim))
            elif row["before"] != row["after"]:
                if e.any():
                    # No turn except a direct refund can move a sign here.
                    assert row["outcome"] == "odd" and not sim.electric.any()
                else:
                    assert row["outcome"] in ("transferred", "odd")
                after = key(sim)
                if after not in transient:
                    queue.append(after)
                    transient.add(after)

    # Every transient ledger admits a strict repair in one offer.
    assert immediate == transient and arrival in transient
    assert blank == 210 and len(transient) == 221
    assert len(terminal) == (440 if source == 16 else 438)

    # All predecessor lists are delivered by previous-version neighbour union.
    journal = [1 << i for i in range(20)]
    for _ in range(diameter):
        assert set(journal) != {(1 << 20) - 1}
        journal = [
            m | journal[i] | journal[j] | journal[k]
            for m, (i, j, k) in zip(journal, adj, strict=True)
        ]
    assert set(journal) == {(1 << 20) - 1}
    return dict(
        **details,
        blank=blank,
        away=len(transient) - blank,
        can_cancel=len(immediate),
        terminal=len(terminal),
        delivery_rounds=diameter,
    )


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for s in (1, -1):
        left = opening(s, 16)[0]
        right = opening(s, 12)[0]
        assert np.flatnonzero(left.load != right.load).tolist() == [12, 16]
        assert left.total() == right.total() and left.load.sum() == right.load.sum()
        assert key(left)[1:] == key(right)[1:]
        assert np.array_equal(left.hands, right.hands)
        # Quiet turns on spectators cannot leave the upper sector.
        for port, bit in product(set(left.mesh.port), (0, 1)):
            turn = law.pulse(port, (2 * bit - 1) * pi / 6)
            assert np.max(abs(turn @ law.DOUBLET - law.DOUBLET @ turn)) < 1e-12
    report = {}
    for source in (16, 12):
        plus = panel(1, source)
        minus = panel(-1, source)
        assert abs(plus["launch"] - minus["launch"]) < 1e-12
        assert {**plus, "launch": 0} == {**minus, "launch": 0}
        report[source] = plus
    assert abs(report[16]["launch"] - report[12]["launch"]) < 1e-12
    return report


if __name__ == "__main__":
    print(verify())
