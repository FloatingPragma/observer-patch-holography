"""Two receipts of one face release with an outside comparison of retained prices."""

from copy import deepcopy
from fractions import Fraction
import json
from math import exp
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..quantum.instrument import Branch, event
from ..receipts import same
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")


def accept(sim, op):
    homes = sim.actors(op)
    row, answers = sim.compare(op, Branch([0] * len(homes)))
    assert all(a["answer"] == "ready" for a in answers[: len(homes)])
    return row


def send(sim, i, j):
    op = event(sim, tuple(sorted((i, j))), int(i > j), "reserve")
    row = accept(sim, op)
    return row["outcome"] == "transferred"


def release(sim, i):
    assert np.all(sim.reserve2 == 6)
    face = sim.face_homes[0]
    contrast = int(sim.cycles[:, 0] @ sim.electric)
    assert abs(contrast) == 3
    rec = accept(sim, law.Opportunity("face", 0, face.index(i)))
    assert rec["outcome"] == "released" and sim.reserve2[i] == 8
    assert sim.reserve2.sum() == 122
    return contrast


def examples():
    loads = np.ones(20, int)
    loads[[0, 3]] = 0
    loads[[1, 10]] = 2
    sim = law.ExponentialRepair(loads, *law.graph())
    sim.hands[:] = np.eye(5)[4]
    sim.reserve2.fill(6)
    sim.reserve2[[3, 4]] = 7
    sim.energy2 = sim.total()
    sim.check()
    assert accept(sim, event(sim, (0, 1), 0))["outcome"] == "strict"
    assert accept(sim, event(sim, (3, 4), 1))["outcome"] == "odd"
    assert send(sim, 1, 0) and send(sim, 0, 4)
    assert accept(sim, event(sim, (0, 4), 0))["outcome"] == "odd"
    plus = deepcopy(sim)
    assert release(sim, 0) == 3
    assert send(sim, 0, 4)
    assert accept(sim, event(sim, (0, 4), 1))["outcome"] == "odd"
    assert int(sim.cycles[:, 0] @ sim.electric) == -3
    return plus, sim


def routes(sim):
    ring = set(sim.face_homes[0])
    assert ring == set(range(5))

    def neighbors(i):
        return {int(a + b - i) for a, b in sim.mesh.pair if i in (a, b)}

    for i in sorted(ring):
        (k,) = neighbors(i) - ring
        for j in sorted(neighbors(i) & ring):
            (peer,) = neighbors(j) - ring
            homes = {i, j, k, peer}
            assert len(homes) == 4
            (face,) = [n for n, f in enumerate(sim.face_homes) if homes <= set(f)]
            assert touch(sim, homes) == Fraction(7, 20)
            assert touch(sim, {k, peer}) == Fraction(61, 240)
            yield i, j, k, peer, face


def check_split(sim, route):
    i, j, k, peer, face = route
    opened = deepcopy(sim)
    sign = release(opened, i)
    direct = (i, k)
    relay = (i, j)
    out = (j, peer)
    for word in ((direct, relay, out), (relay, direct, out), (relay, out, direct)):
        active = deepcopy(opened)
        prices = []
        for a, b in word:
            assert active.reserve2[b] == 6
            prices.append(int(active.reserve2[a] + 6))
            assert send(active, a, b)
            assert active.reserve2[b] == 7
        assert sum(prices) == 40
        assert active.reserve2[[i, j, k, peer]].tolist() == [6, 6, 7, 7]
        # The common incoming report is available even if every participant waits.
        op = law.Opportunity("face", face, 0)

        def retained(probe):
            rec, _ = probe.compare(op, Branch([1] * 5))
            members = probe.actors(op)
            return all(
                rec["before"]["reserve2"][members.index(h)] == 7 for h in (k, peer)
            )

        assert retained(deepcopy(active))
        assert send(active, k, i)
        assert not retained(active)
    single = deepcopy(opened)
    single.reserve2[i] = 7
    single.energy2 = single.total()
    assert send(single, i, k) and not send(single, i, j)
    return sign


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    assert law.OFFER_WEIGHTS == (0.65, 0.25, 0.10) and law.BETA == 1 / 16
    a, b = examples()
    cases = list(routes(a))
    assert len(cases) == 10
    for route in cases:
        assert (check_split(a, route), check_split(b, route)) == (3, -3)
    # Six order and relay choices for each known payee.
    weight = 6 * Fraction(1, 210) ** 3
    shared = Fraction(1, 48) / Fraction(61, 240)
    released = float(weight) * exp(-20 / 16)
    retained = released * float(shared)
    assert retained > 1.52e-8
    return dict(
        routes=[list(row) for row in cases],
        contrasts=[3, -3],
        native_sequences=60,
        delivery_lower=released,
        retention_lower=retained,
    )


def verify():
    data = collect()
    if not same(data, json.loads(RECEIPT.read_text())):
        raise ValueError("Split release receipt changed")
    return data


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
