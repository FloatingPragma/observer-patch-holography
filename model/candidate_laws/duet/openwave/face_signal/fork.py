"""Two disjoint face releases after a matched two-pair preparation, Duet L0."""

from copy import deepcopy
from itertools import pairwise
import json
from math import exp
from pathlib import Path
import sys
import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave.calorimeter.flight import apparatus
from model.candidate_laws.duet.openwave.loop import move
from model.candidate_laws.duet.openwave.release import touch
from model.candidate_laws.duet.quantum.instrument import Branch, event
from model.candidate_laws.duet.receipts import same

OUT = Path(__file__).with_suffix(".json")
CHILD = {1: 19, 10: 8}


def face(f, pay=0):
    return law.Opportunity("face", f, pay)


def read(sim):
    return dict(
        field=int(sim.electric @ sim.electric),
        contrasts=(sim.electric @ sim.cycles).tolist(),
        arrows=[
            [int(x), int(y)] if v > 0 else [int(y), int(x)]
            for (x, y), v in zip(sim.mesh.pair, sim.electric, strict=True)
            if v
        ],
        spare_halves=int((sim.reserve2 - 6).sum()),
    )


def prepare(reverse):
    load = np.ones(20, int)
    load[17], load[5] = 0, 2
    load[9], load[3] = (2, 0) if reverse else (0, 2)
    sim = law.ExponentialRepair(load, *apparatus()[0])
    sim.hands[:] = np.eye(5)[4]
    sim.reserve2[:] = 6
    sim.reserve2[17] = 10
    sim.reserve2[[7, 4, 0, 1]] = 7
    sim.energy2 = sim.total()
    assert sim.energy2 == 136
    records = []

    def ask(op, outcome):
        branch = {
            "odd": (0, 0, 2, 4),
            "strict": (0, 0, 2, 2, 4, 4),
            "transferred": (0, 0),
        }
        assert not set(CHILD.values()).intersection(sim.actors(op))
        r, _ = sim.compare(op, Branch(branch[outcome]))
        assert r["outcome"] == outcome
        assert max(abs(sim.hands[:, :3]).ravel()) < 1e-12
        records.append(r)

    for a, b in pairwise([17, 7, 4, 0, 1, 5]):
        ask(move(sim, a, b, -1), "strict" if b == 5 else "odd")
    for a, b in [(1, 2), (5, 1), (1, 2), (2, 9)]:
        ask(event(sim, sorted((a, b)), int(a > b), "reserve"), "transferred")
    ask(move(sim, 9, 2, 1 if reverse else -1), "odd")
    assert np.all(sim.reserve2 == 6)
    before = read(sim)
    assert max(map(abs, before["contrasts"])) <= 2
    ask(event(sim, (2, 3), 0), "strict")
    assert np.all(sim.load == 1)
    assert sim.reserve2.tolist() == [6 + int(i in (2, 3)) for i in range(20)]
    for f in CHILD:
        r, _ = sim.compare(face(f), Branch((0,) * 5))
        assert r["outcome"] == "stable"
        records.append(r)
    return sim, dict(records=records, before=before, triggered=read(sim))


def active(sim):
    return set(np.flatnonzero(abs(sim.cycles.T @ sim.electric) > 2))


def check_fork(sim):
    assert active(sim) == {0}
    assert set(sim.face_homes[1]).isdisjoint(sim.face_homes[10])
    assert [set(sim.face_homes[f]) & set((2, 3)) for f in CHILD] == [{2}, {3}]
    # The two child incidence sets exchange under a graph reflection.
    perm = list(range(20))
    for a, b in [
        (1, 4),
        (2, 3),
        (5, 7),
        (9, 8),
        (19, 17),
        (15, 16),
        (10, 11),
        (14, 12),
    ]:
        perm[a], perm[b] = b, a
    for f in (0, 1, 10):
        assert sorted(perm[i] for i in sim.face_homes[f]) == list(
            sim.face_homes[0 if f == 0 else 11 - f]
        )
    edges = {tuple(a) for a in sim.mesh.pair}
    assert {tuple(sorted([perm[i], perm[j]])) for i, j in edges} == edges
    assert np.array_equal(sim.reserve2[perm], sim.reserve2)
    states = {}
    for a, b in [(1, 10), (10, 1)]:
        trial = deepcopy(sim)
        steps = []
        for f, h, pending in (
            (0, 0, {1, 10}),
            (a, CHILD[a], {b}),
            (b, CHILD[b], set()),
        ):
            index = trial.face_homes[f].index(h)
            start = trial.reserve2[h]
            r, _ = trial.compare(face(f, index), Branch((0,) * 5))
            assert r["outcome"] == "released" and trial.reserve2[h] == start + 2
            assert active(trial) == pending
            steps.append(read(trial))
        assert [z["field"] for z in steps] == [6, 5, 4]
        assert steps[-1]["spare_halves"] == 8
        states[str(a)] = steps
    assert states["1"][-1] == states["10"][-1]
    return states


def timing(sim):
    d = exp(-law.BETA * (3 - law.GAMMA))
    face_rate = law.OFFER_WEIGHTS[1] / 12
    home_rate = float(touch(sim, {8}))
    assert home_rate == float(touch(sim, {19}))
    results = {}
    for ticks in (False, True):
        # Before root release, listener marks and root successes are disjoint.
        hi = face_rate * d**5
        lo = hi * exp(-law.BETA)
        fast = home_rate * (d if ticks else 1.0)
        slow = fast * (exp(-law.BETA) if ticks else 1.0)
        # Number of listener marks before release (support starts at zero).
        pmin = lo / (lo + fast)
        pmax = hi / (hi + slow)
        # Remaining marks through child release (support starts at one).
        qmax = face_rate / home_rate * d ** (4 if ticks else 5)
        qmin = qmax * exp(-3 * law.BETA)

        def summary(p, q):
            return dict(
                root=p,
                child=q,
                mean=(1 - p) / p + 1 / q,
                first=p * q,
                cdf={
                    str(n): sum(
                        p * (1 - p) ** k * (1 - (1 - q) ** (n - k)) for k in range(n)
                    )
                    for n in (1, 5, 10, 20, 40)
                },
            )

        assert pmax * qmax < qmin
        results["ticks" if ticks else "questions"] = dict(
            fast=summary(pmax, qmax), slow=summary(pmin, qmin)
        )
    # First post-release face 0 question is a shared cut. A specified
    # child goes first and the cut precedes the other child.
    results["one_only_lower_each"] = (
        d**5 * exp(-2 * law.BETA) / (1 + 2 * d**5) / (1 + d**5)
    )
    return results


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    sim, data = prepare(False)
    ctrl, negative = prepare(True)
    assert active(ctrl) == set()
    assert read(sim)["field"] == read(ctrl)["field"] == 7
    return dict(
        opening=data, control=negative, orders=check_fork(sim), timing=timing(sim)
    )


def verify():
    result = collect()
    assert same(result, json.loads(OUT.read_text()))
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        result = collect()
        OUT.write_text(json.dumps(result, indent=2) + "\n")
    else:
        result = verify()
    print(result["timing"])
