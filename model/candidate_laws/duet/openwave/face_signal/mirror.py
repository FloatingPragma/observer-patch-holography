"""Hold the divergence, energy and the two listeners' marker fixed."""

from copy import deepcopy
import json
from math import exp, prod
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.quantum.instrument import Branch, event
from model.candidate_laws.duet.receipts import same
from . import rates, trail

OUT = Path(__file__).with_suffix(".json")
PATHS = {
    "A": (*trail.PATH, 10),
    "B": (0, 1, 2, 3, 8, 17, 12, 11, 10),
    "C": (0, 1, 5, 19, 14, 13, 12, 11, 10),
}
HALVES = {
    "A": (),
    "B": ((9, 2, 3), (18, 8), (13, 18, 8, 17)),
    "C": ((2, 1, 5), (9, 19), (18, 13, 14)),
}
ORDERS = {"A": trail.FACES, "B": (0, 10, 2, 11, 4), "C": (3, 9, 5)}
MARK = law.Opportunity("face", 4, 0)
LISTEN = (6, 15)


def prepare(sign, arm):
    sim = trail.opening(sign)
    weight = 1.0
    common = []
    for payment in HALVES[arm]:
        for a, b in zip(payment, payment[1:]):
            assert not set((a, b)).intersection(sim.actors(MARK))
            j = event(sim, tuple(sorted((a, b))), 0).index
            op = law.Opportunity("reserve", j, int(a > b))
            rec, answers = sim.compare(op, Branch((0, 0)))
            assert rec["outcome"] == "transferred"
            weight *= 2 / 1200 * prod(r["probabilities"][0] for r in answers)
    path = PATHS[arm]
    assert not set(path).intersection(LISTEN)
    unstable = []
    for i, (a, b) in enumerate(zip(path, path[1:])):
        if max(abs(trail.contrasts(sim))) > 2:
            unstable.append(i)
        bit = int((a < b) == (sign < 0)) if i < 7 else 0
        op = event(sim, tuple(sorted((a, b))), bit)
        # One positive branch is sufficient to witness feasibility.
        key = (0, 0, 2, 4) if i < 7 else (0, 0, 2, 2, 4, 4)
        rec, answers = sim.compare(op, Branch(key))
        assert rec["outcome"] == ("odd" if i < 7 else "strict")
        weight *= (
            13
            / 1200
            * prod(r["probabilities"][k] for r, k in zip(answers, key, strict=True))
        )
        if set((a, b)).intersection(sim.actors(MARK)):
            common.append(rec)
    assert weight > 0
    assert bool(unstable) == (arm != "A")
    assert trail.ledger(sim) == [2, 8, 0]
    assert (sim.load == 1).all()
    trail.check(abs(sim.hands[:, 4]), 1)
    assert deepcopy(sim).apply(MARK)["outcome"] == "stable"
    return sim, dict(
        writer=list(path),
        first_unstable_prefix=min(unstable, default=8),
        log10_specified_word_with_marker=float(np.log10(weight / 48)),
        direct_contacts=common,
        marker=sim.snapshot(MARK),
    )


def follow(sim, arm, sign):
    t = deepcopy(sim)
    edge = event(t, LISTEN, 0).index
    local = {str(i): [] for i in LISTEN}
    work, excess, witness = [], [], []
    previous = None
    for f in ORDERS[arm]:
        c = trail.contrasts(t)
        assert np.flatnonzero(abs(c) > 2).tolist() == [f]
        assert t.electric[edge] == 0
        homes = set(t.face_homes[f])
        if previous:
            common = sorted(homes & previous)
            assert len(common) == 2
            witness.append(common)
        previous = homes
        old = trail.ledger(t)
        excess.append(old[0] // 2)
        rec = t.apply(law.Opportunity("face", f, 0))
        assert rec["outcome"] == "released"
        work.append(old[1] - trail.ledger(t)[1])
        for i in homes.intersection(LISTEN):
            local[str(i)].append(
                int(t.electric[edge]) if edge in t.face_edges[f] else 0
            )
    assert t.electric[edge] == -sign and max(abs(trail.contrasts(t))) <= 2
    assert local["6"] == ([0, -sign] if arm == "B" else [-sign])
    assert local["15"] == ([-sign] if arm == "B" else [0, -sign])
    assert work == ([3, 1, 1] if arm == "C" else [1] * 5)
    q = rates.HOME / (rates.FACE * rates.D**5)
    return t.electric, dict(
        faces=list(ORDERS[arm]),
        units=work,
        shared_homes=witness,
        local=local,
        mean_to_edge=[q * len(excess), q * sum(exp(x / 16) for x in excess)],
    )


def compare(sign):
    reference, ref = prepare(sign, "A")
    edge, _ = follow(reference, "A", sign)
    assert np.flatnonzero(edge).tolist() == [18, 19, 22]
    panels = {}
    for arm in PATHS:
        sim, notes = prepare(sign, arm)
        assert notes["direct_contacts"] == ref["direct_contacts"]
        assert notes["marker"] == ref["marker"]
        assert np.array_equal(sim.reserve2, reference.reserve2)
        diff = reference.electric - sim.electric
        assert not (sim.divergence @ diff).any()
        incident = np.isin(sim.mesh.pair, LISTEN).any(axis=1)
        assert not sim.electric[incident].any()
        if arm == "B":
            np.testing.assert_array_equal(
                diff, sign * (sim.cycles[:, 6] + sim.cycles[:, 7])
            )
        final, clocks = follow(sim, arm, sign)
        assert np.array_equal(final, edge)
        panels[arm] = dict(**notes, **clocks, cycle=diff.tolist())
    assert panels["C"]["mean_to_edge"][1] < panels["A"]["mean_to_edge"][0]
    return dict(sign=sign, panels=panels, final=edge.tolist())


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    arms = [compare(s) for s in (1, -1)]
    sim = trail.prepare()
    assert all(
        sum(i in sim.actors(o) for o in rates.settings()) == rates.HOME for i in LISTEN
    )
    q = rates.HOME / (rates.FACE * rates.D**5)
    drift = sum(exp(j / 16) - 1 for j in range(1, 5))
    assert drift < 1
    return dict(
        arms=arms,
        questions=[q, q * exp(5 / 16)],
        ticks=[rates.D * q * (1 - drift), rates.D * q * (exp(5 / 16) + drift)],
    )


def verify():
    data = collect()
    assert same(data, json.loads(OUT.read_text()))
    return data


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        result = collect()
        OUT.write_text(json.dumps(result, indent=2) + "\n")
    else:
        result = verify()
    print(result["questions"], result["ticks"])
