"""Keep both cancellation contacts fixed while moving one unit of written work."""

from collections import Counter
from functools import cache
import json
from math import log, prod
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.quantum.instrument import Branch, event
from model.candidate_laws.duet.receipts import same

OUT = Path(__file__).with_suffix(".json")
MOVES = {"A": (1, 0), "C": (6, 0), "B": (13, 12), "B'": (17, 12)}
STRICT = ((0, 4), (11, 12))
FUNDED = (0, 1, 6, 12, 13, 17)
REGIONS = ((0, 1), (0, 1, 2, 4, 5, 6))
# Reserve directions and repeat counts. Replace the first visit on the chosen
# contact by a vacancy move. All visits precede the same two strict events.
ROUTE = (
    (1, 0, 1),
    (13, 12, 1),
    (0, 6, 2),
    (12, 17, 2),
    (6, 16, 3),
    (16, 7, 3),
    (17, 7, 3),
)


@cache
def graph():
    return law.graph()


def run(arm):
    start, dest = MOVES[arm]
    load = np.ones(20, int)
    load[[4, 11]] = 2
    vacancies = sorted((start, 12 if dest == 0 else 0))
    load[vacancies] = 0
    sim = law.ExponentialRepair(load, *graph())
    sim.reserve2.fill(6)
    sim.reserve2[list(FUNDED)] += 1
    sim.hands[:] = np.eye(5)[4]
    sim.energy2 = sim.total()
    sim.check()
    ticks = [0] * 20
    addresses = []
    outcomes = []
    cancellations = []
    chance = 1.0

    def ask(pair, kind, bit, expected, readers):
        nonlocal chance
        op = event(sim, pair, bit, kind)
        key = (0, 0) + (2,) * readers + (4,) * readers
        row, replies = sim.compare(op, Branch(key))
        assert row["outcome"] == expected
        answers = [r["answer"] for r in replies]
        assert answers == ["ready", "ready"] + [3] * readers + [4] * readers
        for h in pair:
            ticks[h] += 1
        p = prod(r["probabilities"][k] for r, k in zip(replies, key, strict=True))
        chance *= p * law.OFFER_WEIGHTS[0 if kind == "load" else 2] / 60
        addresses.append(list(pair))
        outcomes.append(expected)
        if expected == "strict":
            cancellations.append(
                dict(
                    pair=list(pair),
                    ticks=[ticks[h] for h in pair],
                    answers=answers,
                    before=row["before"],
                    after=row["after"],
                )
            )
        assert max(abs(sim.cycles.T @ sim.electric)) <= 2

    for a, b, count in ROUTE:
        pair = tuple(sorted((a, b)))
        for n in range(count):
            if n == 0 and pair == tuple(sorted((start, dest))):
                assert sim.load[start] == 0 and sim.load[dest] == 1
                ask(pair, "load", int(start < dest), "odd", 1)
                assert sim.load[start] == 1 and sim.load[dest] == 0
            else:
                outcome = "transferred" if sim.reserve2[a] > 6 else "empty_reserve"
                ask(pair, "reserve", int(a > b), outcome, 0)
    prices = np.full(20, 6)
    prices[7] += 4
    assert np.array_equal(sim.reserve2, prices)
    assert np.flatnonzero(sim.load == 0).tolist() == [0, 12]
    assert np.flatnonzero(sim.load == 2).tolist() == [4, 11]
    for pair in STRICT:
        ask(pair, "load", 0, "strict", 2)
        prices[list(pair)] += 1
    assert np.array_equal(sim.reserve2, prices)
    assert np.all(sim.load == 1) and chance > 0
    assert int(sim.electric @ sim.electric) == 3
    np.testing.assert_allclose(abs(sim.hands[:, 4]), 1, atol=2e-12, rtol=0)
    edges = {
        pair: int(z)
        for pair, z in zip(map(tuple, sim.mesh.pair.tolist()), sim.electric)
        if z
    }
    assert edges == {(0, 4): 1, (11, 12): -1, (dest, start): -1}
    common = dict(
        addresses=addresses,
        ticks=ticks,
        cancellations=cancellations,
        prices2=prices.tolist(),
    )
    data = dict(
        vacancies=vacancies,
        outcomes=outcomes,
        probability=float(chance),
        signed_edges=[[a, b, z] for (a, b), z in sorted(edges.items())],
        face_sums=(sim.cycles.T @ sim.electric).tolist(),
    )
    return sim, common, data


def prepare(arm):
    return run(arm)[0]


def aperture(region, fields):
    _, d, c = graph()
    count = abs(d[list(region)]).sum(axis=0)
    faces = abs(c[count > 0]).sum(axis=0) > 0
    result = {}
    for label, mask in (
        ("internal", count == 2),
        ("incident", count > 0),
        ("witnessed_faces", abs(c[:, faces]).sum(axis=1) > 0),
    ):
        answers = {arm: tuple(e[mask]) for arm, e in fields.items()}
        sizes = Counter(answers.values())
        a, b = answers["A"], answers["B"]
        assert sizes[a] == 1 and b == answers["B'"]
        hidden = [k for k, answer in answers.items() if answer == b]
        assert hidden == (
            ["C", "B", "B'"]
            if label == "internal" and len(region) == 2
            else ["B", "B'"]
        )
        result[label] = dict(
            edges=int(mask.sum()),
            pooled_with_B=hidden,
            entropy_slope=log(sizes[b] / sizes[a]),
        )
    internal = count == 2
    energy = {k: int(e[internal] @ e[internal]) for k, e in fields.items()}
    assert energy["A"] - energy["B"] == energy["A"] - energy["B'"] == 1
    return dict(homes=list(region), internal_cost=energy, readings=result)


def common_cuts(fields):
    """Check complete fresh crossings for A against either compensating edge."""
    mesh, _, c = graph()
    edges = [set(pair) for pair in mesh.pair.tolist()]
    faces = [set(np.flatnonzero(column).tolist()) for column in c.T]
    homes = [set.union(*(edges[e] for e in f)) for f in faces]

    def support(k):
        pair = set(MOVES[k])
        return set.union(*(h for h in homes if pair <= h))

    inner, outer = support("A"), support("B") | support("B'")
    assert inner.isdisjoint(outer) and set(range(20)) - inner - outer == {9, 19}
    rows = []
    for extra in (set(), {9}, {19}, {9, 19}):
        region = inner | extra
        inside = [e for e, pair in enumerate(edges) if pair <= region]
        gates = {e for e, pair in enumerate(edges) if pair & region and pair - region}
        mixed = [k for k, h in enumerate(homes) if h & region and h - region]
        exposed = sorted(gates.union(*(faces[k] for k in mixed)))
        for writer in ("B", "B'"):
            a, b = fields["A"], fields[writer]
            assert np.array_equal(a[exposed], b[exposed])
            assert a[inside] @ a[inside] - b[inside] @ b[inside] == 1
        rows.append(
            dict(
                homes=sorted(region), crossing_edges=sorted(gates), crossing_faces=mixed
            )
        )
    return rows


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    baseline = None
    arms, fields = {}, {}
    for arm in MOVES:
        sim, common, data = run(arm)
        if baseline is None:
            baseline = common
        assert common == baseline
        arms[arm], fields[arm] = data, sim.electric
    return dict(
        common=baseline,
        arms=arms,
        cuts=[aperture(r, fields) for r in REGIONS],
        complete_crossings=common_cuts(fields),
    )


def verify():
    result = collect()
    if not same(result, json.loads(OUT.read_text())):
        raise ValueError("Fixed-contact comparison changed")
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(json.dumps(verify(), indent=2))
