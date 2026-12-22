"""Angular coincidences of neutral reserve receipts after a controlled cancellation."""

from copy import deepcopy
from fractions import Fraction
import gzip
from itertools import product
import json
from math import ceil, exp, log, sqrt

import numpy as np

from ... import candidate as law
from ...quantum.instrument import Branch, event
from ..frames import chart, forecast, launch
from . import registration

ENDS = (4, 3)
LISTENERS = ((0, 7), (2, 8))
CONTACTS = tuple((h, x) for h, pair in zip(ENDS, LISTENERS, strict=True) for x in pair)


def check(a, b):
    np.testing.assert_allclose(a, b, rtol=0, atol=2e-12)


def bearings():
    """Use the contact chart already measured in the first archived release."""
    rows = json.loads(gzip.decompress(launch.OUT.read_bytes()))[0][1]
    edges = {tuple(forecast.PAIRS[r[1]]) for r in rows if r[0] != 1}
    assert len(edges) == 30
    d, g, *_ = registration.chart(sorted(edges))
    for h, pair in zip(ENDS, LISTENERS, strict=True):
        assert set(np.flatnonzero(d[h] == 1)) == set(pair) | (set(ENDS) - {h})
    values, axes = np.linalg.eigh(g)
    n = axes[:, -3:] * np.sqrt(values[-3:])
    check(n @ n.T, g)
    result = {}
    for name, k, c in (("surface", 1.0, -0.5), ("rim", 0.75, -1 / sqrt(5))):
        points = np.column_stack((sqrt(k) * n, sqrt(1 - k) * np.ones(20)))
        mid = points[4] + points[3]
        mid /= np.linalg.norm(mid)
        rays = np.array(
            [
                chart.parallel(points[a], mid) @ chart.tangent(points[a], points[b])
                for a, b in CONTACTS
            ]
        )
        check(rays @ mid, 0)
        same = 1 - 2 * c * c
        cross = c - 2 * c * c
        pair = np.array([[same, cross], [cross, same]])
        within = np.array([[1, c], [c, 1]])
        check(rays @ rays.T, np.block([[within, pair], [pair, within]]))
        height2 = (1 + c) / 2 - c * c
        check(np.sum(rays.mean(axis=0) ** 2), height2)
        result[name] = dict(cosines=pair.tolist(), height2=height2)
    return result


def detour(s, setting, tag):
    """Choose positive meter branches only to exhibit a finite control."""
    loads = np.ones(20, dtype=int)
    loads[0] += s
    loads[2] -= s
    sim = law.ExponentialRepair(loads, *law.graph())
    sim.reserve2[:] = 6
    sim.reserve2[[0, 2, 3, 4]] = 7
    sim.hands[:] = np.eye(5)[4]
    sim.energy2 = sim.total()
    assert sim.energy2 == 128
    for h, x, sign in ((0, 4, s), (2, 3, -s)):
        row, _ = sim.compare(event(sim, (h, x), int(sign < 0)), Branch((0, 0, 2, tag)))
        assert row["outcome"] == "odd" and sim.load[x] == 1 + sign
    row, _ = sim.compare(event(sim, (3, 4), setting), Branch((0, 0, 2, 2, 4, 4)))
    assert row["outcome"] == "strict" and np.all(sim.load == 1)
    assert sim.reserve2.tolist() == [6 + int(h in ENDS) for h in range(20)]
    assert sim.electric @ sim.electric == 3
    active = np.flatnonzero(abs(sim.cycles.T @ sim.electric) > 2)
    assert active.tolist() == [0]
    for recipient in range(5):
        child = deepcopy(sim)
        paid, _ = child.compare(law.Opportunity("face", 0, recipient), Branch([0] * 5))
        assert paid["outcome"] == "released" and child.electric @ child.electric == 2
        assert max(abs(child.cycles.T @ child.electric)) <= 2
        child.check()
    sim.check()
    return sim


def exposure(sim, left, right):
    mass = np.zeros(4, dtype=int)
    check(law.OFFER_WEIGHTS, [0.65, 0.25, 0.10])
    for kind, count, weight in (("load", 30, 26), ("reserve", 30, 4), ("face", 12, 25)):
        for i in range(count):
            actors = set(sim.actors(law.Opportunity(kind, i, 0)))
            mask = int(bool(actors.intersection(left))) + 2 * int(
                bool(actors.intersection(right))
            )
            mass[mask] += weight
    assert mass.tolist() == [780, 170, 170, 80]
    return Fraction(8, int(mass[1:].sum() * (mass[1] + mass[3])))


def receipt(sim, source, target):
    """Calibrate on a separate question. Retain every wait on the paid one."""
    contact = tuple(sorted((source, target)))
    reads = deepcopy(sim).compare(event(sim, contact, 0, "load"), Branch((0, 0)))[1]
    p, q = [
        next(a["probabilities"][0] for a in reads if a["home"] == h)
        for h in (source, target)
    ]
    outgoing = event(sim, contact, int(source > target), "reserve")
    paid = ready = 0.0
    for bits in product(range(2), repeat=2):
        child = deepcopy(sim)
        row, answers = child.compare(outgoing, Branch(bits))
        w = np.prod([a["probabilities"][b] for a, b in zip(answers, bits, strict=True)])
        if not bits[contact.index(source)]:
            ready += w
        if row["outcome"] == "transferred":
            assert list(child.reserve2[[source, target]]) == [6, 7]
            assert not any(bits)
            paid += w
    check(ready, p)
    check(paid, p * q)
    return ready, paid, q


def fresh():
    """Two disjoint first reserve questions on all four local lists."""
    out = {}
    for tag in (4, 0):
        tables = []
        for sign, setting in product((-1, 1), (0, 1)):
            sim = detour(sign, setting, tag)
            answers = [receipt(sim, a, x) for a, x in CONTACTS]
            rates, paid, q = np.array(answers).T
            check(rates, exp((law.GAMMA - 3.5) / 16))
            upper = exp((law.GAMMA - 3) / 16)
            other = upper if tag == 4 else (upper + exp(-3 / 16)) / 2
            check(q, [other, upper, other, upper])
            for left, right in product(CONTACTS[:2], CONTACTS[2:]):
                assert exposure(sim, left, right) == Fraction(1, 13125)
            joint = np.outer(paid[:2], paid[2:])
            check(joint / np.outer(q[:2], q[2:]), rates[0] ** 2)
            tables.append(joint)
        for table in tables:
            check(table, tables[0])
        out[str(tag)] = dict(
            sender=float(rates[0]),
            listener=q.tolist(),
            both_paid=joint.tolist(),
            cross_share=float((joint[0, 1] + joint[1, 0]) / joint.sum()),
        )
    return out


def directions(sim):
    """Conditional directions after filtering for external outgoing offers."""
    table = []
    for h, targets in zip(ENDS, LISTENERS, strict=True):
        counts = dict.fromkeys(targets, 0)
        for i, bit in product(range(30), (0, 1)):
            a, b = sim.actors(law.Opportunity("reserve", i, bit))
            if bit:
                a, b = b, a
            if a == h and b not in ENDS:
                counts[b] += 1
        assert list(counts.values()) == [1, 1]
        table.append(np.array(list(counts.values())) / sum(counts.values()))
    return np.outer(*table)


def verify():
    assert law.BETA == 1 / 16 and law.MINIMUM2 == 6
    low, high = exp(-4.5 / 16), exp((law.GAMMA - 3) / 16)
    bound = low**2 / (low**2 + high**2)
    # Symmetric alternative changes only the odds of the second direction.
    eta = 0.01
    bias = 1 / (1 - eta) ** 2 - 1
    limit = 1 / (low * (1 - eta)) ** 2
    n = ceil(2 * limit**2 * log(20) / (0.25 - bias) ** 2)
    cells = directions(detour(1, 0, 4))
    samples = fresh()
    for table in samples.values():
        x, y = np.split(np.array(table["listener"]), 2)
        corrected = cells * table["both_paid"] / (np.outer(x, y) * table["sender"] ** 2)
        check(corrected, cells)
    contrast = np.array([[-1, 1], [1, -1]])
    rival = cells * (1 + 0.5 * contrast)
    for axis in (0, 1):
        check(rival.sum(axis), cells.sum(axis))
    check((cells * contrast).sum(), 0)
    check((rival * contrast).sum(), 0.5)
    return dict(
        directions=bearings(),
        opposite=float(cells[0, 1] + cells[1, 0]),
        raw_bounds=[bound, 1 - bound],
        weighted=cells.tolist(),
        fresh=samples,
        control=dict(opposite=0.75, score=0.5, bias=bias, limit=limit, releases=n),
    )


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
