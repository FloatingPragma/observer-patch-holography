"""Two remote sign probes share a work budget on ordinary Duet L0."""

from itertools import combinations_with_replacement, pairwise, product
import json

import numpy as np
from flint import arb, ctx

from ... import candidate as law
from ..outgoing import ask
from . import threshold_probe as one

PROBES = (11, 14)
CLOCK = 3
N = 64


def opening(t=1, s=1, second=False):
    loads = np.ones(20, int)
    for i in PROBES:
        loads[i] += t
    for i, j in [(0, 1)] + ([(8, 18)] if second else []):
        loads[i] += s
        loads[j] -= s
    sim = law.ExponentialRepair(loads, *law.graph())
    sim.hands[:] = np.eye(5)[4]
    sim.reserve2[:] = 6
    sim.energy2 = sim.total()
    sim.check()
    return sim


def validate():
    # Exhaust every post-source placement of the two spare halves,
    # including both halves at one home, and both choices of probe sign.
    blocked = 0
    moves = 0
    for s, t in product((-1, 1), repeat=2):
        sim = opening(t, s)
        assert sim.face_homes[CLOCK] == (10, 11, 12, 13, 14)
        assert one.enabled(sim) == [(0, 1)]
        assert ask(sim, 0, 1, "load", 0, 3, 3, 4, 4)[0]["outcome"] == "strict"
        for x, y in combinations_with_replacement(range(20), 2):
            sim.reserve2[:] = 6
            sim.reserve2[x] += 1
            sim.reserve2[y] += 1
            sim.check()
            active = one.enabled(sim)
            if not active:
                blocked += 1
                continue
            assert active == [(x, y)]
            i = sim.mesh.pair.tolist().index([x, y])
            choice = int(sim.load[x] < sim.load[y])
            move = law.Opportunity("load", i, choice)
            back = law.Opportunity("load", i, 1 - choice)
            before = sim.load.copy()
            assert sim.apply(move)["outcome"] == "odd"
            assert sim.reserve2.max() == 6
            assert (
                int(sim.electric @ sim.electric) == 2
                and max(abs(sim.cycles.T @ sim.electric)) <= 2
            )
            assert one.enabled(sim) == [(x, y)]
            assert sum(sim.load[h] == 1 for h in PROBES) == 1
            assert sim.apply(back)["outcome"] == "odd"
            assert (sim.load == before).all() and int(sim.electric @ sim.electric) == 1
            moves += 1
    assert (blocked, moves) == (816, 24)
    return moves


def two_sources():
    sim = opening(second=True)
    for _ in range(N - 1):
        stable, _ = sim.compare(
            law.Opportunity("face", CLOCK, 0),
            recorded_choices=[dict(answer="ready") for _ in range(5)],
        )
        assert stable["outcome"] == "stable"
    for u, v in [(0, 1), (8, 18)]:
        assert ask(sim, u, v, "load", 0, 3, 3, 4, 4)[0]["outcome"] == "strict"
    for path in [(0, 6, 16, 11), (1, 0, 6, 15, 10), (8, 17, 12), (18, 13, 14)]:
        for u, v in pairwise(path):
            assert ask(sim, u, v, "reserve", u > v)[0]["outcome"] == "transferred"
    for u, v in [(11, 12), (14, 10)]:
        m, _ = ask(sim, u, v, "load", int(u > v), 3, 4)
        assert m["outcome"] == "odd" and m["after"]["reserve2"] == [6, 6]
    row, answers = sim.compare(
        law.Opportunity("face", CLOCK, 0),
        recorded_choices=[dict(answer="ready") for _ in range(5)],
    )
    assert all(x["probabilities"][0] > 0 for x in answers)
    assert row["before"]["load"] == [2, 1, 2, 1, 1]
    return row["before"]["load"]


def deadline():
    # Take the hidden DD contribution alone. Compute the chance that
    # first departure falls between shared face questions N-1 and N.
    frame = opening()
    ledger = one.ledger(law.graph(), False)
    edges, terminal, rate = one.rates(ledger, ())
    pairs = list(combinations_with_replacement(range(20), 2))
    n = len(terminal)
    hits = np.zeros((n, 2))
    for i, pair in enumerate(pairs):
        if list(pair) in frame.mesh.pair.tolist():
            for j, h in enumerate(PROBES):
                if h in pair:
                    hits[i, j] = float(rate)
    assert np.count_nonzero(hits) == 6
    matrix = np.diag(25 + hits.sum(axis=1))
    for i, j, lo, hi, _ in edges:
        assert lo == hi or abs(lo - hi) < arb("1e-25")
        matrix[i, j] -= float(lo)
        matrix[i, i] += float(lo)
    solution = np.linalg.solve(matrix, np.column_stack((hits, np.eye(n) * 25)))
    value = solution[:, :2]
    for _ in range(N - 1):
        value = solution[:, 2:] @ value
    np.testing.assert_allclose(value[-1, 0], value[-1, 1], atol=1e-12, rtol=0)
    # The graph reflection exchanges the two gates and preserves the
    # unordered source. On DD all rates are scalar until first departure.
    mirror = [1, 0, 4, 3, 2, 6, 5, 9, 8, 7, 10, 14, 13, 12, 11, 15, 19, 18, 17, 16]
    assert {tuple(sorted((mirror[x], mirror[y]))) for x, y in frame.mesh.pair} == set(
        map(tuple, frame.mesh.pair)
    )
    assert tuple(mirror[x] for x in PROBES) == PROBES[::-1]
    w = solution[:, 0]
    killers = hits.sum(1) > 0
    err = arb(0)
    prior = None
    for _ in range(N):
        v = [arb(float(z)) for z in w]
        residual = [25 * z + (rate * z if killers[i] else 0) for i, z in enumerate(v)]
        for i, j, lo, _, _ in edges:
            residual[i] += lo * (v[i] - v[j])
        rhs = (
            [rate if x else 0 for x in hits[:, 0]]
            if prior is None
            else [25 * z for z in prior]
        )
        assert all(
            abs(a - b) < arb("1e-12") for a, b in zip(residual, rhs, strict=True)
        )
        err += arb("1e-12") / 25
        prior = v
        w = solution[:, 2:] @ w
    assert abs(value[-1, 0] - float(prior[-1])) < 1e-12
    gamma = (3 + arb(5).sqrt()) / 2
    p = ((gamma - 3) / 16).exp()
    survive = 25 / (25 + 13 * p * p)
    weight = (1 - (2 - arb(3).sqrt()) / 8) ** 2
    lower = (prior[-1] - err) * survive * weight
    assert lower > arb(".0001")
    return dict(
        interval=float(prior[-1]),
        survive=float(survive),
        lower=float(lower),
        product=float(lower**2),
    )


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    moves = validate()
    control = two_sources()
    with ctx.workprec(128):
        return dict(moves=moves, control=control, **deadline())


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
