"""Outgoing payments after strict repair. Use only 13–14 load questions as probes."""

from fractions import Fraction as F
from itertools import combinations_with_replacement, product
import json
from math import exp, sqrt
from pathlib import Path

import numpy as np

from .. import candidate as duet
from ..receipts import same
from .row_04.persistence import gap_check

RECEIPT = Path(__file__).with_suffix(".json")
P = exp(-(3 - duet.GAMMA) / 16)
R = exp(-1 / 32)
METER = P * R ** np.arange(3)
BOTH4 = ((2 + sqrt(3)) / 4) ** 2
LATE = 1024


def ask(law, u, v, kind, setting, *extra):
    index = law.mesh.pair.tolist().index(sorted([u, v]))
    event = duet.Opportunity(kind, index, int(setting))
    return law.compare(event, recorded_choices=[dict(answer=a) for a in ("ready", "ready", *extra)])


def native(graph, sign, setting):
    """Positive branches through two receipts. No conditioning on these paths in the prediction."""
    loads = np.ones(20, int)
    loads[:2] = [1 - sign, 1 + sign]
    law = duet.ExponentialRepair(loads, *graph)
    law.reserve2[:] = duet.MINIMUM2
    law.energy2 = law.total()
    law.hands[:] = np.eye(5)[4]
    for index, (i, j) in enumerate(law.mesh.pair):
        if abs(loads[i] - loads[j]) == 1:
            assert min(min(law.load_branch(index, b)[3:]) for b in (0, 1)) < duet.MINIMUM2
    row, replies = ask(law, 0, 1, "load", setting, 3, 3, 4, 4)
    assert row["outcome"] == "strict"
    assert row["after"] == dict(load=[1, 1], reserve2=[7, 7], electric=[sign])
    assert max(abs(law.cycles.T @ law.electric)) == 1
    for report in replies[:2]:
        np.testing.assert_allclose(report["probabilities"][0], P, atol=1e-12, rtol=0)
    for report in replies[2:4]:
        np.testing.assert_allclose(
            report["probabilities"], [2 / 15, 2 / 15, 11 / 15], atol=1e-12, rtol=0
        )
    pair = replies[4]["probabilities"][4] * replies[5]["probabilities"][4]
    assert abs(pair - BOTH4) < 1e-12

    checks = []
    for count, path in enumerate([[], [1, 2, 9, 18, 13], [0, 1, 2, 9, 18, 13]]):
        for i, j in zip(path, path[1:]):
            move, _ = ask(law, i, j, "reserve", i > j)
            assert move["outcome"] == "transferred"
            assert move["after"]["reserve2"][int(j > i)] == move["before"]["reserve2"][int(j > i)] + 1
        probe, answers = ask(law, 13, 14, "load", 0)
        assert probe["outcome"] == "quiet"
        assert probe["before"]["reserve2"][0] == 6 + count
        checks.append(answers[0]["probabilities"][0])
    np.testing.assert_allclose(checks, METER, atol=1e-12, rtol=0)
    assert law.electric @ law.electric == 1
    return checks


def stationary_filter(graph):
    """The local ready filter sends the same positive reference operator to a scalar."""
    law = duet.ExponentialRepair(np.ones(20, int), *graph)
    scores = np.array([a + b * duet.GAMMA for a, b in duet.HAND_ENERGIES])
    reference = np.exp(-duet.BETA * scores)
    for k in range(3):
        law.reserve2[0] = 6 + k
        _, (yes, no) = law.readiness_amplitudes(law.store_levels(0))
        np.testing.assert_allclose(
            abs(yes) ** 2 * reference, exp(-duet.BETA * (3 + k / 2)), atol=1e-12, rtol=0
        )
        np.testing.assert_allclose(abs(yes) ** 2 + abs(no) ** 2, 1, atol=1e-12, rtol=0)


def transfer(graph, independent):
    """Laplacian in units of 1/600 per proposal. Fold ordered independent pairs for the control."""
    mesh, incidence, _ = graph
    adj = incidence @ incidence.T < 0
    pairs = list(combinations_with_replacement(range(mesh.n), 2))
    index = {pair: i for i, pair in enumerate(pairs)}
    generator = np.zeros((len(pairs), len(pairs)))
    target = []
    for x, pair in enumerate(pairs):
        target.append(2 if independent and pair[0] != pair[1] else 1)
        for u in set(pair):
            other = sum(pair) - u
            for v in np.flatnonzero(adj[u]):
                y = index[tuple(sorted([other, int(v)]))]
                rate = METER[pair.count(u)] * METER[pair.count(v)]
                if independent:
                    rate = pair.count(u) * P**2 * R
                generator[x, y] -= rate
                generator[x, x] += rate
    flux = np.asarray(target)[:, None] * generator
    np.testing.assert_allclose(flux, flux.T, atol=1e-12, rtol=0)
    assert len(pairs) == 210 and sum(target) == (400 if independent else 210)
    kernel = np.linalg.inv(np.eye(len(pairs)) + generator / 13)
    assert kernel.min() > 0
    np.testing.assert_allclose(kernel.sum(axis=1), 1, atol=1e-12, rtol=0)

    # Last entry is still awaiting strict repair at the probe. This includes
    # probes made before the source event, with no alignment of remote clocks.
    s = 1 / (1 + P**2)
    matrix = np.zeros((211, 211))
    matrix[:-1, :-1] = kernel
    matrix[-1, -1] = s
    matrix[-1, :-1] = (1 - s) * kernel[index[0, 1]]
    count = np.array([pair.count(13) for pair in pairs] + [0])
    limiting = np.bincount(count[:-1], weights=target).astype(int)
    expected = [361, 38, 1] if independent else [190, 19, 1]
    assert limiting.tolist() == expected
    rows = []
    for k in (1, 16, 64, LATE):
        dist = np.linalg.matrix_power(matrix, k)[-1]
        prob = np.bincount(count, weights=dist)
        assert abs(sum(prob) - 1) < 1e-12
        rows.append(
            dict(
                question=k,
                probabilities=prob.tolist(),
                mean_work=float(prob @ [0, 0.5, 1]),
                ready=float(prob @ METER),
            )
        )
    np.testing.assert_allclose(prob, limiting / sum(target), atol=1e-9, rtol=0)
    return dict(limiting_counts=expected, probes=rows)


def late_bound(graph):
    _, incidence, _ = graph
    pivot = gap_check(incidence @ incidence.T)
    # p² r² > 1 - (7-2 gamma)/16 > 7/8 since gamma > 5/2.
    gap = F(7, 8) * F(3, 4) / 2
    q = F(122, 125)
    assert 13 / (13 + gap) < q
    s = F(8, 15)
    error = 20 * q**LATE / (1 - s / q) + s**LATE
    assert error < F(1, 10**9)
    # Both-4 weight > 0.87. All remaining branches have nonnegative contrast.
    assert F(1732, 1000) ** 2 < 3 and ((2 + F(1732, 1000)) / 4) ** 2 > F(87, 100)
    assert F(87, 100) * (F(1, 210) - error) > F(41, 10000)
    assert F(31, 32) * (F(1, 32) - F(1, 2048)) > F(29, 1000)
    assert F(87, 100) * (F(20, 210) - error) * F(29, 1000) > F(24, 10000)
    return dict(
        minimum_pivot=str(pivot),
        worst_absolute_error=float(error),
        all_phase_two_halves_lower=0.0041,
        all_phase_ready_deficit_lower=0.0024,
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    assert duet.OFFER_WEIGHTS == (0.65, 0.25, 0.10)
    assert duet.MINIMUM2 == 6 and duet.BETA == 1 / 16
    graph = duet.graph()
    for sign, setting in product((-1, 1), (0, 1)):
        native(graph, sign, setting)
    stationary_filter(graph)
    return dict(
        both_phase4=BOTH4,
        signed_openings_checked=[-1, 1],
        conditional_ready=METER.tolist(),
        quiet=dict(probabilities=[1, 0, 0], ready=P),
        late=late_bound(graph),
        both4=transfer(graph, False),
        independent=transfer(graph, True),
    )


def verify():
    out = collect()
    if not same(out, json.loads(RECEIPT.read_text())):
        raise ValueError("Outgoing payment calculation changed")
    return out


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
