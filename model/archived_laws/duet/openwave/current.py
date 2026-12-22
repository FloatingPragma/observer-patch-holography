"""Duet's five-level response, inferred from joint native records at homes 0 and 1.

No extra rotations, work meters or analyser overrides. See CURRENT.md for the
local matching rule, interval rank proof and the limits of the inferred algebra.
"""

from fractions import Fraction
from itertools import product
import json
from math import exp, pi
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext
import numpy as np

from .. import candidate as d
from ..receipts import same
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
PEER = {0: 6, 1: 1, 5: 4}
HOMES = {0, 1, 2, 4, 6}
PHASE_WEIGHT = np.array([2, 11, 11, 2, 2]) / 15  # work=1 followed by phase j


def words(n):
    return [w for size in range(n + 1) for w in product(PEER, repeat=size)]


def opening(graph):
    loads = np.ones(20, int)
    loads[0], loads[2] = 0, 2
    law = d.ExponentialRepair(loads, *graph)
    law.reserve2[:] = 6
    law.reserve2[list(HOMES)] = 7
    law.energy2 = law.total()
    law.hands[1:] = np.eye(5)[3]
    law.check()
    return law


def offered(law, word, return_link=False):
    """Proposal weight of matched local lists, each up to its own last event."""
    peers = [1, 1] if return_link else [PEER.get(p, 1) for p in (*word, 1)]
    contacts = [(0, j) for j in peers] + [(1, 2), (0, 1)]
    active = set()
    weight = Fraction(1)
    for pair in reversed(contacts):
        active.update(pair)
        weight *= Fraction(13, 1200) / touch(law, active)
    return weight


def compare(graph, word, choice=0, return_link=False):
    """Check selected joint probabilities against compare() on the actual graph."""
    law = opening(graph)
    chance = 1.0

    def branch(a, b, bit, outcome, other="ready"):
        nonlocal chance
        edge = law.mesh.pair.tolist().index([a, b])
        event = d.Opportunity("load", edge, bit)
        answers = ["ready", other]
        if outcome == "strict":
            answers.extend([1, 1, 4, 4])
        elif outcome == "odd" and (a or return_link):
            answers.extend([1, 4])
        record, reports = law.compare(event, recorded_choices=[{"answer": v} for v in answers])
        assert record["outcome"] == outcome
        for report in reports[:2]:
            chance *= report["probabilities"][int(report["answer"] == "wait")]
        if len(reports) > 2:
            assert reports[-1]["analyser"] == "native"
            assert reports[-1]["probabilities"][4] > 0
        return record, reports

    if return_link:
        assert not word
        for bit in (1, 0):
            event, reports = branch(0, 1, bit, "odd")
            assert event["before"]["electric"] == [1 - bit]
            # Keep the intermediate work=1, phase=4 so the partner stays upper.
            chance *= reports[2]["probabilities"][1] * reports[3]["probabilities"][4]
    else:
        for p in (*word, 1):
            if p is None:
                branch(0, 1, 0, "waiting", "wait")
            else:
                event, _ = branch(0, PEER[p], 0, "odd")
                assert event["port"] == p and event["after"]["load"] == [0, 1]
    # Double travels from 2 to 1. Sum the independent answers of 2 and
    # the final answers of 0. Every such branch gives the same law at 1.
    event, reports = branch(1, 2, 1, "odd")
    assert event["after"]["load"] == [2, 1] and reports[-1]["home"] == 2
    event, reports = branch(0, 1, choice, "strict")
    assert event["before"]["electric"] == [0] and event["port"] == 1
    assert reports[-1]["home"] == reports[3]["home"] == 1
    assert np.all(law.load == 1) and law.electric @ law.electric == 2
    return chance * reports[3]["probabilities"][1] * np.array(reports[-1]["probabilities"])


def frame():
    """Interval version of the three Chime turns, in Duet's score basis."""
    iv = MPIntervalContext()
    iv.dps = 45
    j = iv.mpc(0, 1)
    root = iv.sqrt(5)
    a, b = iv.sqrt((1 + 1 / root) / 2), iv.sqrt((1 - 1 / root) / 2)
    f = np.eye(5, dtype=object)
    f[:2, :2] = [[-b, -a], [-a, b]]
    np.testing.assert_allclose(as_complex(f), d.FRAME, atol=1e-12, rtol=0)
    turns = {}
    for p, n, m in [
        (0, [0, b, a], [0, a, -b]),
        (1, [b, a, 0], [a, -b, 0]),
        (5, [a, 0, b], [-b, 0, a]),
    ]:
        x, y, z = n
        u, v, w = m
        cross = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]], dtype=object)
        pos = (np.eye(3, dtype=object) - np.outer(n, n) - cross * j) / 2
        neg = np.array([[1 + w, u - j * v], [u + j * v, 1 - w]], dtype=object) / 2
        for sign in (-1, 1):
            turn = np.eye(5, dtype=object)
            turn[:3, :3] += pos * ((iv.sqrt(3) + sign * j) / 2 - 1)
            turn[3:, 3:] += neg * ((iv.sqrt(3) - sign * j) / 2 - 1)
            turns[p, sign] = f.T @ turn @ f
            np.testing.assert_allclose(
                as_complex(turns[p, sign]),
                d.pulse(p, sign * pi / 6),
                atol=1e-12,
                rtol=0,
            )
    source = (f[0] + f[3]) * (1 / iv.sqrt(2))
    ready = np.diag(
        [iv.exp((j - 0.5) * (3.5 - g) / 16) for g in [0, 1, 1, (3 + root) / 2, (3 + root) / 2]]
    )
    analyser = np.eye(5, dtype=object)
    analyser[0, 0] = analyser[0, 3] = 1 / iv.sqrt(2)
    analyser[3, 0], analyser[3, 3] = -j / iv.sqrt(2), j / iv.sqrt(2)
    np.testing.assert_allclose(as_complex(analyser.T), d.basis(1).conj().T, atol=1e-12, rtol=0)
    return turns, source, ready, analyser.T


def midpoint(x):
    return float(getattr(x, "mid", x))


def as_complex(array):
    return np.vectorize(lambda v: complex(midpoint(v.real), midpoint(v.imag)), otypes=[complex])(array)


def coordinates(z):
    """25 real coordinates of a rank-one Hermitian matrix, using real intervals."""
    x, y = [v.real for v in z], [v.imag for v in z]
    return [
        x[i] * x[k] + y[i] * y[k] if i <= k else y[i] * x[k] - x[i] * y[k]
        for i, k in product(range(5), repeat=2)
    ]


def certify_span(rows):
    # Eliminate columns. A pivot can be chosen by its midpoint, but its entire
    # enclosure must exclude zero. No tolerance or numerical rank assumption.
    rows = np.array(rows, dtype=object)
    for i in range(rows.shape[1]):
        pivot = max(range(i, len(rows)), key=lambda k: abs(midpoint(rows[k, i])))
        rows[[i, pivot]] = rows[[pivot, i]]
        assert abs(rows[i, i]) > 0
        rows[i + 1 :, i + 1 :] -= (rows[i + 1 :, i : i + 1] / rows[i, i]) * rows[i, i + 1 :]


def panel():
    turns, source, ready, analyser = frame()
    steps = {p: turns[p, -1] @ ready for p in PEER}
    steps[None] = ready

    def path(word):
        matrix = np.eye(5, dtype=object)
        for p in word:
            matrix = steps[p] @ matrix
        return matrix

    # Strict sign against a pure upper partner. The last exchange carries the
    # sender to home 1. Work=1 scales each phase row by a known positive factor.
    terminal = [turns[1, sign] @ np.diag([1, 1, 1, -1, -1]) @ ready for sign in (-1, 1)]
    sources = np.array([path(x) @ source for x in words(3)])
    bare = np.array([end @ path(s + (1,)) for s in words(2) for end in terminal])
    tests = analyser @ bare
    certify_span([coordinates(z) for z in sources])
    certify_span([coordinates(z) for z in tests.reshape(-1, 5)])
    # The three noisy work effects are an invertible mixture of the three
    # group populations. Select the triplet entries and one upper diagonal.
    keep = [5 * i + k for i, k in product(range(3), repeat=2)] + [18]
    cert = []
    for block in bare:
        coords = np.array([coordinates(row) for row in block], dtype=object)
        cert.extend(coords[d.GROUP == k].sum(0)[keep] for k in d.LEVELS)
    certify_span(cert)
    return (
        as_complex(sources).T,
        as_complex(tests),
        {p: as_complex(a) for p, a in steps.items()},
    )


def rank(a):
    return int(np.linalg.matrix_rank(a, tol=1e-8))


def inferred_algebra(tables, ports):
    # Work in the common range of the joint probability tables. The partner
    # wait has the same ready filter at 0 as a turn. Its inverse is analytic.
    u, s, vh = np.linalg.svd(tables[None], full_matrices=False)
    assert s[24] > 1e-5 and s[25] < 1e-12
    generators = []
    for p in ports:
        t = (u[:, :25].T @ tables[p] @ vh[:25].T) / s[:25]
        back = np.linalg.inv(t)
        a = (1 + np.sqrt(3)) / 2
        b = (1 - a) / np.sqrt(3)
        generators.append(a * (t - back) + b * (t @ t - back @ back))
    basis = generators
    dimensions = [rank(np.reshape(basis, (len(basis), -1)))]
    for _ in range(4):
        expanded = basis + [a @ b - b @ a for a in generators for b in basis]
        _, singular, vectors = np.linalg.svd(
            np.reshape(expanded, (len(expanded), -1)), full_matrices=False
        )
        assert not np.any((singular > 1e-7) & (singular < 1e-4))
        basis = list(vectors[singular > 1e-4].reshape(-1, 25, 25))
        dimensions.append(len(basis))
    return dimensions


def table_checks(graph):
    sources, tests, steps = panel()
    tables = {}
    q = exp(-(3.5 - d.GAMMA) / 16)
    p = exp(-(3 - d.GAMMA) / 16)
    for insert, matrix in steps.items():
        joint = abs(tests @ matrix @ sources) ** 2 * PHASE_WEIGHT[:, None]
        tables[insert] = joint.reshape(-1, len(words(3)))
        # Independent native checks at the longest and shortest lengths.
        for x, s in [((), ()), ((0, 5, 1), (1, 0))]:
            for bit in (0, 1):
                actual = compare(graph, x + (insert,) + s, bit)
                peer = (q if insert is not None else 1 - q) * q ** (len(x) + len(s) + 3) * p
                row = 2 * words(2).index(s) + bit
                predicted = peer * joint[row, :, words(3).index(x)]
                np.testing.assert_allclose(predicted, actual, atol=1e-12, rtol=0)

    # If phase is hidden, all work answers are scalar on the two upper levels.
    bare = tests @ steps[None] @ sources
    energy = abs(d.basis(1) @ bare) ** 2
    work = np.array([2 / 15 + 0.6 * (d.GROUP == k) for k in d.LEVELS])
    blind = (work @ energy).reshape(-1, sources.shape[1])
    assert rank(blind) == 10
    full = inferred_algebra(tables, PEER)
    reduced = inferred_algebra(tables, [0, 1])
    assert full == [3, 6, 11, 12, 12] and reduced == [2, 3, 5, 6, 7]
    return dict(
        shape=list(tables[None].shape),
        certified_rank=25,
        work_only_rank=rank(blind),
        reconstructed_lie_dimensions=full,
        omit_port5_from_generators=reduced,
        selected_native_checks=16,
    )


def rates(values):
    return np.round(values / sum(values), 9).tolist()


def link_checks(graph):
    """Compare actual return with three same-apparatus hypotheses on the link."""

    def ready(q):
        return np.diag(np.exp((-0.5 + 1j) * (q - d.SCORES) / 16))

    positive = d.pulse(1, pi / 6)
    outgoing = positive @ ready(3.5) @ d.OPENING
    incoming = positive @ ready(3) @ outgoing
    end = d.basis(1).conj().T @ positive.conj().T @ np.diag([1, 1, 1, -1, -1]) @ ready(3.5)

    def predict(labels):
        return PHASE_WEIGHT * abs(end @ (np.exp(-1j * np.array(labels) / 3) * incoming)) ** 2

    y = np.array([1 / 3] * 3 + [-0.5] * 2)
    actual = compare(graph, (), return_link=True)
    predicted = predict(y)
    np.testing.assert_allclose(actual / sum(actual), predicted / sum(predicted), atol=1e-12, rtol=0)
    np.testing.assert_allclose(predicted, predict(y + 0.5), atol=1e-12, rtol=0)
    neutral = predict(np.zeros(5))
    electric = predict([1 / 3] * 3 + [0, -1])
    assert abs(rates(neutral)[0] - rates(actual)[0]) > 0.01
    assert abs(rates(electric)[4] - rates(actual)[4]) > 0.001
    return dict(
        native=rates(actual),
        joint_selection_probability=float(
            f"{float(offered(opening(graph), (), return_link=True)) * actual.sum():.8g}"
        ),
        shifted=rates(predict(y + 0.5)),
        scalar=rates(neutral),
        weak_split=rates(electric),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = d.graph()
    mesh = graph[0]
    assert all(sorted(mesh.port[(mesh.pair == h).any(axis=1)]) == list(PEER) for h in range(20))
    assert d.OFFER_WEIGHTS == (0.65, 0.25, 0.1)
    assert d.STRENGTH == 0.6 and d.BETA == 1 / 16
    law = opening(graph)
    active = d.ports.H[list(PEER)]
    gram = np.einsum("ijk,lkj->il", active, active).real
    np.testing.assert_allclose(gram, 0.8 + 1.2 * np.eye(3), atol=1e-12, rtol=0)
    plus = compare(graph, (0, 5))
    minus = compare(graph, (5, 0))
    assert abs(rates(plus)[4] - rates(minus)[4]) > 0.01
    return dict(
        home=0,
        receiver=1,
        active_ports=list(PEER),
        active_trace_gram_spectrum=np.round(np.linalg.eigvalsh(gram), 9).tolist(),
        hazard_all_five=str(touch(law, HOMES)),
        tomography=table_checks(graph),
        order_test=dict(
            first_0_then_5=rates(plus),
            first_5_then_0=rates(minus),
            joint_selection_probabilities=[
                float(f"{float(offered(law, w)) * values.sum():.8g}")
                for w, values in [((0, 5), plus), ((5, 0), minus)]
            ],
        ),
        link_return=link_checks(graph),
    )


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Duet current receipt changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
