"""What a Duet home can infer from ready and wait alone after settlement."""

import json
from fractions import Fraction as F
from math import pi, sqrt
from pathlib import Path

import numpy as np

from .. import candidate as duet
from ..receipts import same
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")


def above(n, k, p):
    """Exact probability of at least k successes in n Bernoulli(p/1000) trials."""
    term = total = p**n
    for j in range(n - k):
        term, remainder = divmod(term * (n - j) * (1000 - p), (j + 1) * p)
        assert remainder == 0
        total += term
    return F(total, 1000**n)


def envelope(n, k, max_price, high, overlap):
    """Prove the probability and branch-overlap bounds with rational arithmetic."""
    low = 883
    # exp(-1/8) < 1-1/8+1/128. For the doublet use gamma > 2.618.
    assert 1 - F(1, 8) + F(1, 128) < F(low, 1000)
    assert F(2236, 1000) ** 2 < 5
    x = (max_price - F(2618, 1000)) / 16
    assert 0 < x < 1 and 1 - x + x**2 / 2 - x**3 / 6 > F(high, 1000)
    false_high = above(n, k, low)
    false_low = 1 - above(n, k, high)
    assert 0 < max(false_high, false_low) < F(8, 100000)
    # sqrt(a)+sqrt(b) < overlap
    a = F(high * low, 10**6)
    b = F((1000 - high) * (1000 - low), 10**6)
    assert overlap**2 > a + b and (overlap**2 - a - b) ** 2 > 4 * a * b
    assert overlap**n < F(1, 1000)
    return dict(
        questions=n,
        doublet_threshold=k,
        triplet_as_doublet_bound=float(false_high),
        doublet_as_triplet_bound=float(false_low),
        equal_prior_disagreement_bound=float(false_high + false_low),
        normalized_mean_coherence_bound=float(overlap**n),
    )


def opening(graph, strict=False):
    loads = np.ones(graph[0].n, int)
    if strict:
        loads[:2] = [0, 2]
    law = duet.ExponentialRepair(loads, *graph)
    law.reserve2[:] = duet.MINIMUM2
    law.energy2 = law.total()
    law.check()
    return law


def check_turns(graph):
    law = opening(graph)
    assert duet.MINIMUM2 == 6 and duet.BETA == 1 / 16
    assert duet.HAND_ENERGIES == ((0, 0), (1, 0), (1, 0), (0, 1), (0, 1))
    np.testing.assert_allclose(np.linalg.norm(duet.OPENING[3:]) ** 2, 0.5, atol=1e-12, rtol=0)
    group = duet.DOUBLET
    ports = [0, 1, 5]
    for home in range(law.mesh.n):
        incident = np.any(law.mesh.pair == home, axis=1)
        assert sorted(law.mesh.port[incident]) == ports
    for port in ports:
        for angle in (pi / 6, -pi / 6):
            u = duet.pulse(port, angle)
            np.testing.assert_allclose(group @ u, u @ group, atol=1e-12, rtol=0)
    det = np.linalg.det(duet.ports.P[ports, :3, :3].sum(axis=0))
    np.testing.assert_allclose(det, 2 * ((1 - 1 / sqrt(5)) / 2) ** 3, atol=1e-12, rtol=0)
    # A lower score is not itself a persistent label. Compare two native turns.
    ready = []
    for v in (1, 6):
        sample = opening(graph)
        sample.hands[0] = np.eye(5)[0]
        edge = sample.mesh.pair.tolist().index([0, v])
        ask = duet.Opportunity("load", edge, 1)
        for _ in range(2):
            row, reports = sample.compare(ask, recorded_choices=[dict(answer="ready")] * 2)
            assert row["outcome"] == "quiet"
        ready.append(reports[0]["probabilities"][0])
    assert ready[1] - ready[0] > 0.003
    # A proposed sharp odd-exchange meter would distinguish these preparations.
    # On the settled law all four input rays yield exactly the same ready rate.
    odd = []
    for partner in (3, 4):
        sample = opening(graph)
        sample.hands[:2] = np.eye(5)[[3, partner]]
        u, v = sample.hands[:2]
        odd.append(float((1 - abs(np.vdot(u, v)) ** 2) / 2))
    assert odd == [0, 0.5]
    return dict(
        lower_determinant=float(det.real),
        next_ready_after_01_or_06=ready,
        hypothetical_odd_exchange_33_or_34=odd,
    )


def unrestricted(graph, n, k):
    """All local histories for a separate preparation with upper neighbours."""
    law = opening(graph)
    law.hands[1:] = np.eye(5)[3]
    rates, (ready, wait) = law.readiness_amplitudes(law.store_levels(0))
    p = rates[3]
    x = duet.OFFER_WEIGHTS[0] / 60 * p / float(touch(law, {0}))

    def channel(op):
        return np.kron(op, op.conj())

    # Conditional on a ready, each joint quiet turn needs its partner's ready.
    turns = (1 - 6 * x) * np.eye(9, dtype=complex)
    for port in [0, 1, 5]:
        for angle in [-pi / 6, pi / 6]:
            turns += x * channel(duet.pulse(port, angle)[:3, :3])
    yes = turns @ channel(np.diag(ready[:3]))
    no = channel(np.diag(wait[:3]))
    trace = np.eye(3).ravel()
    np.testing.assert_allclose(trace @ (yes + no), trace, atol=1e-12, rtol=0)

    # Compute the lower-sector joint records for two windows, without resetting.
    def split(state):
        # Bin 0 through n-k waits. Overflow in its own final bin.
        bins = np.zeros((n - k + 2, 9), complex)
        bins[0] = state
        for _ in range(n):
            passed = bins @ yes.T
            missed = bins @ no.T
            passed[1:] += missed[:-1]
            passed[-1] += missed[-1]
            bins = passed
        return bins[-1], bins[:-1].sum(axis=0)

    ray = law.hands[0, :3] * sqrt(2)
    lower = split(np.outer(ray, ray.conj()).ravel())
    pair = np.array([[trace @ z for z in split(y)] for y in lower])
    assert np.max(abs(pair.imag)) < 1e-12
    # The doublet is Bernoulli at every question, regardless of the turns.
    term = hit = p**n
    for j in range(n - k):
        term *= (n - j) * (1 - p) / ((j + 1) * p)
        hit += term
    mixed = 0.5 * (pair.real + np.outer([1 - hit, hit], [1 - hit, hit]))
    assert abs(mixed.sum() - 1) < 1e-12 and mixed.min() > 0
    return dict(
        triplet_as_doublet=float(pair.real[1].sum()),
        doublet_as_triplet=float(1 - hit),
        two_labels_triplet_first=mixed.tolist(),
        disagreements=float(mixed[0, 1] + mixed[1, 0]),
    )


def strict_labels(graph):
    """Positive native preparations after the first question shared by 0 and 1."""
    weights = []
    signs = []
    for phase in range(5):
        law = opening(graph, strict=True)
        event = duet.Opportunity("load", law.mesh.pair.tolist().index([0, 1]), 1)
        answers = ["ready", "ready", 3, 3, phase, 4]
        row, reports = law.compare(event, recorded_choices=[dict(answer=a) for a in answers])
        assert row["outcome"] == "strict" and row["after"]["reserve2"] == [7, 7]
        assert np.all(law.load == 1) and max(abs(law.cycles.T @ law.electric)) == 1
        ray = duet.basis(0)[:, phase]
        assert abs(abs(ray.conj() @ law.hands[0]) - 1) < 1e-12
        prob = duet.OFFER_WEIGHTS[0] / 60 / float(touch(law, {0, 1}))
        for report, i in zip(reports, [0, 0, 2, 2, phase, 4], strict=True):
            prob *= report["probabilities"][i]
        assert prob > 0
        weights.append(prob)
        if phase in (0, 3):
            # Same future comparisons after opposite native signs, including a wait.
            rates = []
            for partner, reply in [(6, "ready"), (4, "wait"), (4, "ready"), (1, "ready")]:
                edge = law.mesh.pair.tolist().index([0, partner])
                _, reports = law.compare(
                    duet.Opportunity("load", edge, 1),
                    recorded_choices=[dict(answer=reply), dict(answer="ready")],
                )
                rates.append(reports[0]["probabilities"][0])
            signs.append(rates)
    np.testing.assert_allclose(signs[0], signs[1], atol=1e-12, rtol=0)
    return dict(
        plus=weights[0],
        triplet=weights[1] + weights[2],
        minus=weights[3],
        doublet=weights[4],
        next_ready_for_either_sign=signs[0],
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    graph = duet.graph()
    floor = envelope(384, 362, 3, 976, F(9814, 10000))
    native = envelope(4608, 4152, 4, 917, F(9984, 10000))
    trial = unrestricted(graph, floor["questions"], floor["doublet_threshold"])
    assert trial["triplet_as_doublet"] < floor["triplet_as_doublet_bound"]
    assert trial["doublet_as_triplet"] < floor["doublet_as_triplet_bound"]
    assert trial["disagreements"] < floor["equal_prior_disagreement_bound"]
    return dict(
        checks=check_turns(graph),
        floor=floor,
        upper_neighbours=trial,
        strict_labels=strict_labels(graph),
        after_strict=native,
    )


def verify():
    out = collect()
    if not same(out, json.loads(RECEIPT.read_text())):
        raise ValueError("Settled-sector receipt changed")
    return out


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
