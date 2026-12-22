"""How specifying the turns can preserve a conditional clock reading. See RETURNS.md."""

from copy import deepcopy
from math import cos, exp, log, log10, pi, sin

import numpy as np

from .. import candidate as d
from ..openwave.release import touch
from .instrument import Branch, event


def opening():
    # Observer 0 and home 1 are single. A double waits at 6.
    loads = np.ones(20, int)
    loads[6] = 2
    sim = d.ExponentialRepair(loads, *d.graph())
    sim.reserve2.fill(7)
    sim.hands[:] = np.eye(5)[4]
    # Fix the ray in the Chime frame, independent of the eigensolver's
    # choice of basis inside the degenerate score-one plane.
    u = np.cross(d.ports.N[1], [0, 0, 1])
    sim.hands[0] = d.FRAME.conj().T @ np.r_[u, 0, 0]
    sim.energy2 = sim.total()
    sim.check()
    sim.budget_check()
    return sim


def quiet(law, bit, wait=0):
    rec, r = law.compare(event(law, (0, 1), bit), Branch((0, wait)))
    assert rec["before"] == rec["after"] and r[0]["answer"] == "ready"
    assert rec["outcome"] == ("waiting" if wait else "quiet")
    if not wait:
        assert rec["port"] == 1
    return float(r[0]["probabilities"][0] * r[1]["probabilities"][wait])


def endpoint(law):
    new = deepcopy(law)
    # Work 0 is read before the phase. Complete with a positive phase
    # branch, since tag 4 has zero support for this pure triplet.
    row, r = new.compare(event(new, (0, 6), 1), Branch((0, 0, 0)))
    assert row["outcome"] == "odd" and row["port"] == 0 and row["after"]["load"] == [2, 1]
    assert r[2]["home"] == 6 and r[2]["kind"] == "work"
    return (
        r[2]["probabilities"][0],
        r[0]["probabilities"][0] * r[1]["probabilities"][0],
    )


def late_calls():
    """A fixed test on the sender's clock for the free refund in RETURN_TIME.md."""
    share = 13 / 165
    high = share * exp(-2 / 16)
    doublet = share * exp((d.GAMMA - 3) / 16)
    floor = (1 - high) ** 20
    fixed = (1 - doublet) ** 20
    # Outward rounding leaves both error bounds below 1/1000.
    assert fixed < 0.201698 < 1796 / 8192 < 0.236617 < floor

    def tail(count, p):
        fraction = count / 8192
        divergence = fraction * log(fraction / p)
        divergence += (1 - fraction) * log((1 - fraction) / (1 - p))
        return exp(-8192 * divergence)

    return dict(
        triplet_min=floor,
        doublet=fixed,
        false_triplet=tail(1796, 0.201698),
        false_doublet=tail(1795, 0.236617),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions for the finite checks")
    base = opening()
    op = float(d.OFFER_WEIGHTS[0] / 60)
    repeat = op / float(touch(base, {0, 1, 6}))
    finish = op / float(touch(base, {0, 6}))
    z, reference = endpoint(base)
    pulse = deepcopy(base)
    q = quiet(pulse, 1)
    for _ in range(2):
        quiet(pulse, 1)
    y = endpoint(pulse)[0]
    for _ in range(3):
        quiet(pulse, 1)
    x = endpoint(pulse)[0]
    A, B = (z + x) / 2, (z - x) / 2
    C = y - A
    assert np.hypot(B, C) > 1e-5

    def predicted(n):
        return A + B * cos(n * pi / 6) + C * sin(n * pi / 6)

    records = []
    for bit in (1, 0):
        trial = deepcopy(base)
        for n in range(25):
            p, r = endpoint(trial)
            assert abs(r - reference) < 1e-12
            assert abs(p - predicted((2 * bit - 1) * n)) < 1e-12
            records.append(
                dict(
                    bit=bit,
                    prior_ticks=n,
                    work0=p,
                    log10_per_opening=n * log10(q * repeat) + log10(r * finish),
                )
            )
            assert abs(quiet(trial, bit) - q) < 1e-12

    # Include the terminal readiness in both the joint and selection
    # probabilities. Mix the two preparations *before* conditioning.
    ground = deepcopy(base)
    ground.hands[0] = np.eye(5)[0]
    g, _ = endpoint(ground)

    def totals(trial, n, choices):
        if n == 0:
            work, retained = endpoint(trial)
            return retained * np.array([work, 1.0])
        total = np.zeros(2)
        for bit, wait, weight in choices:
            child = deepcopy(trial)
            chance = quiet(child, bit, wait)
            total += weight * chance * totals(child, n - 1, choices)
        return total

    def rates(initial, choices):
        return np.array([totals(initial, n, choices) for n in range(7)])

    signs = rates(base, [(1, 0, 0.5), (0, 0, 0.5)])
    both = [(1, 0, 1.0), (1, 1, 1.0)]
    plane = rates(base, both)
    axis = rates(ground, both)
    marginal = signs[:, 0] / signs[:, 1]
    mixed = (plane[:, 0] + axis[:, 0]) / (plane[:, 1] + axis[:, 1])

    # The common proposal weights cancel. Check the selection odds
    # separately so treating the surviving mixture as 50:50 would fail.
    n = np.arange(7)
    d1 = exp((d.GAMMA - 3.5) / 16)
    factor = 1 - d1 + d1 * np.exp(1j * pi / 6)
    odds = np.exp(-(n + 1) / 16)
    moving = A + ((B - 1j * C) * factor**n).real

    def check(a, b):
        np.testing.assert_allclose(a, b, rtol=0, atol=2e-12)

    check(signs[:, 1], reference * q**n)
    check(marginal, A + B * cos(pi / 6) ** n)
    check(plane[:, 1], reference * exp(-2.5 / 16) ** n)
    check(axis[:, 1] / plane[:, 1], odds)
    check(mixed, (moving + odds * g) / (1 + odds))
    return dict(
        mean=A,
        cosine=B,
        sine=C,
        retain=q * repeat,
        forward=records[:25],
        reverse=records[25:],
        marginal=marginal.tolist(),
        mixed=mixed.tolist(),
        ground=g,
        late=late_calls(),
    )


if __name__ == "__main__":
    print(collect())
