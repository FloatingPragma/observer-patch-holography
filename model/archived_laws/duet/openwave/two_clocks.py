"""Two outside receivers after the last cancellation, at the second answer and at late ticks."""

from copy import deepcopy
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
import json
from math import exp, pi, sqrt
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext
import numpy as np

from .. import candidate as law
from ..quantum.instrument import Branch, event, pair_branches
from ..receipts import same
from . import free_invariants
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
LOAD = F(str(law.OFFER_WEIGHTS[0])) / 30  # both choices
BETA = law.BETA


def check(x, y):
    np.testing.assert_allclose(x, y, rtol=0, atol=1e-12)


def opening(graph, source):
    loads = np.ones(20, int)
    loads[0], loads[1] = 0, 2
    sim = law.ExponentialRepair(loads, *graph)
    sim.reserve2.fill(6)
    sim.hands[:] = np.eye(5)[4]
    sim.hands[0] = np.eye(5)[source]
    sim.hands[[2, 5]] = np.eye(5)[0]
    sim.energy2 = sim.total()
    sim.check()
    return sim


def strict(graph):
    """Sum all positive strict branches and verify the factorization at fixed setting."""
    sim = opening(graph, 4)
    offer = LOAD / touch(sim, {0, 1})
    assert offer == F(13, 125)
    work = np.array([2, 2, 11]) / 15
    phase4 = (2 + sqrt(3)) / 4

    def tags(p):
        return np.array([(1 - p) / 2, 0, 0, (1 - p) / 2, p])

    p = exp(BETA * (law.GAMMA - 3))
    arms = []
    for source, target in ((4, phase4), (3, 1 - phase4)):
        sim = opening(graph, source)
        psi = np.kron(sim.hands[0], sim.hands[1])
        for bit in (0, 1):
            op = event(sim, (0, 1), bit)
            assert sim.mesh.port[op.index] == 1
            ops, row = pair_branches(sim, op)
            assert row["outcome"] == "strict" and row["after"]["reserve2"] == [7, 7]
            assert row["after"]["electric"] == [1] and row["after"]["load"] == [1, 1]
            joint = np.zeros((3, 3, 5, 5))
            for key, a in ops.items():
                if key[:2] == (0, 0):
                    joint[key[2:]] = np.linalg.norm(a @ psi)**2
            check(joint.sum(), p**2)
            joint /= p**2
            check(joint, np.einsum("i,j,k,l->ijkl", work, work, tags(phase4), tags(target)))
        arms.append(dict(source=source, phase_at_1=tags(target).tolist(), upper=(1 + target) / 2))
    check(arms[0]["upper"] - arms[1]["upper"], sqrt(3) / 4)
    return dict(offer=float(offer), chance=float(offer) * p**2, arms=arms, work=work.tolist())


def immediate(graph, receiver, axis):
    """Independent control with no earlier question of 1 after strict, summing both answers."""
    rates = []
    for tag in (0, 3, 4):
        start = opening(graph, 4)
        start.hands[receiver] = np.eye(5)[axis]
        row, _ = start.compare(event(start, (0, 1), 0), Branch((0, 0, 2, 2, 4, tag)))
        assert row["outcome"] == "strict" and np.all(start.load == 1)
        assert max(abs(start.cycles.T @ start.electric)) == 1
        rate = 0.0
        for bit, left, right in product(range(2), repeat=3):
            sim = deepcopy(start)
            op = event(sim, (1, receiver), bit)
            result, answers = sim.compare(op, Branch((left, right)))
            assert result["before"] == result["after"]
            assert result["outcome"] == ("waiting" if left or right else "quiet")
            mass = answers[0]["probabilities"][left] * answers[1]["probabilities"][right]
            # The ready probability is independent of which setting next touches this home.
            _, replies = sim.compare(event(sim, (1, receiver), 0, "reserve"), Branch((1, 0)))
            assert replies[1]["home"] == receiver
            rate += mass * replies[1]["probabilities"][0] / 2
        rates.append(rate)
    check(rates[0], rates[1])
    return rates


def bounds(gate, per_opening):
    """Outward decimal bounds from exact port factors and the score extrema."""
    iv = MPIntervalContext()
    iv.dps = 35
    gamma = (3 + iv.sqrt(5)) / 2
    p, q = iv.exp(-iv.mpf(3) / 16), iv.exp(-iv.mpf(2) / 16)
    slope = p * (q - p) * 6 * (2 - iv.sqrt(3)) / 25 * iv.sqrt(3) / 4
    low = iv.exp((gamma - 4) / 16) - q
    high = iv.exp((gamma - 3) / 16) - iv.exp(-iv.mpf(4) / 16)
    factor = slope * gate.numerator / gate.denominator
    if per_opening:
        factor *= 13 * iv.exp((gamma - 3) / 8) / 125
    scale = 10**12
    lo = int((factor * low * scale).a)
    hi = int((factor * high * scale).b) + 1
    assert 0 < lo < factor * low * scale and hi > factor * high * scale
    return [lo / scale, hi / scale]


def stationary(graph):
    """Check mark inflow on the actual two-half budget, separately for each local sector."""
    sim = opening(graph, 4)
    sim.compare(event(sim, (0, 1), 0), Branch((0, 0, 2, 2, 4, 4)))
    assert sum(sim.reserve2 - 6) == 2 and np.all(sim.load == 1)
    algebra = free_invariants.algebra(sim.mesh)
    b = np.diag(np.exp(-BETA * law.SCORES))
    filters = []
    ready_rates = []
    for n in (0, 1, 2):
        sim.reserve2[[0, 1, 2]] = [8 - n, 6, 6 + n]
        sim.check()
        p, (r, w) = sim.readiness_amplitudes(sim.store_levels(2))
        alpha = exp(-BETA * (3 + n / 2))
        r, w = np.diag(r), np.diag(w)
        check(r @ b @ r.conj(), alpha * np.eye(5))
        check(w @ b @ w.conj(), b - alpha * np.eye(5))
        for port in (0, 1, 5):
            u = law.pulse(port, pi / 6)
            check(u @ r @ b @ r.conj() @ u.conj().T, alpha * np.eye(5))
            check(u[:3, 3:], 0)
        c = np.diag(r) / np.diag(w)
        assert 0 < abs(c[0]) < abs(c[1]) < abs(c[3])
        check(c[[2, 4]], c[[1, 3]])
        filters.append((r, w))
        ready_rates.append(p)
    # Check all possible price pairs and both directions at each listener.
    # Inflow for a marked ready home replaces outflow, including blocked donors.
    for half1, half2 in product(range(3), repeat=2):
        if half1 + half2 > 2:
            continue
        for i, j in ((1, 2), (1, 5)):
            sim.reserve2.fill(6)
            sim.reserve2[[0, i, j]] += [2 - half1 - half2, half1, half2]
            sim.check()
            for bit in (0, 1):
                op = event(sim, (i, j), bit, "reserve")
                out = deepcopy(sim)
                row = out.apply(op)
                if row["outcome"] == "transferred":
                    reverse = event(out, (i, j), 1 - bit, "reserve")
                    assert out.apply(reverse)["outcome"] == "transferred"
                else:
                    assert row["outcome"] == "empty_reserve"
                assert np.array_equal(out.reserve2, sim.reserve2)
                n, m = (x - 6 for x in row["before"]["reserve2"])
                k, end = (x - 6 for x in row["after"]["reserve2"])
                check(
                    np.outer(ready_rates[n], ready_rates[m]),
                    np.outer(ready_rates[k], ready_rates[end]),
                )
                # Ready at the observer, wait at the neighbour. This gives a mark
                # with no change of ledger. The prefix with both waiting does too.
                r, w = filters[m]
                a1 = np.kron(filters[n][1], r)
                a2 = a1 @ np.kron(filters[n][1], w)
                check(np.diag(a1)**2 / np.diag(a2), np.tile(np.diag(r) / np.diag(w), 5))
    counts = [190, 19, 1]
    for j in (2, 5):
        assert np.bincount([
            pair.count(j) for pair in combinations_with_replacement(range(sim.mesh.n), 2)
        ]).tolist() == counts
    alpha = np.exp(-BETA * np.array([3, 3.5, 4]))
    probs = counts * alpha / (counts @ alpha)
    t, d = [float(probs @ np.mean(np.array(ready_rates)[:, sl], axis=1))
            for sl in (slice(0, 3), slice(3, 5))]
    ratio = sum(counts * alpha**2) / sum(counts * alpha)
    check(t, ratio * (1 + 2 * exp(BETA)) / 3)
    check(d, ratio * exp(BETA * law.GAMMA))
    return dict(
        placements=counts, marked_price_weights=probs.tolist(), triplet=t, doublet=d,
        local_commutant=algebra,
    )


def listener(graph, home, release, late):
    sim = opening(graph, 4)
    # A shared load with 1 must be j's first question and follow the strict event at 1.
    # Only one listener is scored at a time. The other may have replied before release.
    fresh = touch(sim, {0, 1}) / touch(sim, {0, 1, home})
    gate = fresh * LOAD / touch(sim, {home})
    assert fresh == F(50, 67) and gate == fresh * F(26, 165)
    assert touch(sim, {0, 1}) == F(5, 24)
    port = int(sim.mesh.port[event(sim, (1, home), 0).index])
    assert port == {2: 0, 5: 5}[home]
    tilt = 6 * (2 - sqrt(3)) / 25
    for angle in (pi / 6, -pi / 6):
        check(1 - abs(law.pulse(port, angle)[0, 0])**2, tilt)
    rates = immediate(graph, home, 0)
    control = immediate(graph, home, 4)
    check(control, exp(BETA * (law.GAMMA - 3)))
    p, q = exp(-3 * BETA), exp(-2 * BETA)
    g, u = exp(-3.5 * BETA), exp(BETA * (law.GAMMA - 3.5))
    check(rates, p + p * (q - p) * tilt * np.array([(g + u) / 2, (g + u) / 2, u]))
    limited = (rates[2] - rates[0]) * sqrt(3) / 2
    early = bounds(gate, False)
    opening_rate = bounds(gate, True)
    assert early[0] < float(gate) * limited < early[1]
    assert opening_rate[0] < release["chance"] * float(gate) * limited < opening_rate[1]
    late_by_source = [
        float(gate) * sum(arm["phase_at_1"]) * late["triplet"] for arm in release["arms"]
    ]
    check(late_by_source, float(gate) * late["triplet"])
    return dict(
        home=home, port=port, tilt=tilt, matched_given_release=float(gate),
        early=early, per_opening=opening_rate,
        immediate_by_tag=rates, immediate_contrast=limited, doublet_control=control,
        late=late_by_source[0], late_contrast=late_by_source[0] - late_by_source[1],
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    assert (law.BETA, law.MINIMUM2) == (1 / 16, 6)
    check(law.GAMMA, (3 + sqrt(5)) / 2)
    graph = law.graph()
    release = strict(graph)
    late = stationary(graph)
    listeners = [listener(graph, j, release, late) for j in (2, 5)]
    return dict(release=release, stationary=late, listeners=listeners)


def verify():
    data = collect()
    if not same(data, json.loads(RECEIPT.read_text())):
        raise ValueError("Two-listener release changed")
    return data


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
