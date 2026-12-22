"""Check the density calculation against branch updates and the price-blind inverse."""

from copy import deepcopy
from math import comb

import numpy as np
import pytest

from ... import candidate as law
from . import channel as c, identify, infer


def opening(sign):
    load = np.ones(20, int)
    load[0], load[1] = 1 + sign, 1 - sign
    sim = law.ExponentialRepair(load, *law.graph())
    sim.hands[:] = np.eye(5)[4]
    sim.hands[0] = np.eye(5)[0]
    sim.reserve2.fill(6)
    sim.reserve2[[0, 4, 6]] = 7
    sim.energy2 = sim.total()
    sim.check()
    return sim


@pytest.mark.parametrize("sign", (1, -1))
def test_moving_hand_and_single(sign):
    # Compare each successful operation with all four native answers on
    # a path. Test the unconditional channel by summing failed attempts too.
    sim = opening(sign)
    rng = np.random.default_rng(42)
    assert sim.face_homes[10] == (3, 4, 7, 8, 17)
    assert sim.mesh.pair[[4, 1]].tolist() == [[0, 4], [0, 1]]
    assert np.linalg.norm(law.pulse(1, np.pi / 6)[1:, 0]) < 1e-12
    for h in (0, 4):
        halves = int(sim.reserve2[h])
        assert halves == sim.reserve2[4 - h]
        for j in (h, 4 - h):
            v = rng.normal(size=5) + 1j * rng.normal(size=5)
            if j == h:
                v[3:] = 0
            sim.hands[j] = v / np.linalg.norm(v)
        r, w = c.filters(halves)

        def pair(t, h):
            return np.kron(t.hands[h, :3], t.hands[4 - h])

        v = pair(sim, h)
        op = law.Opportunity("load", 4, int((h == 4) == (sign == 1)))
        successes = np.zeros((15, 15), complex)

        def run(answers):
            trial = deepcopy(sim)
            bill, replies = trial.compare(
                op, recorded_choices=[dict(answer=k) for k in answers]
            )
            return trial, replies, bill

        for work in law.LEVELS:
            for tag in range(5):
                trial, answers, bill = run(["ready", "ready", work, tag])
                assert bill["outcome"] == "odd"
                weights = [
                    answers[2]["probabilities"][law.LEVELS.index(work)],
                    answers[3]["probabilities"][tag],
                ]
                z = pair(trial, 4 - h)
                successes += np.prod(weights) * np.outer(z, z.conj())
        ready = v * np.kron(r[:3], r)
        pre = c.turn(sign, h) @ ready
        np.testing.assert_allclose(
            successes,
            c.apply(c.meter(h), np.outer(pre, pre.conj())) / np.vdot(pre, pre),
            atol=2e-13,
        )
        # Repeated failure products agree with summing the infinite series.
        refuse = np.zeros_like(successes)
        for i, j in ((r, w), (w, r), (w, w)):
            x = np.kron(i[:3], j)
            refuse += np.outer(x, x.conj())
        a = np.kron(r[:3], r)
        total = sum(refuse**j for j in range(80)) * np.outer(a, a.conj())
        np.testing.assert_allclose(c.repeat(halves), total, atol=1e-13)
        sim = trial


@pytest.mark.parametrize("sign", (1, -1))
def test_delay_table_recovers_rates_and_both_phases(sign):
    rates, b, t = c.reduced(sign)
    assert abs(b[2] + 1j * b[3]) > 0.45
    pq, ready, wait = identify.recover(lambda n, k: c.probabilities(sign, n, k))
    np.testing.assert_allclose(pq, rates[:2], rtol=0, atol=3e-11)
    assert ready == pytest.approx(np.cos(t), abs=5e-10)
    assert wait == pytest.approx(1, abs=5e-10)
    assert np.isclose(t, 1 / 16)
    for n in (20, 64, 100):
        direct = np.array([c.probabilities(sign, n, k) for k in range(n + 1)])
        assert direct[:, 0].sum() == pytest.approx(1, abs=1e-12)
        fit = dict(angle=t, coefficients=[b, b])
        panel = np.array([[sign, n, k, 0] for k in range(n + 1)])
        predicted = infer.probabilities(panel, rates[[0, 1, 2, 2]], "ready", fit)
        np.testing.assert_allclose(
            direct[:, 1] / direct[:, 0], predicted, rtol=0, atol=1e-12
        )


def test_other_phase_laws_and_missing_visibility():
    # Entirely different rates, angular steps and detector. This test
    # requires the inverse to work without a native clock constant.
    p, q = 0.63, 0.88

    def prob(n, k):
        w = n - k
        a = 0.37 * p**k * (1 - p) ** w
        b = 0.63 * q**k * (1 - q) ** w
        tag = 0.5 * (a + b) + 0.72 * np.sqrt(a * b) * np.cos(0.2 * k - 0.35 * w + 0.41)
        return comb(n, k) * (a + b), comb(n, k) * tag

    rates, ready, wait = identify.recover(prob)
    np.testing.assert_allclose(rates, [p, q], atol=1e-10)
    np.testing.assert_allclose([ready, wait], np.cos([0.2, 0.35]), rtol=0, atol=1e-8)
    with pytest.raises(ValueError):
        identify.cosine([0.0] * 6, p, q)
    with pytest.raises(ValueError):
        identify.levels([0.125, 0.375, 0.375, 0.125])
