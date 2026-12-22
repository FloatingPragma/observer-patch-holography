"""Check the inference, the native transfer instrument and an ambivalent detector."""

from itertools import product

import numpy as np
import pytest
from scipy.stats import binom

from .. import candidate as d
from . import work_clock as w
from . import work_readings as records
from .instrument import Branch, event, pair_branches


def test_all_compatible_score_and_price_pairs():
    # Calibrate with actual sharp input responses, including both repeated scores.
    sim = records.opening(21372000)
    ask = event(sim, (0, 6), 1, "reserve")
    answers = {}
    for q, i in product(w.PRICES2, range(5)):
        sim.reserve2[0] = q
        sim.energy2 = sim.total()
        sim.hands[0] = np.eye(5)[i]
        _, replies = sim.compare(ask, Branch((0, 0)))
        p = replies[0]["probabilities"][0]
        g = (0, 1, 1, d.GAMMA, d.GAMMA)[i]
        assert abs(p - w.rate(q, g)) < 1e-14
        answers[q, g] = round(w.QUESTIONS * p)

    checked = 0
    for (x, g), (y, h) in product(answers, repeat=2):
        if (g == 1) != (h == 1):
            continue
        a, b = answers[x, g], answers[y, h]
        assert w.forecast(a, b) == dict(change2=y - x)
        assert w.forecast(a, b, g == 1) == dict(change2=y - x, before2=x, after2=y, payments=y - 6)
        checked += 1
    assert checked == 125
    assert answers[6, 0] == answers[8, 1]
    assert w.forecast(answers[6, 1], answers[6, d.GAMMA]) is None
    with pytest.raises(ValueError):
        w.forecast(-1, 1)
    with pytest.raises(ValueError):
        w.forecast(1, 1, 1)


def test_tail_bounds_and_coherence_cost():
    n = w.QUESTIONS
    for flag in (None, False, True):
        # Independent binomial CDF, without the analytic geometric envelope.
        ps = sorted({w.rate(q, g) for q, g in product(w.PRICES2, w.levels(flag))})
        cuts = [n * (p + q) / 2 for p, q in zip(ps, ps[1:])]
        risks = []
        for p, lo, hi in zip(ps, [-1] + cuts, cuts + [n + 1], strict=True):
            risks.append(binom.cdf(lo, n, p) + binom.sf(np.ceil(hi) - 1, n, p))
        assert max(risks) < w.error_bound(flag)
    assert 2 * w.error_bound() < 0.025
    assert 2 * max(w.error_bound(False), w.error_bound(True)) < 2e-11
    assert w.tick_bound() < 1.1e-11
    assert max(w.overlap(q, 0, 1) for q in w.PRICES2) < 1.2e-43


def test_middle_bit_on_all_native_crossing_branches():
    middle = np.diag([0, 1, 1, 0, 0])
    incoming = np.kron(middle, np.eye(5))
    outgoing = np.kron(np.eye(5), middle)
    for sign, stop in product((-1, 1), (False, True)):
        sim = records.opening(21372000)
        sim.load[0] = 1 + sign * stop
        sim.load[1] = 1 - sign
        sim.initial = sim.load.copy()
        sim.energy2 = sim.total()
        op = event(sim, (0, 1), int(sign < 0))
        operators, row = pair_branches(sim, op)
        assert row["outcome"] == ("strict" if stop else "odd")
        for key, op in operators.items():
            if any(key[:2]):
                np.testing.assert_allclose(op @ incoming, incoming @ op, atol=1e-13)
                continue
            selected = op * int(key[-1] in (1, 2))
            np.testing.assert_allclose(op @ incoming, selected, atol=1e-13)
            np.testing.assert_allclose(outgoing @ op, selected, atol=1e-13)


def test_nonaxial_control_has_a_common_clock_record():
    # A different contact admits two different changes at identical clock rates.
    examples = []
    for stop in (True, False):
        loads = np.ones(20, int)
        loads[0], loads[6] = int(not stop), 2
        sim = d.ExponentialRepair(loads, *d.graph())
        sim.reserve2[[1, 15]] = d.MINIMUM2
        sim.reserve2[0] = 7 if stop else 9
        sim.energy2 = sim.total()
        sim.hands[0] = np.eye(5)[int(not stop)]
        sim.hands[6] = np.eye(5)[4]

        def probe(pair):
            row, replies = sim.compare(event(sim, pair, 1, "reserve"), Branch((0, 0)))
            assert row["outcome"] == "empty_reserve"
            return replies[0]["probabilities"][0]

        pre = probe((0, 1))
        branch = Branch((0, 0, 0, 1, 4, 1) if stop else (0, 0, 1, 1))
        row, replies = sim.compare(event(sim, (0, 6), 1), branch)
        assert replies[-1]["home"] == 6 and replies[-1]["answer"] == 1
        assert replies[-1]["probabilities"][1] > 1e-4
        post = probe((6, 15))
        examples.append((pre, post, row["after"]["reserve2"][1] - row["before"]["reserve2"][0]))
    np.testing.assert_allclose(examples[0][:2], examples[1][:2], rtol=0, atol=1e-13)
    assert [r[2] for r in examples] == [1, -1]


def test_receipt_and_short_native_replays():
    assert len(records.verify()) == 8
    for seed in records.PANEL:
        row = records.trial(seed, n=12)
        assert row["after2"] == 6 + row["received2"]
        assert row["received6"] == 2 * int(row["crossing"] == "strict")
