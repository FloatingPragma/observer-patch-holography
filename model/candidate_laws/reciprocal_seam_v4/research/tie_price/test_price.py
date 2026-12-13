from itertools import product
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np
from sympy import I, Integer, cancel, symbols

from ..strings.study import phases
from .study import low, prices, report, ring, threshold, tie


def test_receipt_and_reversal():
    record = report()
    assert record == json.loads(Path(__file__).with_name("result.json").read_text())
    assert record["ring"][1]["reversed_largest_matrix_change"] == 2


def test_tag_order_and_local_braid():
    for w in product(range(4), repeat=3):

        def apply(steps, w=w):
            for j in steps:
                w = tie(w, j)
            return w

        assert apply((0, 1, 0)) == apply((1, 0, 1))
        assert tuple(filter(bool, apply((0, 1, 0)))) == tuple(filter(bool, w))


def test_local_density_table():
    h = symbols("h")
    for s, sigma in enumerate((1, -1)):

        def value(word, s=s):
            a = Integer(1)
            # The leftmost tag on this triple has parameter h.
            for j, pos in enumerate(k for k, b in enumerate(word) if b):
                k = h + j
                ratios = ((k - 1 - I) / k, (k - 1) / (k - I))
                for step in range(pos):
                    a *= ratios[(step + s) % 2]
            return a

        for word in product((0, 1), repeat=3):

            def term(steps, word=word):
                for j in steps:
                    word = tie(word, j)
                return value(word)

            actual = (
                3 * term(())
                - term((0,))
                - term((1,))
                - term((0, 1, 0))
                + sigma * I * (term((0, 1)) - term((1, 0)))
            )
            expected = Integer(0)
            for j, pos in enumerate(k for k, b in enumerate(word) if b):
                u = h + j - (1 - s) * I
                expected += (2 / u, 2 / u - 2 / (u - 1), -2 / (u - 1))[pos]
            assert cancel(actual - expected * value(word)) == 0


def test_measurement_controls():
    words, _, (qe, qo) = ring(6)
    q = (qe + qo) / 2
    uniform = np.array([sum(w) == 1 for w in words], float) / sqrt(6)
    np.testing.assert_allclose(q @ uniform, 0, atol=1e-14)
    assert q[0, 0] == 0
    assert q[1, 1] == 3
    alternating = words.index((0, 1, 0, 1, 0, 1))
    assert q[alternating, alternating] == 6


def test_breakup_and_both_branches():
    for n in (2, 3, 4, 9, 15):
        for k in np.linspace(0.1, pi, 25):
            y = 1 - abs(np.cos(k / 2))
            assert 4 * y / n - 1e-14 <= low(n, k) < threshold(n, k)
            for m in range(1, n):
                for a in np.linspace(-pi, pi, 21):
                    assert low(m, a) + low(n - m, k - a) >= threshold(n, k) - 1e-12
        for t in (0.5, (1 + sqrt(n * n + 1)) / 2, n + 1, -n):
            k = np.angle(phases(n, t)[0])
            q = prices(n, t).mean()
            if abs(t - 0.5) >= sqrt(n * n + 1) / 2:
                np.testing.assert_allclose(q, low(n, k), atol=1e-12)
            else:
                assert q >= low(n, k) - 1e-12
        assert threshold(n, 0) == 0 < prices(n, 0.5).mean()
