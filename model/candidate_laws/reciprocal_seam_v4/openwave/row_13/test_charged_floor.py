"""Check the analytical speed bound, sharp readout and all binary packet routes."""

from fractions import Fraction as Q
import json
from itertools import combinations
from math import sqrt

import numpy as np

from . import charged_floor as c


def test_receipt_and_single_contact():
    # Unlike bits change the flux by at most 3, both readings lie in [-6,6].
    assert (
        max(abs(x * x - y * y) for x, y in combinations(range(-6, 7), 2) if y - x <= 3)
        == 27
    )
    w2 = Q("0.7854") ** 2 + Q(1, 64)
    sinc = 1 - w2 / 6 + w2**2 / 120 - w2**3 / 5040
    assert (Q("0.78539") * sinc) ** 2 > 1 - Q(71, 100) ** 2
    raw = json.loads(c.OUT.read_text())
    result = c.report()
    for side in "NP":
        for field, v in result["cases"][side].items():
            np.testing.assert_allclose(raw["cases"][side][field], v, atol=1e-13, rtol=0)
        assert (
            abs(result["cases"][side]["hit"] - result["cases"][side]["prediction"])
            < 1e-13
        )
        assert result["cases"][side]["hit"] > 0.4999
        assert result["cases"][side]["blocked"] < 1e-20
    assert raw["manifest"] == result["manifest"]


def test_compact_routes():
    # Independent projection bounds by binary propagation on a 17-seat path.
    # Sweep both ways in rank order, allowing the two packets to touch.
    for width in (3, 4):
        origins = {
            (i, j): sum(1 << a for a in [*range(i, i + width), *range(j, j + 4)])
            for j in range(width, 14)
            for i in range(j - width + 1)
        }
        for slots in ([i % 7 for i in range(16)], [6 - i % 7 for i in range(16)]):

            def possible(start, n, new):
                if start == new:
                    return True
                if abs(start - new) != 1:
                    return False
                x = min(start, new)
                window = slots[x : x + n]
                return window == sorted(window, reverse=new > start)

            order = sorted(range(16), key=slots.__getitem__)
            for (i, j), x in origins.items():
                weights = {x: 1.0}
                for edge in order:
                    y = {}
                    for word, r in weights.items():
                        if (word >> edge ^ word >> (edge + 1)) & 1:
                            y[word] = r * 0.71
                            y[word ^ (3 << edge)] = r / sqrt(2)
                        else:
                            y[word] = r
                    assert len(y) == len(weights) + sum(
                        (w >> edge ^ w >> (edge + 1)) & 1 for w in weights
                    )
                    weights = y
                for (a, b), word in origins.items():
                    if word not in weights:
                        continue
                    assert possible(i, width, a) and possible(j, 4, b)
                    inner = int(min(j - i, b - a) > width)
                    left = (
                        (0.354 if width == 3 else 0.25)
                        if i != a
                        else 0.71 ** (inner + int(i > 0))
                    )
                    right = 0.25 if j != b else 0.71 ** (inner + int(j < 13))
                    assert weights[word] <= left * right + 1e-12
