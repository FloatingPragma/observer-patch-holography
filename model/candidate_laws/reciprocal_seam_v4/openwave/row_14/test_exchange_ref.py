"""Exact first comparison and independent two-label predictions after one visit."""

from fractions import Fraction as F
from itertools import product
import json
from math import hypot, pi, sin
from pathlib import Path

import numpy as np

from . import exchange_ref as x

DATA = json.loads(Path(x.__file__).with_suffix(".json").read_bytes())


def test_electric_and_signs():
    # Choosing the weak member left/right with equal probabilities cancels
    # every incoming flux. These quadratics agree on three values, hence all.
    for w in (0, -3):
        for f in (-1, 0, 1):
            left = (f + w) ** 2 + (f + w + 1) ** 2
            r = (f + 1) ** 2 + (f + 2) ** 2
            c = (f + 1) ** 2 + (f + 1 + w) ** 2
            assert left + r - 2 * c == 2 * (1 - w)
    assert (2 * F(8, 3) + F(2, 3)) / 108 == F(1, 18)
    assert (F(8, 3) + 2 * F(2, 3)) / 108 == F(1, 27)
    assert F(1, 18) - F(1, 27) == F(1, 54)
    swaps = x.e.m.colour()
    for k in (0, 2, 4):
        np.testing.assert_allclose(swaps[k][:, 0], -np.eye(5)[:, 0], rtol=0, atol=1e-14)


def first(p, minority, centre, fixed):
    # Incoming field is fixed by all earlier labels. A relative minus
    # on C,W and W,C changes the electric response by the factor d/g.
    field = 0
    choices = [(1, 1, 1)] if centre else list(product(range(3), repeat=3))
    for choice in choices:
        word = x.e.m.word(choice, p, minority)
        q = np.array([0, *np.array([0, 1, 1, 1, 0, -3])[list(word)], 0])
        cuts = q.cumsum()
        field += cuts @ cuts / 108
        for k in [4, 8] if fixed else [0, 4, 8]:
            d = ((cuts[k] - q[k] + q[k + 1]) ** 2 - cuts[k] ** 2) / 216
            g = pi / 4
            w = hypot(g, d)
            field += 2 * d * (g * sin(w) / w) ** 2 * (d / g if k and not centre else 1)
    return field / len(choices)


def rate(guide, name, t):
    return np.array(DATA[guide][name][t]) / DATA["unit"]


def gap(guide, t, layer=0, ref="centre"):
    v = rate(guide, "spread", t) - rate(guide, ref, t)
    m = len(DATA["layers"][layer]) - int(guide == "parked")
    return v[:, 0] * 244 / 108 + pi / 2 * m * v[:, 2 + layer]


def test_readings():
    x.verify(x.read(), DATA)
    assert DATA["stops"] == [0, 1, 4]
    assert DATA["layers"] == [[8, 4, 0], [9, 3, 7, 1], [6, 10, 2], [5]]
    for guide in ("mobile", "parked"):
        for i, name in enumerate(("spread", "centre")):
            table = rate(guide, name, 1)
            for p, j in product(range(2), range(3)):
                expected = first(p, j, i == 1, guide == "parked")
                assert abs(table[p * 5 + j, 0] * 244 / 108 - expected) < 2e-10
            initial = rate(guide, name, 0)
            assert np.max(abs(initial[:, 1] - (1 if i == 0 else 1 / 27))) < 1e-10
        target = pi / 2 + np.repeat([1 / 18, 1 / 27], 5)
        for t in (0, 1):
            np.testing.assert_allclose(gap(guide, t), target, rtol=0, atol=1e-9)
        second = gap(guide, 1, 1)
        assert second[1] - second[6] < -0.023
        final = gap(guide, 2)
        diff = final[:5] - final[5:]
        assert diff[3] > 0.032 and diff[4] < -0.016
        if guide == "parked":
            assert diff[:3].min() > 0.015
            assert rate(guide, "spread", 2)[:, 1].min() > 0.10
        else:
            assert diff[2] < -0.354
            assert rate(guide, "spread", 2)[:, 1].max() < 0.030
    ends = gap("mobile", 0, ref="ends")
    np.testing.assert_allclose(ends[:5] - ends[5:], -1 / 108, rtol=0, atol=1e-9)
    assert 4 * (244 / 108 + 2 * pi) * 0.0001 < 0.00342
