"""A direct arrival-window test and a geometry check independent of the fit."""

import json
from fractions import Fraction as F
from math import sqrt

import numpy as np
from scipy.integrate import quad

from . import clock_window as w


def test_pair_join():
    def blocks(items, step):
        for i in range(0, len(items), step):
            ids = np.array(items[i : i + step])
            yield ids, ids + 1, ids % 3

    x = [1, 3, 7, 8, 10, 22, 39, 40, 60, 61]
    y = [3, 4, 6, 7, 10, 11, 12, 13, 14, 20, 21, 24, 25, 28, 40, 60, 90]
    for i in (1, 2, 5, 10):
        for j in (1, 2, 4, 6):
            got = [v for k, *_ in w.pairs(blocks(x, i), blocks(y, j)) for v in k]
            assert got == sorted(set(x) & set(y))


def test_two_clocks():
    record = w.read()
    assert record == json.loads(w.FILE.read_bytes())
    d = record["home"]
    lo, hi = map(F, record["alpha_open"])
    assert lo == F(10223, 10236) and hi == F(6512, 6509)
    assert F(record["compactness_limit"]) == F(531934, 105041663)
    witnesses = record["common"]["witnesses"]
    assert (
        record["common"]["count"]
        == json.loads(w.PANEL.read_bytes())["shared_origins"] - 2
    )
    for alpha in (lo, F(999, 1000), F(1), F(10001, 10000), hi):
        length = (1 + alpha) * d / 2
        beta = d - length
        for i, (_, a, b, _, _) in enumerate(witnesses):
            minimum = max(0, a - 1 - (beta + alpha * b), beta + alpha * (b - 1) - a)
            assert (minimum < length) == (alpha != (lo, hi)[i])
            if minimum >= length:
                continue
            epsilon = min(F(1, 4), alpha / 4, (length - minimum) / 3)
            y = max(a - 1 + epsilon, min(a, beta + alpha * b))
            z = max(beta + alpha * (b - 1) + epsilon, min(beta + alpha * b, y))
            start = (y + z - length) / 2
            first = (y - z + length) / 2
            assert 0 < first < length
            assert a - 1 < start + first <= a
            assert b - 1 < (start + length - first - beta) / alpha <= b


def test_radial_survey():
    for row in w.read()["examples"]:
        m = row["mass_length"]
        r = row["radius"]
        u = 1 - 2 * m / r
        length = quad(lambda x: sqrt(u) / (1 - 2 * m / x), r, 2 * r)[0]
        assert abs(length - row["range"]) < 1e-9
        assert abs(row["alpha"] - sqrt(u / (1 - m / r))) < 1e-12
        assert abs(float(w.inverse(row["alpha"])) - row["h"]) < 1e-12
    assert w.inverse(F(1), F(1)) == 0
    assert w.inverse(F(1), F(101, 100)) > 0
    assert w.inverse(F(10224, 10225)) == F(20449, 52285537)
