"""Direct dyadic verification of off-centre first hits and the blind rate inversion."""

import json
from itertools import combinations
from math import exp, expm1, log1p

import numpy as np

from . import angular_ticks as m

PAIRS = list(combinations(range(10), 2))
LINKS = [(m.p.HOMES.index(u), m.p.HOMES.index(v)) for u, v in m.p.EDGES]
ORDER = (6, 1, 5, 7, 0, 3, 8, 4, 2)


def turns(x, y, word):
    # Exact Gaussian numerators, with another factor of two per visit.
    for k in word:
        i, j = LINKS[k]
        swap = {i: j, j: i}
        perm = [PAIRS.index(tuple(sorted(swap.get(h, h) for h in p))) for p in PAIRS]
        a, b = x + y, x - y
        x, y = a + b[perm], a[perm] - b
    return x, y


def delivered():
    x = np.zeros((45, 3), dtype=object)
    for k in range(3):
        x[PAIRS.index((2 * k, 8)), k] = 1
        x[PAIRS.index((2 * k + 1, 8)), k] = 1 if k == 2 else -1
    choices = []
    for side in ("plus", "minus"):
        word = m.p.radii.BALANCED[side]
        assert len(word) == 54
        choices.append(turns(x, 0 * x, (*word, 0, 2, 4, 6)))
    return [np.hstack(columns) for columns in zip(*choices, strict=True)]


def test_every_offer_including_blank():
    signs, hit, tail = m.panel()
    x, y = delivered()
    scale = 1 << 117  # 58 turns and the initial sqrt(2) denominator
    for row, axis, quarters in zip(
        signs, "XZ", ([3, 3, 1, 1, 1, 1], [2] * 6), strict=True
    ):
        word = m.p.path.analyze(axis)
        assert all(LINKS[i][1] < 8 for i in word)
        a, b = turns(x, y, word)
        plus = np.zeros(6, dtype=object)
        for j in range(4):
            k = PAIRS.index((j, 8))
            plus += a[k] ** 2 + b[k] ** 2
        assert list(4 * plus) == [q * (scale << (2 * len(word))) for q in quarters]
        np.testing.assert_allclose(row, np.array(quarters) / 4, atol=3e-14, rtol=0)
    x, y = turns(x, y, (8,))
    scale *= 4
    h = [i for i, pair in enumerate(PAIRS) if 8 in pair]
    other = PAIRS.index((8, 9))
    total = np.zeros(6, dtype=object)
    for n in range(m.CAP):
        scale <<= 18
        x, y = turns(x, y, ORDER)
        pair = x[other] ** 2 + y[other] ** 2
        any_h = (x[h] ** 2 + y[h] ** 2).sum(axis=0)
        actual = np.array([list((any_h - pair) / scale), list(pair / scale)])
        np.testing.assert_allclose(actual, hit[n], atol=3e-14, rtol=0)
        if n == 0:
            assert list(16 * pair) == [scale, 0, 0, scale, 0, 0]
        total = total * (1 << 18) + pair
        x[h] = 0
        y[h] = 0
    left = (x * x + y * y).sum(axis=0)
    np.testing.assert_allclose(list(left / scale), tail, atol=1e-15, rtol=0)
    assert max(left) * 45000 < scale
    direction = total @ [1, 1, -2, -1, -1, 2]
    # Even assigning all unknown terminal coincidences in the worst direction.
    assert (direction + left @ [1, 1, 0, 0, 0, 2]) * 1000 < -13 * 4 * scale


def test_blind_prediction():
    data = json.loads(m.OUT.read_bytes())
    assert data == m.report()
    error = 0.00011
    assert 2 * 5 * 4 * exp(-2 * (m.N * 0.85) * error**2) < 1e-6
    base, load, transfer = m.coefficients()
    err = error * (1 + 32 * abs(load - transfer)) / (2 * abs(transfer))
    assert err + 0.00041 < 0.0127
    for row in data["trials"]:
        u, t = row["16u"] / 16, row["16t"] / 16
        assert abs(row["Y_double"] / m.N - 1 / 64 - u / 32) < error
        assert (
            abs(row["H_double_by_cap"] / m.N - base - u * load - t * transfer) < error
        )
        p = 0.375 + (u + t) / 4
        size = row["appointments"]
        assert size >= m.N and row["first_pairs"] > 0.85 * m.N
        assert abs(row["different"] / row["first_pairs"] - 2 * p * (1 - p)) < error
        assert row["different"] / row["first_pairs"] > 0.46
        assert abs(row["X"] / size - p) < error
        assert abs(row["Z"] / size - 0.5) < error
        assert abs(row["predicted_X_per_Z"] - row["X"] / row["Z"]) < 0.0127


def test_discrete_clock_correction():
    # Geometric first-hit standard, including the atom at zero ticks.
    # An X tick with a continuing miss restarts the calculation.
    fail = 0.875
    for p in (0.375, 0.5):
        more = p * fail / (1 - (1 - p) * fail)
        gamma = -np.log(fail)
        transformed = log1p(expm1(gamma) / p)
        assert abs(exp(-transformed) - more) < 1e-14
        assert abs(gamma / transformed - p) > 0.01
