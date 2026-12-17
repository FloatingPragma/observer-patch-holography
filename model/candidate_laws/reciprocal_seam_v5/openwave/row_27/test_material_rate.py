"""Check the clocks in integer exchange arithmetic, independently of generator exponentials."""

import json
from itertools import combinations

import numpy as np
import pytest

from . import material_rate as m

PAIRS = tuple(combinations(range(10), 2))
LINKS = ((0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (3, 6), (6, 7), (7, 8), (8, 9))
ORDER = (6, 1, 5, 7, 0, 3, 8, 4, 2)


def permutation(i, j):
    a = list(range(10))
    a[i], a[j] = j, i
    return [PAIRS.index(tuple(sorted((a[x], a[y])))) for x, y in PAIRS]


SWAPS = [permutation(*edge) for edge in LINKS]


def turns(x, y, order):
    # (x+i*y) with an additional factor 1/2 for every turn.
    for j in order:
        s = SWAPS[j]
        x, y = (x + y) + (x - y)[s], (y - x) + (x + y)[s]
    return x, y


def delivered():
    x = np.zeros((45, 3), dtype=object)
    for k in range(3):
        x[PAIRS.index((2 * k, 8)), k] = 1
        x[PAIRS.index((2 * k + 1, 8)), k] = 1 if k == 2 else -1
    arms = []
    for route in ("centre", "plus"):
        word = m.probe.radii.BALANCED[route]
        assert len(word) == 54
        arms.append(turns(x, 0 * x, (*word, 0, 2, 4, 6, 8)))
    # Each column omitted the initial 1/sqrt(2).
    return [np.hstack(z) for z in zip(*arms, strict=True)]


@pytest.mark.parametrize("seat", [8, 9])
def test_local_histories(seat):
    native = m.survival(seat)
    x, y = delivered()
    survivors = []
    for n in range(m.DEADLINE + 1):
        scale = 1 << (1 + 2 * (59 + 9 * n))
        numerators = (x * x + y * y).sum(axis=0)
        np.testing.assert_allclose(
            list(numerators / scale), native[n], atol=3e-14, rtol=0
        )
        survivors.append((numerators, scale))
        x, y = turns(x, y, ORDER)
        for j, points in enumerate(PAIRS):
            if seat in points:
                x[j] = y[j] = 0

    for side in (1, -1):
        curves = []
        for sign in (1, -1):
            a, b = 8 + sign, 8 + side * sign
            weights = [a, a, 2 * (16 - a), b, b, 2 * (16 - b)]
            curves.append([(z @ weights, scale * 64) for z, scale in survivors])
        for n in m.STOPS:
            x, u = curves[0][n]
            y, v = curves[1][n + 1]
            expected = -1 if side == 1 and n == 19 else 1
            assert expected * (x * v - y * u) * 3000 > u * v


@pytest.mark.parametrize("seat", [8, 9])
def test_miss_contraction(seat):
    keep = [k for k, pair in enumerate(PAIRS) if seat not in pair]
    eye = np.eye(45, dtype=object)
    x, y = (z[keep] for z in turns(eye[:, keep], eye[:, keep] * 0, ORDER))
    for _ in range(6):
        x, y = x @ x - y @ y, x @ y + y @ x
    # Frobenius norm squared after 64 complete lists, with 9 turns each.
    norm = (x * x + y * y).sum()
    denom = 1 << (2 * 64 * 9)
    low, high = (6040, 6042) if seat == 8 else (9020, 9022)
    assert low * denom < norm * 10000 < high * denom


def test_receipt():
    receipt = json.loads(m.OUT.read_bytes())
    assert receipt == m.report()
    assert receipt["homes"] == [782, 777, 730, 731, 728, 776, 729, 550, 556, 559]
    for row in receipt["banks"]:
        columns = m.survival(8 if row["observer"] == "H" else 9)
        for name, s in (("plus", 1 / 16), ("minus", -1 / 16)):
            weights = (
                m.probe.weights(s, 0)
                if row["change"] == "load"
                else m.probe.weights(0, s)
            )
            observed = np.array(row[name + "_survivors"]) / m.N
            assert observed[0] == 1 and np.all(np.diff(observed) < 0)
            assert np.max(np.abs(observed - columns @ weights[:6])) < m.ERROR
        base = columns @ m.probe.weights(0, 0)[:6]
        for i, count in enumerate(row["contrasts"]):
            direction = -1 if row["change"] == "load" and i == 1 else 1
            n = m.STOPS[i]
            drift = 2 * 0.0009 * (base[n] + base[n + 1])
            assert direction * count / m.N > 2 * 0.000096 + drift


def test_isolated_clock():
    # Without TH the second HY visit completes a swap H to Y. The probe's
    # neutral then stays on Y after each H miss and faces another half chance.
    occ, gates, periods, _, _ = m.probe.hardware()
    arr = np.hstack([m.probe.radii.register(k)[0] for k in ("centre", "plus")])
    v = gates[8] @ (occ[:, 8, None] * (occ[:, :8] @ arr))
    for n in range(1, m.DEADLINE + 1):
        v = periods[False][0] @ v
        if n == 1:
            assert np.linalg.norm(v[occ[:, 9] == 0]) < 1e-13
        v[occ[:, 8] == 1] = 0
        np.testing.assert_allclose(
            np.sum(abs(v) ** 2, axis=0), 2.0 ** (1 - n), atol=1e-13, rtol=0
        )
