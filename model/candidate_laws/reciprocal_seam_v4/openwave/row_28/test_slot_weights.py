"""Exact slot permutation tests on the two prior duration calibrations."""

import json
from fractions import Fraction as F
from itertools import permutations, product
from pathlib import Path

RECEIPT = Path(__file__).resolve().parents[1] / "row_26" / "member_duration.json"
SLOTS = tuple(permutations(range(3)))
EPS = F(1, 10000)


def parity(p):
    return (-1) ** sum(p[i] > p[j] for i in range(3) for j in range(i + 1, 3))


def records():
    data = json.loads(RECEIPT.read_text(), parse_float=F)
    assert data["group"] == 4077605815
    assert data["neutral_homes"] == [1359201938, 1359201950, 1359203431]
    for field in ("0", "-1"):
        price = data["fields"][field]["response"]["P"]
        d = tuple(price["real"][i][i] for i in range(3))
        # Uniform slot is null. Check the time reversal sign on the rounded record.
        for i in range(3):
            j, k = (i + 1) % 3, (i + 2) % 3
            assert abs(2 * price["imag"][i][j] - (d[0] - d[1])) < F(3, 10**10)
            assert abs(2 * price["real"][i][j] - (d[k] - d[i] - d[j])) < F(3, 10**10)
        yield d


def det(u, v):
    a, b, c = u
    x, y, z = v
    return (a - c) * (y - z) - (b - c) * (x - z)


def pilot(d, weights):
    """Three sharp responses and twice the cyclic imaginary component."""
    assert sum(weights.values()) == 1 and min(weights.values()) >= 0
    means = [sum(w * d[p[i]] for p, w in weights.items()) for i in range(3)]
    sign = sum(parity(p) * w for p, w in weights.items())
    return (*means, sign * (d[0] - d[1]))


def test_independent_calibrations_and_single_panel_exceptions():
    u, v = records()
    bounds = []
    for signs in product((-EPS, EPS), repeat=6):
        pair = tuple(x + t for x, t in zip(u + v, signs, strict=True))
        bounds.append(det(pair[:3], pair[3:]))
        for a, b, c in (pair[:3], pair[3:]):
            assert c < (a + b + c) / 3 < a < b
    assert F("0.00016059") < min(bounds) <= max(bounds) < F("0.00037415")


def test_joint_uniqueness_and_cyclic_failure():
    # Each position/value constraint joins one even to one odd permutation.
    pairs = {
        tuple(sorted((p for p in SLOTS if p[i] == j), key=parity))
        for i, j in product(range(3), repeat=2)
    }
    odd, even = ([p for p in SLOTS if parity(p) == s] for s in (-1, 1))
    assert pairs == set(product(odd, even))
    for d in records():
        flat = (sum(d) / 3,) * 3
        assert pilot(d, dict.fromkeys(SLOTS, F(1, 6))) == (*flat, 0)
        assert pilot(d, dict.fromkeys(even, F(1, 3))) == (*flat, d[0] - d[1])
        assert 3 * (d[0] - d[1]) ** 2 > F("0.018") ** 2


def four(d):
    _, b, c = d
    w = (sum(d) / 3 - c) / (b - c)
    return {p: (w if p[0] == 1 else 1 - w) / 2 for p in SLOTS if p[0] != 0}


def test_tuned_four_and_held_field():
    u, v = records()
    for d in (u, v):
        assert len(four(d)) == 4
        assert pilot(d, four(d)) == (*((sum(d) / 3,) * 3), 0)
    drift = pilot(v, four(u))[0] - sum(v) / 3
    assert F("0.00033860") < drift < F("0.00033862")
