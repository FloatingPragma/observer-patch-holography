"""Independent checks of the split decoder and its finite resolution."""

import json
from fractions import Fraction as F
from itertools import product

import pytest

from . import rail_branch as b


def test_interval_and_half_lines():
    for y, x in ((F(2, 3), F(1, 8)), (F(1, 5), F(1, 100))):
        for c in (F(0), F(1, 10), F(1), F(8)):

            def T(u, c=c):
                return -u / (1 + c * u)

            z = (T(y) - T(1)) / (T(x) - T(1))
            Z, C = b.c_from_split(y, x, z)
            assert C == c and (Z == 1) == (c == 0)
            assert (2 * Z - 1 - x) / (1 - x) == (1 - c) / (1 + c)
            assert Z / (Z - x) == -T(1) / (T(x) - T(1))
            if c:
                assert -Z / (1 - Z) == (-1 / c - T(1)) / (T(x) - T(1))
        late = (1 / y - 1) / (1 / x - 1)
        assert b.c_from_split(y, x, late) == (x, float("inf"))
        with pytest.raises(ValueError):
            b.c_from_split(y, x, late / 2)


def test_gain_ambiguity_and_sign():
    rec = json.loads((b.HERE / "rail_branch.json").read_bytes())
    ideal = []
    for i, trial in enumerate(rec["controls"]):
        a, n, c = trial["gaps"]
        t = (0, a, a + n, a + n + c)
        w = list(map(F, trial["gain"]))
        ideal.append([w[p] * w[q] / (t[p] - t[q]) ** 2 for p, q in b.PAIRS])
        prompt = trial["independent_prompt_split"]
        lo, hi = prompt["first_fraction"]
        assert lo < a / t[-1] < hi
        lo, hi = prompt["c_interval"]
        assert hi < 1 if i == 0 else lo > 1
    assert ideal[0] == ideal[1]


def test_uniform_uncertainty_on_hidden_spacing():
    # The worst case includes a possible shift in each recorded magnitude
    # and a second uncertainty budget in the inverse.
    eps = F(21, 10000)
    for a, n, c in b.SCHEDULES:
        m = a + n + c
        for signs in product([-1, 1], repeat=2):
            D = F(39, 5)
            for t in signs:
                D *= (1 + t * eps) / (1 - t * eps)
            width = m * D * a / (m + (D - 1) * a) - a
            assert abs(width - n) < F(44, 100)


def test_no_integer_guide_fit():
    # The largest denominator compatible with q^2<=770 is 27.
    for q in range(1, 28):
        for p in range(1, q):
            assert not (0.17739446 <= p / q <= 0.17830506)
    assert 0.17739446 < 8 / 45 < 0.17830506
    assert 8 * 8 + 8 * 45 + 45 * 45 == 2449


def test_receipt():
    assert b.make() == json.loads((b.HERE / "rail_branch.json").read_bytes())
