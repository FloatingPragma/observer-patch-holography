"""Two frequency readings in the same journal as the directional response."""

from fractions import Fraction as Q
import json
from pathlib import Path

import pytest

from .interleave import clock, collect, fixed, predict, project


def test_both_preparations():
    d = collect()
    assert d == json.loads(Path(__file__).with_name("interleave.json").read_text())
    for name, r in d["scores"].items():
        assert r["eligible"] == r["read"] == r["front"] == 876
        assert r["before_right"] == r["before_unit"] == 876
        assert r["long"] == r["before_disjoint"] == 474
        assert r["early_neighbour"] == 462
        assert r["before_missing"] == r["before_wrong"] == r["after_wrong"] == 0
        assert r["windows"] == 9636 and r["mixed_unit"] == 0
        expected = 876 if name == "frame" else 0
        assert r["after_disjoint"] == r["after_unit"] == r["after_right"] == expected
        assert r["after_missing"] == 876 - expected
        assert r["unit"] == r["correct"] == (9636 if name == "frame" else 4098)


def test_gain_and_phase():
    zero = (0,) * 4
    with pytest.raises(ValueError):
        clock(zero[:3], zero)
    for i in range(4):
        w = tuple(int(i == j) for j in range(4))
        assert not fixed(zero, w, 0)
        assert not fixed(w, zero, 0)
        assert clock(w, zero) is None and clock(zero, w) is None
        assert any(a or b for a, b in project(w))
        for k in range(13):
            target = predict(w, k)
            assert fixed(w, target, k)
            assert clock(w, target) == (k if k < 12 else None)
            assert not fixed(w, target, k + 1)
            assert clock(w, tuple(-v for v in target)) is None
            scaled = tuple(v * 17 for v in target)
            assert clock(w, scaled) == clock(w, target)
            assert not fixed(w, scaled, k)
    # A pure sum of the two bands with cosine initial phases.
    # These are the normalized half-sum of Chebyshev values at c+ and c-,
    # multiplied by 9**j.
    w = (1, 3, 1, 531)
    for j in range(9):
        pair = project(predict(w, j))
        for k, (a, b) in enumerate(pair, 1):
            # Real and radical parts of cos((j+k)*alpha)/2 independently.
            p, q = (Q(1), Q(0)), (Q(1, 3), Q(4, 9))
            for _ in range(j + k - 1):
                u, v = q
                p, q = q, (2 * u / 3 + 16 * v / 9 - p[0], 8 * u / 9 + 2 * v / 3 - p[1])
            assert (2 * a / 9**j, 2 * b / 9**j) == q
