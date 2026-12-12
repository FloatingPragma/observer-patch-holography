"""Inference controls with independent scale, mass, curvature and clock choices."""

from fractions import Fraction as Q
import json
from math import log

from . import read as m


def test_scales_and_held_reading():
    for scale in (Q(1, 17), Q(7)):
        for lam in [Q(-1, 300), Q(0), Q(1, 500)]:
            mu = Q(1, 4)
            step = Q(1, 12)
            radii = [scale * x for x in (2, 3, 6)]

            def potential(x, j):
                return 1 - 2 * scale * (mu + step * j) / x - lam * (x / scale) ** 2

            table = [
                [potential(x, j) / potential(radii[0], j) for j in range(4)]
                for x in radii[1:]
            ]
            relative, b, k, v = m.invert([row[:3] for row in table])
            assert (relative, b, k, v) == ([Q(1), Q(3, 2), Q(3)], mu, step, 4 * lam)
            assert m.squared(relative, b, k, v) == table


def test_common_pole():
    import pytest

    z = [[Q(t) for t in row] for row in m.control()["three_ratios_plus_check"]]
    z[0][2] += Q(1, 10**6)
    with pytest.raises(ValueError, match="pole"):
        m.invert([row[:3] for row in z])
    with pytest.raises(ValueError, match="pole"):
        m.invert([[Q(1)] * 3] * 2)


def test_flat_one_row():
    # 1 = λ(1 + r + r²) for r=2, so the first ratio never changes.
    data = m.squared([Q(1), Q(2), Q(5, 2)], Q(1, 10), Q(1, 40), Q(1, 7))
    inputs = [row[:3] for row in data]
    assert inputs[0] == [Q(1, 2)] * 3
    assert m.invert(inputs)[-1] == Q(1, 7)


def test_echo_integral():
    # Schwarzschild exterior has an elementary radial flight time.
    u, v = m.flight(Q(3), Q(6), Q(1), Q(0), 400)
    assert float(u) < 3 + log(5 / 2) < float(v)


def test_compatibility_is_discriminating():
    receipt = json.loads(m.line.OUT.read_bytes())
    hands = {ij: v["hand"] for ij, v in receipt["pairs"].items() if "E" not in ij}
    assert m.compare(hands, Q(0), Q(0)) > 0
    assert m.compare(hands, Q(0), Q(1, 100)) < 0


def test_receipt():
    assert m.run() == json.loads((m.HERE / "record.json").read_text())
