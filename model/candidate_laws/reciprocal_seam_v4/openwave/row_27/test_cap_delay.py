"""Independent checks of the conditional rim clock and its orientation."""

import json
from fractions import Fraction as Q
from math import acosh, asinh, comb, log, sqrt

import pytest
from flint import arb, ctx
from scipy.integrate import quad

from . import cap_delay as c


def test_endpoints_and_grid():
    with ctx.workprec(192):
        for reverse, endpoints in (
            (False, (Q(544, 435), Q(6, 5))),
            (True, (Q(4, 3), Q(188, 135))),
        ):
            for power, expected in zip((1, 0), endpoints, strict=True):
                delta = []
                for coeff, den in (((9, -2, -3, -4), 10), ((7, -4, -3), 8)):
                    val = 0
                    for j in range(1, len(coeff) + 1):
                        y = coeff[j - 1]
                        if reverse:
                            y = (-1) ** j * sum(
                                comb(i, j) * v for i, v in enumerate(coeff, 1)
                            )
                        val += Q(y, den * (2 * j + power))
                    delta.append(val)
                assert c.ratio(delta) == expected
        z = (1 - 1 / arb(5).sqrt()) / 2
        weights = [arb(0)] * 4
        previous = 0
        for s, n in [(arb(0), 1), (z, 5), (1 - z, 5)]:
            for d in range(1, 5):
                weights[d - 1] += n * d * s ** (d - 1) / 12
            a, b = c.gaps(weights)
            assert b < 0 and a / b > previous
            previous = a / b
        assert c.ratio(c.aligned(0, False)) < arb("1.237")
        assert c.ratio(c.aligned(0, True)) > arb("1.361")


def test_proper_echo_and_blank():
    record = c.report()
    k = sum(map(float, c.BRACKET)) / 2
    for reverse, key in [(True, "reverse"), (False, "direct")]:
        panel = record[key]

        def clock(t):
            # Hyperbolic cosine law, in units of two lapse-scaled horizon lengths.
            return acosh(1 + 2 * (k * t) ** 2) / 2

        def density(t, d):
            return 2 * t * d * (1 - t * t if reverse else t * t) ** (d - 1)

        means = [quad(lambda t: density(t, d) * clock(t), 0, 1)[0] for d in range(1, 5)]
        assert (
            max(abs(u - v) for u, v in zip(means, panel["by_dimension"], strict=True))
            < 2e-13
        )

        def blank(t):
            w = [density(t, d) for d in range(1, 5)]
            sym = sum(d * v for d, v in enumerate(w, 1))
            mix = 2 * (w[0] + 4 * w[1] + 3 * w[2])
            return (sym + mix + w[0]) / 27

        assert abs(quad(blank, 0, 1)[0] - 1) < 1e-13
        for i, ref in enumerate(panel["blank_thirds"]):
            a, b = sqrt(i / 3), sqrt((i + 1) / 3)
            value = quad(lambda t: blank(t) * clock(t), a, b)[0] / quad(blank, a, b)[0]
            assert abs(value - ref) < 2e-13
        z = 1 / sqrt(5)
        grid = [0] + [(1 - z) / 2] * 5 + [(1 + z) / 2] * 5 + [1]
        vals = [
            sum(
                asinh(k * sqrt(1 - s if reverse else s)) * d * s ** (d - 1)
                for s in grid
            )
            / 12
            for d in range(1, 5)
        ]
        assert abs(c.ratio(c.gaps(vals)) - panel["aligned_gap_ratio"]) < 1e-13


def test_held_drives_and_record():
    out = c.report()
    expected = json.loads(c.OUT.read_text())
    assert out.keys() == expected.keys()
    for k, val in out.items():
        if isinstance(val, dict):
            for field, x in val.items():
                assert x == pytest.approx(expected[k][field], abs=1e-13, rel=0)
        elif k in ("kind", "reverse_k_bracket"):
            assert val == expected[k]
        else:
            assert val == pytest.approx(expected[k], abs=1e-13, rel=0)
    a, b = out["reverse"]["drives_in_spans"]
    assert a < 0 and abs(b / a - log(3) / log(2)) < 1e-12
    assert out["dimension_residuals"][2] > 0.0036
    assert (
        out["reverse"]["blank_fraction"] - out["reverse_half_radius"]["blank_fraction"]
        > 0.026
    )
    for key, sgn in (("direct", 1), ("reverse", -1)):
        z = out[key]["blank_thirds"]
        assert all(sgn * x > 0 for x in out[key]["drives_in_spans"])
        u = [4.1 + 1.9 * y for y in z]
        assert abs((u[1] - u[0]) / (u[2] - u[0]) - out[key]["blank_fraction"]) < 1e-14
