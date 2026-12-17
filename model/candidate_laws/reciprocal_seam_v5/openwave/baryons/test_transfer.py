"""Independent coefficient checks and bounds for the prior-to-quartet transfer."""

import json
from math import hypot, pi
from pathlib import Path

import pytest
from mpmath.ctx_iv import MPIntervalContext
from sympy import Matrix

from . import transfer as t


def test_receipt_and_two_weight_elimination():
    data = t.report()
    old = json.loads(Path(t.__file__).with_suffix(".json").read_bytes())
    for j in ("1", "4"):
        assert data["rates"][j] == pytest.approx(old["rates"][j], abs=2e-13, rel=0)
    assert data["alias"] == pytest.approx(old["alias"], abs=2e-9, rel=1e-14)
    for item in (
        "exchange",
        "electric",
        "terminal",
        "predicted",
        "linear_between_1_and_4",
    ):
        assert data[item] == pytest.approx(old[item], abs=2e-13, rel=0)
    for item in ("manifest", "calibration", "guard", "holdout"):
        assert data[item] == old[item]
    assert abs(data["predicted"] - data["terminal"]) < 1e-13
    assert abs(data["exchange"] - pi / 4) < 1e-13
    assert abs(data["electric"] - 1 / 108) < 1e-13
    for weight in (0.01, 0.5, 0.99):
        rates = {
            j: [2 * p * x for x in data["rates"][str(j)]]
            for j, p in ((1, weight), (4, 1 - weight))
        }
        g, chi = t.infer(rates)
        assert abs(t.forecast(g, chi) - data["terminal"]) < 1e-13
        x, y = [a / (1 - b / (4 * a)) for a, b in rates.values()]
        s = data["guard"]
        ratio = (256 * s - 255 * x) / (s + 255 * y)
        assert abs(ratio - (hypot(g, 8 * chi) / hypot(g, chi / 2)) ** 2) < 2e-14


def test_finite_errors_and_alias():
    iv = MPIntervalContext()
    iv.dps = 40
    g, c = iv.pi / 4, iv.mpf(1) / 108
    waves = [iv.sqrt(g * g + (j * j * c / 2) ** 2) for j in (1, 4)]
    raw = [[(g * iv.sin(n * w) / w) ** 2 / 16 for n in (1, 2)] for w in waves]
    err = iv.mpf(2) / 10**6

    def held(x, y, k):
        z = iv.sqrt(x * x + (k * y) ** 2)
        return (x * iv.sin(z) / z) ** 2 / 2

    for s in (-1, 1):
        # Extremal coherent corners using monotonicity on the short arc.
        u, v = [
            iv.atan2(
                iv.sqrt(4 * (a + sign * err) - (b - sign * err)),
                iv.sqrt(b - sign * err),
            )
            ** 2
            for (a, b), sign in zip(raw, (s, -s), strict=True)
        ]
        x = iv.sqrt((256 * u - v) / 255)
        y = 2 * iv.sqrt((v - u) / 255)
        assert 0.78534 < x < 0.78545 and 0.00913 < y < 0.00939
        assert 0.249853 < held(x, y, 4) < 0.249909
        assert 0.249784 < held(x, y, 5) < 0.249843
    mult = 1 + 46151 * iv.pi / waves[0]
    for w, row in zip(waves, raw, strict=True):
        for n, rate in enumerate(row, 1):
            assert abs((g * iv.sin(n * mult * w) / w) ** 2 / 16 - rate) < 1.2e-6
    assert held(mult * g, mult * c, 4) > 0.27439


def test_charge_shift_is_a_sector_scalar_on_every_order():
    charge = t.source.law.Q
    for tag in (4, 5):
        for z in (1, 2, 3):
            # Active pair alone need not be neutral. Exposure is common
            # to the two orders in each charge-resolved comparison.
            assert {sum(charge[i] for i in word) for word in ((tag, z), (z, tag))} == {
                charge[tag] + 1
            }
    assert all(sum(charge[i] for i in w) == 0 for w, _, _ in t.reaction.quartet())
    difference = Matrix([t.reaction.change((4, 4, 5), (4, 5, 5))])
    assert (difference * Matrix(charge))[0] == -3
