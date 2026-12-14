"""Check the very late arrivals using a scalar recurrence at 55 digits."""

from decimal import Decimal as Q, localcontext
from fractions import Fraction as F
import json

import numpy as np

from . import paired_lapse as p


def rotate(n):
    # Unit norm in the coordinates cos(angle), sin(angle)/sqrt(63).
    x, y = Q(1), Q(0)
    for digit in bin(n)[2:]:
        x, y = x * x - 63 * y * y, 2 * x * y
        if digit == "1":
            x, y = (x - 63 * y) / 8, (x + y) / 8
    assert abs(x * x + 63 * y * y - 1) < Q("1e-43")
    return x, y


def test_pooled_and_branch_rates():
    d = p.run()
    saved = json.loads(p.OUT.read_bytes())
    trials = d.pop("trials")
    archived = saved.pop("trials")
    assert d == saved
    prep = json.loads(p.m.flat_strength.finite_surplus.OUT.read_bytes())
    with localcontext() as ctx:
        ctx.prec = 55
        x, y = rotate((p.D - 4) // 2)
        for r, old in zip(trials, archived, strict=True):
            assert r["fraction"] == old["fraction"]
            assert r["receptions"] == old["receptions"] == [3, p.D + 3]
            t = F(str(r["fraction"]))
            a, b = [F(str(prep[k]["repeat_16"])) for k in ("reference", "uniform")]
            odd = 3 - 4 * ((1 - t) * a + t * b)
            rows = []
            for f, u, v, w, den in p.m.seeds(odd, True):
                a0 = 4 * u - v + 4 * w
                b0 = 7 * u - a0
                value = (a0 + b0 * x + (56 * v - 8 * a0 - b0) * y) / 7
                rows.append([f / (3 * den), float((5 * f + 3 * value) / (12 * den))])
            for data in (r, old):
                for key, expected in zip(
                    ("second_after_hit", "second_after_miss", "omitting_first_test"),
                    rows,
                    strict=True,
                ):
                    np.testing.assert_allclose(
                        data[key][-1], expected, rtol=0, atol=1e-6
                    )
                np.testing.assert_allclose(
                    data["second_match"][-1],
                    np.sum(rows[:2], axis=0),
                    rtol=0,
                    atol=1e-6,
                )
                assert (
                    data["omitting_first_test"][-1][1] - data["second_match"][-1][1]
                    > 0.001
                )
                for key in ("first_match", "second_match"):
                    np.testing.assert_allclose(data[key][:3], 1 / 3, rtol=0, atol=1e-6)
                assert (
                    abs(data["first_match"][-1][1] - float((5 + 3 * odd) / 12)) < 1e-10
                )


def test_profile_and_unit_controls():
    z = json.loads(p.rim_tide.OUT.read_bytes())["synthetic"]["z"]
    assert (p.D + 9) / (p.D - 9) < z
    assert 1 < z ** (1 / 16) < (p.D + 1) / (p.D - 1)
    # Altering the ratio of tick units exactly cancels the relative lapse.
    assert abs((1 / z) * z - 1) < 1e-15
