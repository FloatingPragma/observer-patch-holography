"""Check the sine bound without evaluating any phase angle and compare the three energies."""

import json
from fractions import Fraction as F
from math import comb

import sympy as sy

from . import rail_power as rp
from .rail_motion import read


def test_pulse_bound():
    r = read("rail_power")
    assert json.loads(json.dumps(rp.make())) == r
    x = sy.Symbol("x")
    for m in range(1, 8):
        cosines = [sy.zeros(1)] + [
            sy.Matrix([[j * sy.chebyshevt(j, x)]]) for j in range(1, m + 1)
        ]
        assert (
            sy.expand(comb(2 * m, m) * (1 - rp.bound(cosines)[0]) - (2 - 2 * x) ** m)
            == 0
        )
    assert all(F(x) > 0 for x in r["positive_pivots_above_1.0689"])
    assert F(r["phase_ratio_lower"]["Q"]) > F(115552, 10**5)
    assert F(r["phase_ratio_lower"]["BK"]) > F(115554, 10**5)


def test_material_contrast():
    r = read("rail_power")
    d = r["AD_exterior_difference"]
    assert F(d[2][0]) == F(-1, 162)
    assert all(F(d[i][j]) == 0 for i, j in ((1, 11), (1, 7), (2, 12)))
    for table in r["scalar_mean_energy"].values():
        for arm in table.values():
            t, a, b = map(float, arm["common_TAB"])
            t1, a1, b1 = map(float, arm["AD_exterior_TAB"])
            assert t > 0 and a == b == b1 == 0 and a1 < 0
            assert abs(t1 - t + a1 / 2) < 2.0e-12 * t
            assert -1.33e-5 < a1 / t < -1.32e-5
        assert float(table["2"]["common_TAB"][0]) > 3.99 * float(
            table["1"]["common_TAB"][0]
        )
