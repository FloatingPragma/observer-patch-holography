"""Thermal and geometric parameters are withheld from the inverse."""

from fractions import Fraction as F

import pytest
from mpmath import mp

from . import rail_vacuum as v
from .rail_live import read


def test_recovery_and_clock_rejection():
    data = v.make()
    assert data == read("rail_vacuum")
    a, b = data["cases"][-2:]
    assert a["traces"][:3] == b["traces"][:3]
    assert a["traces"][3] != b["traces"][3]
    assert a["inferred"] == b["inferred"]
    assert float(b["reserved_max_error_by_trace"][3]) > 0.039


def test_independent_radial_integral_and_prefix():
    with mp.workdps(80):
        for case in read("rail_vacuum")["cases"][:4]:
            x = [[mp.mpf(q) for q in row[:6]] for row in case["traces"][:2]]
            R, m, h, dx = v.fit(x, mp.mpf(1) / 8, mp.mpf("1e-43"))
            for n, z in enumerate(case["predicted_radii"]):
                r = mp.mpf(z)

                def f(t, m=m, h=h):
                    return 1 - 2 * m / t - h * t * t

                assert abs(
                    mp.sqrt(f(R)) * mp.quad(lambda a, f=f: 1 / f(a), [r, R]) - n * dx
                ) < mp.mpf("1e-20")


def test_degeneracies_are_errors():
    with pytest.raises(ValueError):
        v.shell(F(5, 4), F(5, 4), F(1, 4))
    with pytest.raises(ValueError):
        v.curvature((1, 0), (2, 0))
    with pytest.raises(ValueError):
        v.curvature((1, 1), (1, 2))
