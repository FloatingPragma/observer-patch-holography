"""Check the held rays in the inverse-radius variable and test the width formula."""

import json
from math import asin, degrees, radians, sin, sqrt

import pytest
from scipy.integrate import quad
from scipy.optimize import brentq

from . import flight, read


def test_flights_in_work_coordinate():
    saved = json.loads((read.HERE / "flight.json").read_bytes())
    assert flight.experiment() == saved
    pair = read.compare(2, 1/12, 1/3, 1, sqrt(7/6))
    for name, field in (("flat", "regular"), ("curved", "with_fixed_radius_ratio")):
        record = pair[field]
        a = record["inner_radius_over_half_time"]
        z = a / sqrt(record["F_inner"])
        length = z * (1-1/record["radius_ratio"])
        mu = record["twice_mass_over_inner_radius"]
        k = a*a * record["Lambda_times_half_time_squared"] / 3

        def potential(s):
            u = 1-s/z
            return (u*u*(1-mu*u)-k)/(1-mu-k)

        assert -3*potential(z)/z**2 == pytest.approx(record["Lambda_times_half_time_squared"])
        assert length/a**2 == pytest.approx(pair["product"])
        assert quad(lambda s: 1/potential(s), 0, length)[0] == pytest.approx(1)
        peak = z*(1-2/(3*mu)) if mu else 0
        assert degrees(asin(1/sqrt(potential(peak)))) == pytest.approx(saved[name]["critical_degrees"])
        previous = 1
        for item in saved[name]["predictions"]:
            sine2 = sin(radians(item["launch_degrees"]))**2
            if not item["reaches_plate"]:
                assert item["launch_degrees"] == 30 and name == "curved"
                turning = brentq(lambda s: 1-sine2*potential(s), 0, peak)
                assert 0 < turning < peak < length
                continue

            def integrand(s):
                g = potential(s)
                return 1/(g*sqrt(1-sine2*g))

            ratio = quad(integrand, 0, length)[0]
            assert ratio == pytest.approx(item["time_ratio"], abs=1e-8)
            assert ratio > previous
            previous = ratio
    assert 2*saved["flat"]["predictions"][-2]["time_ratio"] < 2.01
    assert 2*saved["curved"]["predictions"][-2]["time_ratio"] > 2.89


@pytest.mark.parametrize("a,c", [(2, .3), (.92, .79), (3, 10)])
def test_peak_width(a, c):
    """Independent root pairs for levels on the two sides of a maximum."""
    for fraction in [.01, .25, .5, .9, .9999]:
        drop = fraction * 4*a**3 / (27*c*c)

        def residual(r):
            return drop-a*r*r+c*r**3

        left = brentq(residual, -a/c, 0)
        right = brentq(residual, 0, 2*a/(3*c))
        u = (c*(right-left)/(2*a))**2
        assert 0 < u < .25
        p = (1-sqrt(1-3*u))/3
        assert 2*p*(1-2*p)**2 * a**3/c**2 == pytest.approx(drop, rel=1e-9)
