"""Controls for the central-free inversion, including the ray turning point."""

from fractions import Fraction as F
import json
from math import asin, degrees, radians, sin, sqrt

import pytest
from scipy.integrate import quad

from . import read


def test_saved_and_short_times():
    saved = json.loads((read.HERE / "record.json").read_bytes())
    assert saved == read.read()
    assert saved["free_return_count"] == 2
    assert saved["predicted_count"] < 0.002
    errors = saved["rotation_margin_by_trials"]
    for row in saved["examples"][:2]:
        gap = row["independent_standard_rotation_gap"]
        assert 4*errors[str(2**38)] < gap < 2*errors[str(2**24)]
        assert 0 < row["offset_in_counts"] < 0.034
        assert row["regular"]["arrival_degrees"] < 2
        assert row["with_fixed_radius_ratio"]["arrival_degrees"] > 9
    assert saved["examples"][2]["with_fixed_radius_ratio"]["arrival_degrees"] is None


@pytest.mark.parametrize("mu,k,lam", [(0, 0, 2), (0, .2, 1.7), (0, -.6, 3),
                                     (.2, .1, 1.2), (.3, .05, 2), (.1, -.2, 1.8)])
def test_known_geometry(mu, k, lam):
    # Calculate local times and work independently in the areal coordinate.
    a = 3.75
    b = lam*a

    def lapse2(r):
        return 1 - mu*a/r - k*(r/a)**2

    f = lapse2(a)
    dt = quad(lambda r: 1/lapse2(r), a, b)[0]
    ta, tb = [dt*sqrt(lapse2(r)) for r in (a, b)]
    work = (1/a-1/b)/sqrt(f)
    p, z = work*ta, tb/ta
    if mu == 0:
        assert read.regular(p, z) == pytest.approx(lam, abs=1e-10)
    inferred = read.annulus(p, z, lam)
    result = read.geometry(p, z, lam, inferred)
    assert inferred == pytest.approx(f, abs=1e-10)
    assert result["inner_radius_over_half_time"] == pytest.approx(a/ta, abs=1e-10)
    assert result["Lambda_times_half_time_squared"] == pytest.approx(3*k*(ta/a)**2, abs=1e-10)
    assert result["twice_mass_over_inner_radius"] == pytest.approx(mu, abs=1e-10)


def product_bounds(f, bins=256):
    # Independent rational sums bound the integral at the proposed ratio.
    lower, h = F("1.0801234497"), F("1.0801234498")
    assert lower*lower < F(7, 6) < h*h
    z2 = F(29, 30)
    d0, d1 = 1+lower+lower*lower, 1+h+h*h
    low = high = 0
    for i in range(bins):
        u, v = F(i, bins), F(i+1, bins)
        x, y = 1+u*(lower-1), 1+v*(h-1)
        # The quadratic u(1-u) is monotone on each bin for even bins.
        assert not u < F(1, 2) < v
        lo, hi = sorted((u*(1-u), v*(1-v)))
        left = (lower-1)**2 * lo * (1+lower+x)/d1 + f*(1+u*(1+x+x*x)*(lower*z2-1)/d1)
        right = (h-1)**2 * hi * (1+h+y)/d0 + f*(1+v*(1+y+y*y)*(h*z2-1)/d0)
        low += (10**8*x)//right
        high -= (-10**8*y)//left
    return (lower-1)**2*low/(h*bins*10**8), (h-1)**2*high/(lower*bins*10**8)


def test_angle_separation_and_blockage():
    # Under the supplied units the two-step product is the larger of
    # the one- and two-step products. Both require F(a)>0.00009.
    p2 = F("137.036") / 18
    assert product_bounds(F("0.00009"))[0] > p2
    upper = F("1.081")
    # F(x)/x^2 <= bow + f*upper. Bound sin(12 deg) < 0.21.
    bow = (upper-1)**2*(2*upper+1)/12
    floor = F("0.00009")
    assert (bow + floor*upper)*F("0.21")**2 < floor
    # Four steps force F(a)<0.00002. At the midpoint F(x)/x^2
    # exceeds the bow contribution alone. sin(8 deg)>0.139.
    assert product_bounds(F("0.00002"))[1] < 2*p2
    mid = F("0.08")**2*3/(4*(1+upper+upper*upper)*upper**3)
    assert F("0.139")**2*mid > F("0.00002")
    z = sqrt(29/30)
    assert read.regular_product(5, z) < float(p2)/2
    b0 = degrees(asin(z*sin(radians(12))/5))
    b1 = degrees(asin(sqrt(29/35)*sin(radians(8))))
    assert b0 + 2 < b1 - 2


def test_invalid_inputs():
    with pytest.raises(ValueError):
        read.regular_product(1.2, 1.3)
    with pytest.raises(ValueError):
        read.regular(0, .99)
    with pytest.raises(ValueError):
        read.annulus(1, .99, .9)


def test_equal_clocks_allow_flat_and_curved():
    """Send both inverse solutions through the forward radial clock and ray."""
    pair = read.read()["equal_clocks"]
    for name, target, angle in [("regular", 0, 1.04648),
                                ("with_fixed_radius_ratio", 1.157038, 9.25142)]:
        record = pair[name]
        a = record["inner_radius_over_half_time"]
        b = a*record["radius_ratio"]
        mu = record["twice_mass_over_inner_radius"]
        curvature = record["Lambda_times_half_time_squared"]
        assert curvature == pytest.approx(target, abs=1e-5)

        def lapse2(r):
            return 1 - mu*a/r - curvature*r*r/3

        # Both positive end lapses, concave throughout for nonnegative mass and lambda.
        assert mu >= 0 and curvature >= 0
        assert lapse2(a) > 0
        assert lapse2(b) == pytest.approx(lapse2(a), abs=1e-9)
        assert sqrt(lapse2(a))*quad(lambda r: 1/lapse2(r), a, b)[0] == pytest.approx(1, abs=2e-5)
        assert (1/a - 1/b)/sqrt(lapse2(a)) == pytest.approx(pair["product"], abs=2e-5)
        assert record["critical_angle"] > 10
        assert degrees(asin(sin(radians(10))*a/b)) == pytest.approx(angle, abs=1e-4)
