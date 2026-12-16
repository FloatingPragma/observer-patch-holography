"""Independent age integral and outward bounds for the quoted tolerance box."""

from fractions import Fraction as F
import json

import pytest
from scipy.integrate import quad

from . import stellar_clock as sc


def test_rational_bound_for_every_integer_level():
    # V^2 in (km/s/Mpc)^2, using exact decimal unit conventions.
    lo, hi = sc.census.pi_bounds()
    mpc = F("3.0856775814913673e19")
    k = 4 * (mpc * F(sc.census.C)) ** 2 / (sc.census.CELLS * sc.census.PIXEL)
    ell, width = F(sc.census.ELL), F("0.000036e-35")
    assert 4 * k * lo / (ell + width) ** 2 > 110**2  # L <= 201
    v = F("55.27")
    assert k * hi / (ell - width) ** 2 < v**2  # L >= 202
    rate = F("71.341")
    for h, e in sc.LOCAL.values():
        assert F(str(h)) - 2 * F(str(e)) >= rate
        assert F(str(h)) + 2 * F(str(e)) < 110
    for p in sc.STARS.values():
        a, s, b = map(lambda n: F(str(n)), p)
        assert a - 2 * (s + b) >= F("12.65")
    # Upper geometric tail of atanh(x)/x evaluated at the least favourable corner.
    t = (v / rate) ** 2
    n = 18
    series = sum(t**j / (2 * j + 1) for j in range(n))
    series += t**n / ((2 * n + 1) * (1 - t))
    assert 2 * mpc * series / (3 * F("3.15576e16") * rate) < F("12.173")


def test_age_integral_and_varying_history():
    v = sc.vacuum()
    for h in (67.4, 71.341, 73.264):
        # Integrate dt = da/(a H(a)), after a = x^2, at three pressure ratios.
        for w in (0.0, 1 / 3, -0.2):
            n = 3 * (1 + w)
            years = quad(
                lambda x: 2
                * sc.UNIT
                * x ** (n - 1)
                / (h**2 - v**2 + v**2 * x ** (2 * n)) ** 0.5,
                0,
                1,
            )[0]
            assert years == pytest.approx(sc.years_limit(h, v) / (1 + w), abs=1e-8)
            if h == 73.264:
                assert (years > 13.61) == (w < 0)
    with pytest.raises(ValueError):
        sc.years_limit(v, v)


def test_receipt():
    fresh = json.loads(json.dumps(sc.report()))
    saved = json.loads(sc.OUT.read_bytes())
    for key in ("primary", "stellar_Gyr", "local_km_s_Mpc"):
        assert fresh.pop(key) == saved.pop(key)
    for case, result in fresh.pop("twice_width").items():
        assert result == pytest.approx(saved["twice_width"][case], abs=1e-10)
        assert result["excess_rate"] > 1.41
    assert len(saved.pop("twice_width")) == len(sc.LOCAL)
    assert fresh.keys() == saved.keys()
    for key, value in fresh.items():
        assert value == pytest.approx(saved[key], abs=1e-10)
    assert fresh["cmb_control"]["excess_rate"] < 0
    assert fresh["at_lowest_rate"]["max_horizon_area_ratio"] < 0.924
    v = fresh["at_lowest_rate"]["min_required_vacuum"]
    assert sc.years_limit(71.341, v) == pytest.approx(12.65, abs=1e-10)
