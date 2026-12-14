"""Independent static junction, stress and observer checks."""

import json
from math import ceil, log, sqrt

import pytest

from . import same_interior as s
from ...runner import check


def test_receipt_and_times():
    d = s.read()
    check(d, json.loads(s.OUT.read_bytes()))
    core = json.loads(s.rim_tide.OUT.read_bytes())["synthetic"]
    u = d["nominal_u"]
    y = core["rim_y"]
    assert 2 * u == pytest.approx(1 - y * y, abs=1e-15)
    # Inner log lapse derivative wrt x at x=1.
    assert core["power"] * log(core["z"]) == pytest.approx(u / (1 - 2 * u), abs=1e-10)
    # Constant-lapse control has unchanged spatial metric.
    base = json.loads(s.rim_tide.source.OUT.read_bytes())["synthetic"]
    k = base["profiles"]["no_offset"]["radius_ratio"]
    w = core["mixture"]
    delta = k**-3 - 1
    flight = (
        base["flat_radius_in_ticks"]
        * k
        * (1 + delta * ((1 - w) * 13 / 33 + 5 * w / 13))
    )
    lo, hi = core["one_way_bounds"]
    assert lo < flight < hi and ceil(flight) == 2
    assert [ceil(n + 1 - n % 2 + flight) for n in [2, 3, 4]] == [5, 5, 7]
    for n in [0, 128, 2**14, 2**20]:
        assert ceil(n + 1 + flight) == n + 3


def test_static_control_stress_and_release():
    u = s.read()["nominal_u"]
    beta = u / (1 - 2 * u)
    for name in ("vacuum", "matched", "constant"):
        m0, n0, j0 = s.annulus(u, name, 1)
        assert m0 == u and n0 == 1 and j0 == (0 if name == "constant" else u)
        assert s.annulus(u, name, 2)[2] == (u / 4 if name == "vacuum" else 0)
        # Independent derivatives away from interfaces, units 4π G r².
        for x in (1.01, 1.3, 1.7, 1.8, 1.95):
            step = 0.0002
            m, n, j = s.annulus(u, name, x)
            ma, na, _ = s.annulus(u, name, x - step)
            mb, nb, _ = s.annulus(u, name, x + step)
            rho = (mb - ma) / (2 * step)
            f = 1 - 2 * m / x
            df = 2 * m / x**2 - 2 * rho / x
            dn = (nb - na) / (2 * step * n)
            ddn = (nb - 2 * n + na) / (step**2 * n)
            pr = x * f * dn - m / x
            pt = x * x * (f * (ddn + dn / x) + df * (dn + 1 / x) / 2) / 2
            assert f * dn == pytest.approx(j, abs=2e-9)
            if name == "vacuum":
                assert abs(rho) + abs(pr) + abs(pt) < 1e-7
            else:
                g = max(0, 1 - log(x) / log(s.HALT)) if name == "matched" else 0
                dg = -1 / log(s.HALT) if g else 0
                assert rho == pytest.approx(u, abs=1e-12)
                assert pr / u == pytest.approx(g - 1, abs=2e-7)
                assert pt / u == pytest.approx((dg + beta * g * g) / 2, abs=2e-6)


def test_outer_clock_pair():
    from fractions import Fraction as F

    low = F(65, 10000)
    assert (1 - low) / (1 - 8 * low / 7) > (1 + F(467, 10**6)) ** 2
    assert 16384 * F(467, 10**6) > F(765, 100)
    for u in (0.0065, 0.012, 0.016999):
        for key in ("vacuum", "matched", "constant"):
            ratio = s.annulus(u, key, 2)[1] / s.annulus(u, key, 7 / 4)[1]
            if key == "vacuum":
                assert (ratio - 1) * 16384 > 7.65
            else:
                assert ratio == 1


def test_flight_and_spatial_distance():
    for u in (0.0065, 0.012, 0.016999):
        vac, alt, zero = [s.survey(u, key) for key in ("vacuum", "matched", "constant")]
        y = sqrt(1 - 2 * u)

        def primitive(x):
            return sqrt(x * (x - 2 * u)) + 2 * u * log(sqrt(x) + sqrt(x - 2 * u))

        assert abs(vac["length"] - (primitive(2) - primitive(1))) < 1e-13
        assert (
            abs(vac["half_echo"] - y * (1 + 2 * u * log((2 - 2 * u) / (1 - 2 * u))))
            < 1e-13
        )
        assert vac["H"] < -0.000439
        for other in (alt, zero):
            assert abs(other["length"] - 1 / y) < 1e-13
            assert other["H"] > 0.000271
            assert 2 * (other["half_echo_1p75"] - vac["half_echo_1p75"]) > 0.00209
            assert other["length"] - vac["length"] > 0.00198
            assert 2 * (other["half_echo"] - vac["half_echo"]) > 0.00416
