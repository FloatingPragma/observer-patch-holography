"""Direct radial quadrature, independent of the angle-coordinate integration."""

from fractions import Fraction as F
import json
from math import acos, exp, expm1, hypot, sin, sqrt

import pytest
from scipy.integrate import quad
from scipy.optimize import brentq

from . import rim_chord as c
from ...runner import check

OUT = json.loads(c.OUT.read_bytes())
SRC = json.loads(c.src.OUT.read_bytes())


def test_replay_and_flat_chord():
    check(c.run(), OUT)
    assert OUT["measured_delay"] is OUT["measured_bend"] is None
    beta = OUT["launch_sine"]
    flat = OUT["flat_control"]
    assert flat["angular_sweep"] == pytest.approx(2 * acos(beta), abs=1e-13)
    assert flat["time_over_R"] == pytest.approx(2 * sqrt(1 - beta**2), abs=1e-13)
    assert abs(flat["delay_over_R"]) < 1e-13 and abs(flat["bend"]) < 1e-13


def test_rational_margins():
    b = F(3, 4)
    eps = F(str(SRC["clock_excess_cap"]))
    # Alternating cosine upper bound gives acos(3/4) < t, so the exact
    # integral sqrt(1-b²)-b acos b exceeds .119 by a rational margin.
    t = F(".72274")
    assert 1 - t**2 / 2 + t**4 / 24 - t**6 / 720 + t**8 / 40320 < b
    assert F(".119") + b * t < F(".66143")
    assert F(".66143") ** 2 < 1 - b * b
    # The missing turn angle is at most .00026 and the minimum angular
    # weight on the outer interval is greater than 1.13.
    delta = F(".00026")
    assert (1 + eps) * (1 - delta**2 / 2 + delta**4 / 24) < 1
    assert F("1.13") ** 2 * ((1 + eps) ** 2 - b * b) < b * b
    for row, source in zip(OUT["conditional"], SRC["conditional"], strict=True):
        assert row["flat_area_cap"] == source["flat_area_cap"]
        D = F(".00089") * 3 / (2 * F(str(row["flat_area_cap"])))
        assert float(D) == source["volume_excess_lower"]
        delay = 2 * F(".119") * (D - eps) / (1 + eps)
        bend = 2 * (F("1.13") * (1 - b**3) * D / 3 - delta)
        assert float(delay) == row["one_way_delay_over_R_lower"] > 0
        assert float(bend) == row["bend_lower_rad"]
    assert OUT["conditional"][0]["bend_lower_rad"] > 0.000426
    assert OUT["conditional"][-1]["bend_lower_rad"] < 0


def radial(data, wiggle):
    """Integrate along x²=x0²+t² to cancel the square-root turning point."""
    a, b, m = data["a"], data["b"], data["power"] - 1
    beta = OUT["launch_sine"]
    k = (a + b) / (1 - 2 * (a + b))
    # Add delta*T3(x)^2 while preserving the endpoint clocks and the
    # vacuum-matching rim derivative. The spatial profile is unchanged.
    n = 2 * m if wiggle else m
    delta = k / (2 * m - 18) if wiggle else 0
    r = (k - 18 * delta) / n
    assert abs(expm1(r + delta) - data["relative_lapse_excess"]) < 1e-18
    assert r > 0 and expm1(r + delta) < SRC["clock_excess_cap"]

    def log_lapse(x):
        return r * x**n + delta * (x * (4 * x * x - 3)) ** 2

    if wiggle:
        assert log_lapse(0.75) > log_lapse(0.85) < log_lapse(1)
        # The extra slope can be negative only above x=.5. The lower
        # bound on U'/U there dominates its magnitude.
        assert 4 * a * 0.5**3 > 54 * delta and k + 54 * delta < 1
    x0 = brentq(lambda x: x * exp(log_lapse(1) - log_lapse(x)) - beta, 0, 1, xtol=1e-15)
    assert x0 < 0.76 and m > 10**7

    def terms(t, angle):
        x = hypot(x0, t)
        y = sqrt(1 - 2 * (a * x**4 + b * x**m))
        ratio = exp(log_lapse(1) - log_lapse(x))
        # log N(x) - log N(x0), with the polynomial difference factored.
        # The thin term at tangency is below .76**10_000_000.
        slope = 16 * (x**4 + x0 * x0 * x * x + x0**4) - 24 * (x * x + x0 * x0) + 9
        shift = r * (x**n - x0**n) + delta * t * t * slope
        jac = 1 / sqrt(1 - x0 * x0 * expm1(2 * shift) / (t * t))
        return jac / y * (beta / (ratio * x * x) if angle else ratio)

    end = sqrt(1 - x0 * x0)
    # Resolve the thin near-rim terms independently in the radial variable.
    edges = [0, *(sqrt((1 - z / m) ** 2 - x0 * x0) for z in (64, 8, 1, 0))]
    assert edges[-1] == end

    def integrate(angle):
        return 2 * sum(
            quad(terms, lo, hi, args=(angle,), epsabs=1e-14, epsrel=1e-12)[0]
            for lo, hi in zip(edges[:-1], edges[1:], strict=True)
        )

    phi = integrate(True)
    time = integrate(False)
    return dict(
        angular_sweep=phi,
        time_over_R=time,
        bend=phi - 2 * acos(beta),
        delay_over_R=time - 2 * sin(phi / 2),
    )


def test_endpoint_tags_do_not_bound_the_whole_lapse():
    data = SRC["synthetic"]
    n = data["power"] - 1
    z = 1 + data["relative_lapse_excess"]
    # Add a bump to log N. It and its derivative vanish at both stations.
    # d(log U)/dx >= 4a x³ and the bump derivative >= -8e-5 x³.
    assert 4 * data["a"] > 0.02 > 8e-5
    x = 1 / sqrt(3)
    bump = 1.0e-5 * x**4 * (1 - x * x) ** 4
    assert exp(bump) > 1 + SRC["clock_excess_cap"] > z
    assert 1.0e-5 * (1 / 9) * (2 / 3) ** 4 - SRC["clock_excess_cap"] > 1.8e-7
    assert n > 0


def test_radial_coordinates_and_nonmonotone_lapse():
    for wiggle in [False, True]:
        result = radial(SRC["synthetic"], wiggle)
        if not wiggle:
            assert result == pytest.approx(OUT["tension_control"], abs=2e-12, rel=0)
        for row in OUT["conditional"]:
            assert result["delay_over_R"] > row["one_way_delay_over_R_lower"]
            assert result["bend"] > row["bend_lower_rad"]
