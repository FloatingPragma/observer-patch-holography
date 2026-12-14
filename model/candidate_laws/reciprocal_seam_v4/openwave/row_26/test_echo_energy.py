"""Reconstruct both bounds, the limiting steps and a delay that restores the bins."""

from fractions import Fraction as F
import json
from math import ceil, exp, pi, sqrt

import pytest
from scipy.integrate import quad

from . import echo_energy as m
from ...runner import check


def test_readout():
    d = m.run()
    check(d, json.loads(m.OUT.read_bytes()))
    ref = d["conditional"]["sharp_step"]["reference"]["if_delay_at_most_1_5_and_vacuum"]
    assert ref["compactness_min"] > 0.97815 and ref["escape_sine_max"] < 0.376
    assert ref["outer_over_rim_min"] > 4.8365
    ref = d["conditional"]["sharp_step"]["reference"]["if_delay_at_most_two_and_vacuum"]
    assert ref["compactness_min"] > 0.89338 and ref["escape_sine_max"] < 0.758
    assert ref["outer_over_rim_min"] > 2.278
    assert d["measured_mass"] is None
    assert d["measured_curvature"] is None
    assert d["observed_propagation_delay"] is None
    b = d["conditional"]["sharp_step"]
    assert b["reference"]["price_ceiling_one_delay"] < 0.12664
    assert b["reference"]["necessary_extra_delay"] > 1.0865
    assert b["optical"]["necessary_extra_delay"] > 0.5866
    assert d["conditional"]["elementary"]["optical"]["necessary_extra_delay"] > 0.302
    assert d["conditional"]["elementary"]["reference"]["necessary_extra_delay"] < 1
    annulus = b["optical"]["if_one_delay_and_vacuum"]
    assert annulus["outer_over_rim_min"] > 5.65
    h = annulus["compactness_min"]
    x = 1.5 * h
    assert 1 < x < 2
    assert 0.5 * sqrt((1 - h / x) / (1 - h)) / x > 1
    assert abs(annulus["escape_sine_max"] * sqrt((1 - h / x) / (1 - h)) / x - 1) < 1e-12


def test_exact_rounding():
    # Use deliberately looser rational endpoints, with price in multiples of pi.
    d = m.run()
    i, z, a, e = F("1.238894"), F(129, 128), F(".533524"), F(".041508")
    assert i > d["volume_ratio_upper"] and i < F("1.074018") ** 3
    assert a > d["target_eta_area_upper"]
    assert e < d["price_lower_if_proper_energy"] / pi
    j = 1 + (z * i - 1) / 6 + (z - 1) ** 2 / (2 * z)
    assert 2 * j * a * z * z * i / (F("3.14159") ** 2 * e) < F("3.414")
    assert 2 * j * a * F("1.074018") / (F("3.14159") ** 2 * e) < F("2.914")


def test_step_bound():
    for t in [F(1, 100), F(1, 4), F(1, 2)]:
        for k in range(100):
            r = F(k, 100)
            u = 1 + t / (1 - r**3)
            assert (1 - r) * (u + 1 / u - 2) <= t / 3
            assert (1 + r + r * r) * (1 - r**3 + t) - 3 * t == (1 - r) * (
                (1 + r + r * r) ** 2 - (r + 2) * t
            )
    with pytest.raises(ValueError):
        m.ceilings(1.51, 1)
    # With enough excess, even a constant step breaks this inequality.
    assert F(2) + F(1, 2) - 2 > F(1, 3)


def test_proper_energy_and_angular_weight():
    # Integrate the normal contraction itself, including profiles with y>1.
    def mean(f):
        return quad(f, 0, 1)[0]

    for c in [0, 0.002, 0.006]:
        for b in [0, 0.01, 0.2, 0.6]:

            def n(x):
                return exp(c * x * x)

            def y(x):
                return n(x) / (1 + b * x * x)

            def integrand(x):
                dy = 2 * x * y(x) * (c - b / (1 + b * x * x))
                return (1 - y(x) ** 2 - 2 * x * y(x) * dy) / (2 * y(x))

            j = mean(integrand)
            assert abs(j + y(1) - mean(lambda x: (y(x) + 1 / y(x)) / 2)) < 1e-12
            i = mean(lambda x: 3 * x * x / y(x))
            lim = m.ceilings(i, n(1))
            assert j + y(1) <= lim["sharp_step"] + 1e-12
            assert mean(lambda x: n(1) / n(x) / y(x)) <= lim["optical"] + 1e-12
            assert (
                mean(lambda x: n(x) * integrand(x)) / n(1) + y(1)
                <= n(1) + (n(1) * i - 1) / (6 * n(1)) + 1e-12
            )


def test_delayed_control():
    d = m.run()
    ex = d["delayed_example"]
    c, k = ex["log_z"], ex["clock_power"]
    w, p = ex["width"], ex["power"]

    def u(x):
        return 1 + ex["a"] * x * x / (x * x + w * w) + ex["b"] * x**p

    def n(x):
        return exp(c * x**k)

    def mean(f):
        return quad(
            f,
            0,
            1,
            points=[w, 0.01, 0.99, 0.999, 0.9999, 0.99999, 0.999999],
            epsabs=1e-12,
            epsrel=1e-12,
        )[0]

    assert u(0) == 1 and abs(u(1) - 50) < 1e-12 and ex["a"] > 0 and ex["b"] > 0
    assert abs(2 * c * k - (u(1) ** 2 - 1)) < 1e-10
    beam = json.loads(m.prompt_balance.OUT.read_bytes())["trials"]
    area = beam["uniform"]["indicator"]
    i = (beam["reference"]["indicator"] / area) ** 1.5
    assert abs(mean(lambda x: 3 * x * x * u(x)) - i) < 1e-11
    assert abs(mean(u) - ex["mean_U"]) < 1e-11
    lo, hi = ex["inverse_price_if_rim_slope_known"]
    assert lo < d["nominal_action_per_count"] < hi and hi - lo < 0.006
    with pytest.raises(ValueError, match="inconsistent"):
        m.infer_price(i, area, n(1), 2.77, 1)
    j = mean(lambda x: (u(x) + 1 / u(x)) / 2) - 1 / u(1)
    r = j * area / (pi * d["nominal_action_per_count"])
    for key, flight, z in [
        ("reference_flight", 2 * r * i ** (1 / 3), 1),
        ("target_flight", 2 * r * mean(lambda x: u(x) * n(1) / n(x)), n(1)),
    ]:
        lo, hi = ex[key]
        assert lo < flight < hi and z <= d["clock_ratio_upper"]
        for f in (lo, hi):
            # Give 16 the optical midpoint. Its actual lapse is somewhere
            # in the admissible range. Both launch and response are sampled.
            for k in range(1, 131):
                assert (k - 1) * z + f / 4 <= k
                assert k * z <= k + 0.165 < (k + 1)
                assert k * z < k + 0.165 + f / 4 <= (k + 1) * z
                assert k < k * z + f / 4 <= k + 1
            assert [ceil((s + 1 + 0.165 + f / 4) / z) for s in [0, 4, 6]] == [2, 6, 8]
            sends = [0, 63, 64, 65, 66, 128, 2, 3, 4]
            assert [ceil((s + 2 - s % 2) * z + f / 4) for s in sends] == [
                3,
                65,
                67,
                67,
                69,
                131,
                5,
                5,
                7,
            ]
            assert 1 < 4 * z - 3 * f / 4 < 2


def test_bearing_replaces_outer_clock():
    d = m.run()["held_bearing_test"]
    y = d["direct_arrival_rim_slope_floor"]
    assert 0.35125 < y < 1 / sqrt(3)
    assert abs(1.5 * sqrt(3) * y * (1 - y * y) - 0.8) < 1e-14
    assert d["price_upper_if_direct_arrival"] < 0.1259
    for sine in [0.01, 0.02, 0.04, 0.05]:
        # Escaping ray on the synthetic profile, y_R=1/50.
        x = 1.5 * (1 - 1 / 2500)
        assert sine * sqrt((1 - 2 / 3) * 2500) / x < 1
        terminal = sine * sqrt(2501 / 2) / 2
        ratio = 2 * terminal / sine
        assert abs(1 / sqrt(2 * ratio * ratio - 1) - 0.02) < 1e-12
