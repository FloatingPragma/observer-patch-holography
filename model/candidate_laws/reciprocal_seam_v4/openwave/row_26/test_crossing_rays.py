"""Independent checks of the two bearings on moving comparison charts."""

import json
from math import cos

import numpy as np
import pytest

from . import crossing_rays as r


def test_covariant_equations():
    # Check the affine equations by differentiating the metric directly.
    x, t, drive, kind = 0.31, 0.03, 0.012, "both"
    velocity = np.array([1.7, -0.53, 2.3])

    def metric(time, radius):
        n, f, *_ = r.chart(time, radius, drive, kind)
        return np.diag([-(n**2), 1 / f, radius**2])

    h = 1e-6
    dg = np.array(
        [
            (metric(t + h, x) - metric(t - h, x)) / (2 * h),
            (metric(t, x + h) - metric(t, x - h)) / (2 * h),
            np.zeros((3, 3)),
        ]
    )
    dp = np.einsum("ijk,j,k->i", dg, velocity, velocity) / 2
    change = dp - np.einsum("ijk,i,k->j", dg, velocity, velocity)
    expected = np.linalg.solve(metric(t, x), change)
    assert r.geodesic(x, t, velocity, drive, kind) == pytest.approx(expected, abs=1e-8)


@pytest.mark.parametrize("x", r.RADII)
def test_oblique(x):
    drive, kind = 0.004, "both"
    n, f, _, nx, pt, _ = r.chart(0, x, drive, kind)
    samples = []
    for c in (0.42, -0.83, 0.69):
        h = 1e-5
        entry = r.slopes(x, r.observe(x, drive, kind, c, h), h)
        assert entry[0] == pytest.approx(c, abs=1e-15)
        assert entry[2] == pytest.approx(x**2 * f, rel=1e-7)
        assert entry[1] == pytest.approx(nx - c * pt / (n * f**0.5), abs=1e-7)
        assert abs(entry[1] - (nx - pt / (c * n * f**0.5))) > 0.001
        samples.append(entry)
    for alt in samples[1:]:
        result, intercept, slope = r.recover(samples[0], alt)
        assert result == pytest.approx(x**2 * f * nx, abs=1e-7)
        assert intercept == pytest.approx(nx, abs=1e-7)
        assert slope == pytest.approx(-pt / (n * f**0.5), abs=1e-7)


def test_receipt():
    saved = json.loads(r.OUT.read_bytes())
    assert saved["observed_release"] is None
    for c, item in zip(r.DIRECTIONS, saved["sample_at_drive_step"], strict=True):
        actual = r.observe(r.RADII[0], r.STEP, "radial_change", c)
        assert item["theta"] == pytest.approx(actual["theta"], abs=1e-11)
        assert item["azimuth"] == pytest.approx(actual["azimuth"], abs=1e-12)
    for x, row in zip(r.RADII, saved["comparisons"], strict=True):
        assert x == row["x"]
        for kind in r.CHARTS:
            result = r.comparison(x, kind)
            assert result == pytest.approx(row["charts"][kind], abs=3e-8)
            if kind == "wave":
                expected = x**2 * (9 * (1 - x**2) * cos(9 * x) - 1.4 * x * cos(6 * x))
                # Central drive differences also have O(step^2) truncation.
                assert abs(expected - result["direct_release"]) < 2e-6
                assert expected < 0
            else:
                expected = int(kind in ("both", "static"))
                assert result["direct_release"] == pytest.approx(expected, abs=1e-12)
            assert abs(result["grazing"] - result["direct_release"]) < 2.2e-6
            assert abs(result["two_rays"] - result["direct_release"]) < 3e-6
            assert abs(result["max_held_slope_error"]) < 2e-8
            spurious = int(kind in ("both", "radial_change"))
            assert abs(result["naive_one_ray"] - expected - spurious) < 6e-6


def test_turning_or_radial_invalid_for_crossing_formula():
    for direction in (-1, 0, 1):
        with pytest.raises(ValueError):
            r.tangent(0.2, 0, "both", direction)
    with pytest.raises(ValueError):
        r.recover((0.6, 1, 2), (0.6, 1, 2))


@pytest.mark.parametrize("x", r.RADII)
def test_grazing_and_pulse_coverage(x):
    # Blank x=R sec(Phi). In the reference chart both sides of the turn
    # are outside the scalar support and inside its preparation diamond.
    from math import atanh, exp, sqrt, tan

    angle = r.HALF_ANGLE
    q = sqrt(1 - x**2)
    times = atanh(x * tan(angle) / q)
    assert 0 < times < 0.001
    samples = r.grazing(x, 0, "static")
    outer = x / cos(angle)
    assert all(abs(delta - (outer - x)) < 2e-15 for delta, _ in samples)
    assert abs((samples[1][1] - samples[0][1]) / (2 * angle) + 1 / q) < 2e-7
    assert abs(r.turn_reading(x, samples) + x**3) < 5e-7
    # The two crossing probes at radius x have |c|>.59 throughout this
    # small stencil, since sin(theta)=x sin(theta_0) q(r)/(r q(x)).
    inside = x - r.HALF_WIDTH
    assert outer < x + r.HALF_WIDTH
    assert 1 - (0.8 * x / (inside * q)) ** 2 * (1 - inside**2) > 0.59**2
    assert r.HALF_WIDTH / (0.59 * (1 - (x + r.HALF_WIDTH) ** 2)) < 0.001
    for radius in (inside, x + r.HALF_WIDTH):
        for time in (-0.001, 0.001):
            assert 0.01 < exp(time - atanh(radius)) / 2 < 0.4875
            assert 0.5125 < exp(time + atanh(radius)) / 2 < 0.99
    # In the dynamical chart a narrower angular stencil converges to
    # the independently known D=drive−x³ at the matched central radius.
    for t in (r.STEP, -r.STEP):
        a = r.HALF_ANGLE / 2
        read = r.turn_reading(x, r.grazing(x, t, "both", a), a)
        assert abs(read - t + x**3) < 2e-7


def test_single_forward_launch_in_dynamic_control():
    # Use only a tangent emission at x and the subsequent bearing & radius.
    from math import pi

    x, h = 0.2, 0.001
    for kind, target in (("both", 1), ("radial_change", 0)):
        for width in (h, h / 10):
            values = []
            for t in (r.STEP, -r.STEP):
                samples = r.grazing(x, t, kind, width)
                if kind == "radial_change" and t > 0 and width == h:
                    saved = json.loads(r.OUT.read_bytes())["sample_turn"]
                    np.testing.assert_allclose(saved, samples, atol=1e-12, rtol=1e-10)
                dr, angle = samples[1]
                bend = 2 * dr / width**2
                slope = (angle - pi / 2) / width
                values.append(bend**2 / (x * slope**2) - bend)
            result = (values[0] - values[1]) / (2 * r.STEP)
            assert 1.16 * width < result - target < 1.19 * width
