"""Checks independent of any force assumed for the test body."""

import json
from math import sqrt

import numpy as np
import pytest

from . import section_rays as s


def test_scalar_targets_and_empty_measurements():
    fresh = s.report()
    saved = json.loads(s.OUT.read_bytes())
    for name in ("source_sha256", "scope", "numerical_band"):
        assert fresh[name] == saved[name]
    for row, old in zip(fresh["targets"], saved["targets"], strict=True):
        for key, value in row.items():
            if value is None or isinstance(value, list):
                assert old[key] == value
            else:
                assert old[key] == pytest.approx(value, abs=1e-11)
        for name in ("measured_volume", "measured_mean_negative_bend"):
            assert row[name] is None
        assert row["expected_eta_normalized_volume"] == pytest.approx(row["energy"] / 4)
        assert row["expected_eta_mean_negative_bend"] == pytest.approx(
            3 * row["energy"] / 4
        )

    for row, old in zip(fresh["controls"], saved["controls"], strict=True):
        assert old["chart"] == row["chart"]
        for key, value in row.items():
            if key != "chart":
                assert old[key] == pytest.approx(value, abs=3e-6)
        assert abs(row["inferred_mean_release"] - row["probe_mean_release"]) < 3e-6
        assert row["max_clock_error_at_nodes"] < 4e-6
    assert fresh["controls"][1]["inferred_mean_release"] == pytest.approx(0)
    assert fresh["controls"][-1]["inferred_mean_release"] < -0.74
    for rival, old in zip(
        fresh["optically_degenerate"], saved["optically_degenerate"], strict=True
    ):
        assert old == pytest.approx(rival, abs=1e-11)
        assert rival["mean_negative_bend"] == 3
        assert rival["release_at_half"] == 1 - rival["shift"] / 4


def test_continuous_profile_has_one_free_constant():
    # m(r)=mr0+alpha*r²+lambda*r³. Neither sign of the mixed term is assumed.
    nodes, weights = np.polynomial.legendre.leggauss(18)
    x = 1.1 + 0.05 * nodes
    r = np.sqrt(1 - x**-2)
    alpha, m0 = 0.73, 0.22
    k = 3 * m0 / r**3 + alpha / r
    primitive = -m0 / r**3 - alpha / r
    mixed = np.cos(6 * r)
    fixed = 1 + np.sin(12 * r)
    j = (fixed + 2 * (m0 + alpha * r**2)) / r**3

    def pencil(z):
        return j + 2 * mixed * z - k * z**2

    z = 1 / sqrt(5)
    intercept, shape, flux = s.azimuthal(pencil(1), pencil(-1), pencil(z), z)
    np.testing.assert_allclose([intercept, shape, flux], [j, k, mixed])
    for shift in (-3, 0, 2):
        expected = m0 + alpha * r**2 + shift * r**3
        mass, release = s.section(
            r, weights, primitive + 4, intercept, weights @ expected / weights.sum()
        )
        np.testing.assert_allclose(mass, expected)
        np.testing.assert_allclose(release, fixed - 2 * shift * r**3)
    with pytest.raises(ValueError):
        s.azimuthal(1, 2, 3, 1)
    with pytest.raises(ValueError):
        s.section([0], [1], [0], [1], 1)


def test_held_bearings_and_rates():
    # Use the older independent bearing reader on the same passing ray.
    h, d = 0.001, 0.0001
    for r in (0.25, 0.375, 0.5):
        for kind in s.rays.CHARTS:

            def read(drive):
                left, right = s.rays.grazing(r, drive, kind, h)
                bearing = (right[1] - left[1]) / (2 * h)
                b, w = s.track(r, drive, kind, h)
                f = s.rays.chart(0, r, drive, kind)[1]
                return np.array([-b, -r * f / 2, bearing, w])

            p, m, a, b = (read(d) - read(-d)) / (2 * d)
            np.testing.assert_allclose(
                s.tangent_predictions(r, p, m), [a, b], atol=3e-5
            )
    assert s.tangent_predictions(0.25, 3, 1)[1] == pytest.approx(-1012 / 225)
    assert s.tangent_predictions(0.5, 3, 1)[1] == pytest.approx(-26 / 9)


def test_one_clock_comparison_in_fixed_units():
    # At a turn the proper local frequency is N dt/dell.
    # A lapse relabelling has no effect on its angular curvature.
    for radius in (0.25, 0.375, 0.5):
        b, w = s.track(radius, 0, "static", 0.001)
        assert b == pytest.approx(radius, abs=3e-7)
        assert w == pytest.approx(radius**2 / (1 - radius**2), abs=3e-7)
        a = s.track(radius, 0.0001, "lapse_only", 0.001)
        np.testing.assert_allclose(a, [b, w], atol=3e-9)
