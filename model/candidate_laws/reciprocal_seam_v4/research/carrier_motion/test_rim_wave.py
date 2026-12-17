"""Independent spherical wave, gate, flight and conformal controls."""

from math import pi, sqrt

import numpy as np
import pytest
from scipy.special import roots_legendre, spherical_jn

from . import rim_wave as app
from .test_motion import same, saved


def test_replay_and_held_signs():
    d = app.make()
    same(d, saved("rim_wave"))
    assert [q["threshold_words"] for q in d["comparisons"]] == [8, 2, 8]
    for row in d["comparisons"]:
        assert row["corner_gap"] < 3e-11
        assert row["gain_gap"] > 1e-7
        assert (
            abs(row["area_from_records"] - row["survey_area"])
            < row["area_allowance"]
            < 0.03
        )
    assert (
        max(
            abs(
                np.subtract(
                    *(v["common_squared_distances"] for v in d["clocks"].values())
                )
            )
        )
        < 1e-13
    )


def test_direct_positive_frequency_projection():
    # Integrate the plane waves along energy first. Smearing width
    # a=w cosh(t) gives the multiplier E*exp(-a E) (w=1).
    # Use normalized angular harmonic plane-wave integrals, with
    # spherical Bessel functions carrying the absolute phase.
    f, h = roots_legendre(216)
    y, dy = (1 + f) * 26, h * 26
    u, v = roots_legendre(72)
    time = (1 + u) * 7
    for beta, width in app.PROGRAMMES[:2]:
        beam = app.BEAM * app.levels(beta) / width
        # y=awavenumber. The time substitution absorbs the singularity
        # at zero energy and the tail is O(exp(-3t)).
        c = np.cosh(time)[:, None]
        rho = (2 / pi) * 7 * v[:, None] / c**3 * (dy * y**2 * np.exp(-y))
        expected = []
        for j in range(6):
            wave = spherical_jn(j, beam * y / c)
            expected.append(np.sum(rho * wave * wave))
        assert (
            np.max(
                abs(np.array(expected) / expected[0] - app.readings(beta, width)[:6])
            )
            < 1e-11
        )


def test_tail_and_margins():
    for beta, width in app.PROGRAMMES:
        ratio = app.BEAM * app.levels(beta) / width
        r = (sqrt(1 + 4 * ratio**2) - 1) / (sqrt(1 + 4 * ratio**2) + 1)
        values = app.readings(beta, width)
        assert max(abs(values - r ** np.arange(25))) < 2e-13
        for delta in [-app.EPS, app.EPS]:
            assert app.count(values + delta)[0] == app.count(values)[0]
        L = app.N
        assert (
            abs(
                np.arange(L + 1) @ values
                + r ** (L + 1) * (L + 1 - L * r) / (1 - r) ** 2
                - ratio**2
            )
            < 3e-11
        )
    with pytest.raises(ValueError, match="uncertain"):
        app.decode(np.array([1.0, 0.25, 0.2]), L=2, m=2)


def test_monotone_and_discriminating_controls():
    reports = saved("rim_wave")["comparisons"]
    assert max(abs(q["volume"] - 4 * pi * app.BEAM**3 / 3) for q in reports) < 1e-12
    x, y, unchanged = reports
    assert (
        x["allotments"] > y["allotments"] and x["allotments"] == unchanged["allotments"]
    )
    assert y["survey_area"] == unchanged["survey_area"]
    # A fixed width separates the two geometries, while locking to the
    # source chart does not. On an equal-volume family, all gates nest.
    last = np.zeros(24)
    for b in np.linspace(0.8, -0.8, 21):
        levels = app.readings(b, 1)
        n = np.floor(levels[1:] * app.M + 0.5)
        assert np.all(n >= last)
        last = n
    bits, values = app.signs(0, 1)
    assert np.all(np.sign(values) == bits)
    values[:, 1] *= -1
    assert np.sum(np.any(np.sign(values) != bits, axis=1)) == 8
