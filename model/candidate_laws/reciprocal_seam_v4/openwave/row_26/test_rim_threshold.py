"""Full finite optical trajectories, coefficient limits and independent bit checks."""

from itertools import product
import json
from math import cos, exp, prod, sin, sinh, sqrt

import pytest
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from . import rim_threshold as survey


def flight(home, span, t, spatial, shift=0):
    """Shoot the null geodesic in the driven metric to its radial turning point."""

    def metric(r):
        h = 1 - r * r
        if spatial:
            f = h - 2 * t / r
            return sqrt(f) * exp(t * shift), f, (t / r**2 - r) / f
        n = sqrt(h) * exp(t * (survey.lapse_only(r) + shift))
        return n, h, -r / h + t * (3 - 1 / h) / (r**2 * h)

    # Integrate in optical arclength, with tilt measured from the tangent.
    def rhs(_, state):
        r, _, tilt = state
        n, f, dl = metric(r)
        return (
            n * sqrt(f) * sin(tilt),
            n * cos(tilt) / r,
            n * sqrt(f) * (1 / r - dl) * cos(tilt),
        )

    length = span * sqrt(1 - home**2) / metric(home)[0]

    def ray(tilt):
        path = solve_ivp(
            rhs,
            (0, length / 2),
            (home, 0, tilt),
            method="DOP853",
            atol=2e-15,
            rtol=3e-13,
        )
        assert path.success
        return path.y[:, -1]

    tilt = brentq(lambda a: ray(a)[2], -0.35, 0, xtol=1e-14)
    radius, angle, final = ray(tilt)
    assert radius > survey.U and abs(final) < 1e-12
    return sin(angle) ** 2


@pytest.mark.parametrize(("home", "span"), survey.SETTINGS)
@pytest.mark.parametrize("spatial", [True, False])
def test_held_flight(home, span, spatial):
    q = sqrt(1 - home**2)
    assert flight(home, span, 0, spatial) == pytest.approx(
        (q * sinh(span / 2) / home) ** 2, abs=1e-12
    )

    def slope(step):
        return (
            flight(home, span, step, spatial, 3) - flight(home, span, -step, spatial, 3)
        ) / (2 * step)

    derivative = (4 * slope(0.0001) - slope(0.0002)) / 3
    target = survey.target(home, span)
    alternative = survey.response(home, span, lambda _: 0, survey.lapse_only)
    assert derivative == pytest.approx(target if spatial else alternative, abs=3e-11)
    assert abs(target - alternative) > 6e-8


def test_small_chord():
    for r in (0.3, 0.375, 0.45):
        h = 1 - r * r

        def coefficients(span):
            tau = span * sqrt(h)
            answer = survey.target(r, span)
            difference = answer - survey.response(
                r, span, lambda _: 0, survey.lapse_only
            )
            return 48 * r**4 * answer / tau**4, 1440 * r**6 * difference / tau**6

        # Extrapolate in span² at 1, 4, 9. Larger spans limit the loss
        # of precision when differencing two almost equal quadratures.
        p1, j1 = coefficients(0.03)
        p2, j2 = coefficients(0.06)
        p3, j3 = coefficients(0.09)
        assert (15 * p1 - 6 * p2 + p3) / 10 == pytest.approx(
            2 * (3 * r * r - 2) / (r * h * h), rel=1e-5
        )
        assert (15 * j1 - 6 * j2 + j3) / 10 == pytest.approx(3 * r / h**3, rel=1e-5)
    with pytest.raises(ValueError):
        survey.target(0.2501, 0.09)


def test_blind_marginal_and_independent_products():
    result = survey.report()
    old = json.loads(survey.OUT.read_text())
    assert result["fitted_mean_gain"] == pytest.approx(old["fitted_mean_gain"])
    assert result["rms_residual"] == pytest.approx(
        old["rms_residual"], rel=1e-7, abs=1e-14
    )
    assert abs(result["mean_residual"]) < 1e-15
    assert result["rms_residual"] > 1e-8
    for row, saved in zip(result["settings"], old["settings"], strict=True):
        for key, value in row.items():
            assert value == pytest.approx(saved[key], rel=1e-8, abs=1e-14)
        assert row["eta_slopes"][1] == pytest.approx(2 * row["eta_slopes"][0])
    # Enumerate a separate pair of Bernoulli differences at one shared question.
    probs = [0.34, 0.32, 0.34, 0.32]
    target = 0.03
    moment = 0
    for a, b, c, d in product((0, 1), repeat=4):
        weight = prod(
            p if bit else 1 - p for p, bit in zip(probs, [a, b, c, d], strict=True)
        )
        moment += weight * (a - b - target) * (c - d - target)
    assert moment == pytest.approx((0.34 - 0.32 - target) ** 2, abs=1e-15)
