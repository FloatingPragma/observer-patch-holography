"""Independent rays, rest acceleration, and a control invisible at both fixed rims."""

from math import atanh, exp, log, sqrt
import json

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import brentq

from . import one_path as o

U, V = o.U, o.V
MID = (U + V) / 2
SAVED = json.loads(o.OUT.read_text())


def test_whole_interval_signs_and_normalizations():
    cert = o.certificate()
    assert cert == pytest.approx(SAVED["weights"], abs=2e-14)
    for i in range(3):
        assert o.integral(lambda r: o.weights(r, cert)[i]) == pytest.approx(
            1, abs=1e-13
        )
    assert cert["duration"] == pytest.approx(o.beam.integrals()["delay"], abs=2e-14)
    assert cert["multiplier"] == pytest.approx(
        o.controls(cert)["equal"]["score"], abs=2e-13
    )
    assert o.ALPHA * 3 == pytest.approx(o.g(U))
    # The three direct signals can cross before a sequential echo fits.
    first = min(o.SENDS)
    last = max(o.SENDS) + cert["duration"] + 0.0002
    for settings, forecast in zip(
        o.tags.report()["forecasts"], SAVED["predictions"], strict=True
    ):
        lo, hi = settings["guarded_bins"]
        assert 0.5 * exp(first + atanh(U)) > hi
        assert 0.5 * exp(last - atanh(U)) < lo
        assert forecast["score_times_eta"] == pytest.approx(
            settings["energy"] * cert["multiplier"] / 4
        )
    assert 0.5 * exp(last + atanh(V)) < 0.99
    assert 0.5 * exp(first - atanh(V)) > 0.01
    assert 2 * cert["duration"] > last - first


def signals(N, F):
    """Solve for the incidence that hits the same destination at each drive."""
    az = SAVED["azimuth"]

    def speed(r, b):
        return 1 / sqrt(F(r) * (1 - (b * N(r) / r) ** 2))

    def lens(b):
        return quad(lambda r: b * N(r) * speed(r, b) / r**2, U, V)[0] - az

    b = brentq(lens, 0.05, 0.08, xtol=2e-15)
    travel = quad(lambda r: speed(r, b) / N(r), U, V)[0]
    assert abs(travel - SAVED["weights"]["duration"]) < 0.0002

    # Each observer supplies its own three stamps. Neither origin is supplied to compare().
    def x(t):
        return 0.3 + 2 * N(U) * t

    def y(t):
        return -0.8 + 3 * N(V) * t

    a, c, d = o.SENDS
    k, H = o.tags.compare(x(a), x(c), x(d + travel), y(d), y(a + travel), y(c + travel))
    assert k == pytest.approx(1.5 * N(V) / N(U), abs=1e-11)
    return log(H), log(b * N(U) / U), log(b * N(V) / V)


@pytest.mark.parametrize(
    "case,dm,dy",
    [
        ("equal", 0, 0),
        ("changed_space", 1, 0),
        ("changed_clock", 0, 1),
        ("wrong_boost", 0, -1),
    ],
)
def test_fixed_azimuth_and_clock_comparison(case, dm, dy):
    def trial(t):
        def mass(r):
            return 1 + dm * (r - U)

        def N(r):
            return sqrt(1 - r * r) * exp(t * (o.g(U) + dy * (r - U) - o.g(r) * mass(r)))

        def F(r):
            return 1 - r * r - 2 * t * mass(r) / r

        H, aim, _ = signals(N, F)
        shell = (
            quad(lambda r: r * r / sqrt(F(r)), U, V)[0]
            / SAVED["weights"]["shell_weight"]
        )
        return np.array([H, aim, shell])

    def diff(s):
        return (trial(s) - trial(-s)) / (2 * s)

    d = (4 * diff(2e-5) - diff(4e-5)) / 3
    stored = SAVED["controls"][case]
    np.testing.assert_allclose(
        d, [stored[i] for i in ("log_half_trip", "log_aim", "shell")], atol=3e-7, rtol=0
    )
    if dm or dy > 0:
        assert stored["deficit"] > 0
    elif dy < 0:
        assert stored["deficit"] < 0
    else:
        assert abs(stored["deficit"]) < 2e-12


def test_conformal_control_at_fixed_areal_radii():
    # Scale the entire metric in the original radius x, with areal radius r=e^(tψ)x.
    def trial(t, hidden):
        def warp(x):
            return exp(t * o.bump(x)[0]) if hidden else 1

        def areal(x):
            return warp(x) * x

        def slope(x):
            return warp(x) * (1 + t * x * o.bump(x)[1]) if hidden else 1

        def base(x):
            return 1 - x * x - 2 * t / x

        def coordinate(r):
            return brentq(lambda x: areal(x) - r, U, V, xtol=1e-15)

        def lapse(r):
            x = coordinate(r)
            return warp(x) * sqrt(base(x))

        def F(r):
            x = coordinate(r)
            return base(x) * (slope(x) / warp(x)) ** 2

        observations = signals(lapse, F)
        shell = quad(lambda r: r * r / sqrt(F(r)), U, V, epsabs=1e-13, epsrel=1e-13)[0]
        # Proper-time acceleration from the radial Christoffel term after release.
        step = 2e-5
        gradient = sum(
            c * log(lapse(MID + j * step))
            for j, c in [(-2, 1), (-1, -8), (1, 8), (2, -1)]
        ) / (12 * step)
        return np.array([*observations, shell, -F(MID) * gradient])

    h = 1e-5
    direct = []
    for t in (-h, h):
        bare, hidden = (trial(t, flag) for flag in (False, True))
        np.testing.assert_allclose(bare[:3], hidden[:3], rtol=0, atol=2e-11)
        direct.append([bare, hidden])
    rates = (np.array(direct[1]) - np.array(direct[0])) / (2 * h)
    np.testing.assert_allclose(
        rates[:, 3], SAVED["weights"]["shell_weight"], rtol=0, atol=2e-8
    )
    np.testing.assert_allclose(-(MID**2) * rates[:, 4], [1, -1], rtol=0, atol=2e-6)
    example = SAVED["hidden"]
    assert example["score"] == pytest.approx(SAVED["weights"]["multiplier"], abs=2e-12)
    assert example["mass_profile"][1] > 3
    assert example["mass_profile"][0] == example["mass_profile"][2] == 1


def test_two_distinct_blank_paths_still_leave_the_time_open():
    example = SAVED["two_aims"]
    cert = o.two_aims()
    for name, value in cert.items():
        assert value == pytest.approx(example[name], abs=1e-12)
    a, b, c, d = example["coefficients"]

    def profile(r, hidden):
        if not hidden:
            return 1, o.g(U)
        x = 4 * r - 1
        f = 1 - (1 - x) ** 6
        j = 1 - (1 + 5 * x) * (1 - x) ** 5
        return 1 + a + 0.1 * f + d * x**6, o.g(U) * (1 + a) + b * f + c * j

    def trial(t, hidden):
        def F(r):
            return 1 - r * r - 2 * t * profile(r, hidden)[0] / r

        def N(r):
            m, y = profile(r, hidden)
            return sqrt(1 - r * r) * exp(t * (y - o.g(r) * m))

        # Shoot the second direct path at the same surveyed station.
        def angle(N, F, p):
            def integrand(r):
                return p * N(r) / (r * r * sqrt(F(r) * (1 - (p * N(r) / r) ** 2)))

            return quad(integrand, U, V)[0]

        second = angle(lambda r: sqrt(1 - r * r), lambda r: 1 - r * r, sqrt(2 * o.K))
        p = brentq(lambda p: angle(N, F, p) - second, 0.08, 0.11, xtol=2e-15)
        volume = quad(lambda r: r * r / sqrt(F(r)), U, V)[0]
        return np.array([*signals(N, F), log(p * N(U) / U), log(p * N(V) / V), volume])

    eps = 1e-6
    pure, alt = [(trial(eps, h) - trial(-eps, h)) / (2 * eps) for h in (False, True)]
    np.testing.assert_allclose(pure[1:], alt[1:], atol=3e-8, rtol=0)
    assert pure[0] - alt[0] == pytest.approx(example["deficit"], abs=3e-8)
    for r, target in zip([U, V], example["releases"], strict=True):

        def n(x):
            m, y = profile(x, True)
            return y - o.g(x) * m

        grad = (n(r + eps) - n(r - eps)) / (2 * eps)
        h = 1 - r * r
        assert r * r * (h * grad + 2 * profile(r, True)[0] / h) == pytest.approx(
            target, abs=2e-8
        )


def test_resolution_including_narrow_clock_changes_near_outer():
    cert = o.stability()
    assert cert == SAVED["stability"]
    cal = o.certificate()
    # A steep positive derivative of y can make pointwise D arbitrarily
    # large. Its weighted integral must still meet the same bound.
    for exponent in (1, 5, 100, 2000):

        def increment(r, n=exponent):
            return ((r - U) / (V - U)) ** n

        trial = o.slopes(lambda r: 1, lambda r: o.g(U) + increment(r), cal)
        # For t=(r-u)/(v-u), w dr=6t(1-t)dt. Integrate r²h times
        # the derivative via the beta integral of each monomial.
        rpoly = np.polynomial.Polynomial([U, V - U])
        coeffs = (rpoly**2 - rpoly**4).coef
        mean = (
            6
            * exponent
            / (V - U)
            * sum(
                c / ((exponent + j + 1) * (exponent + j + 2))
                for j, c in enumerate(coeffs)
            )
        )
        ratio = mean / trial["deficit"]
        assert 0 < ratio < cert["absolute_error_per_deficit"]
    assert ratio > 6.9
