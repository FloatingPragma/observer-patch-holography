"""Check the geometry, finite windows and two false positives for a bare bearing test."""

from fractions import Fraction
from itertools import product
import json
from math import asin, exp, sqrt

from scipy.integrate import quad
import sympy as sp

from . import exterior as m


def test_radial_equations():
    """Direct contraction of the static metric in units R=1."""
    t, x, th, ph = z = sp.symbols("t x th ph")
    A, f = sp.Function("A")(x), sp.Function("f")(x)
    g = [-(A**2), 1 / f, x**2, x**2 * sp.sin(th) ** 2]
    indices = range(4)

    def gamma(i, j, k):
        return (
            int(i == k) * g[i].diff(z[j])
            + int(i == j) * g[i].diff(z[k])
            - int(j == k) * g[j].diff(z[i])
        ) / (2 * g[i])

    G = {(i, j, k): gamma(i, j, k) for i, j, k in product(indices, repeat=3)}

    def ric(i, j):
        return sp.simplify(
            sum(
                G[k, i, j].diff(z[k])
                - G[k, i, k].diff(z[j])
                + sum(
                    G[k, k, n] * G[n, i, j] - G[k, j, n] * G[n, i, k] for n in indices
                )
                for k in indices
            )
        )

    r = [ric(i, i) / g[i] for i in indices]
    assert ric(0, 1) == 0
    u, v = sum(r) / 2 - r[0], r[1] - sum(r) / 2
    assert sp.simplify(u * x**2 - (x * (1 - f)).diff(x)) == 0
    assert sp.simplify(v * x**2 - (f - 1 + 2 * x * f * A.diff(x) / A)) == 0
    assert (
        sp.simplify(G[1, 0, 0] / (A**2 * sp.sqrt(f)) - sp.sqrt(f) * A.diff(x) / A) == 0
    )


def sky(f, ratio):
    """Azimuth from null energy and angular momentum, before combining bearings."""

    def azimuth(x):
        impact = ratio(x) / 2
        return impact / (x**2 * sqrt(f(x) * (1 - impact**2 / x**2)))

    phi = quad(azimuth, 1, 2)[0]
    return ratio(2), ratio(2) / 4, phi + asin(ratio(2) / 4) - asin(0.5)


def test_finite_windows():
    assert m.run() == json.loads(m.OUT.read_bytes())
    bounds = m.run()["intervals"]
    for lo, hi in bounds.values():
        assert 0 < lo < hi
    for h, u, w in product((0.009999, 0.010001), (-1e-6, 1e-6), (-1e-6, 1e-6)):

        def f(x):
            return 1 - h / x - u * (x**3 - 1) / (3 * x)

        def ratio(x):
            return sqrt(f(x) / f(1)) * exp(
                quad(lambda t: 9 * (w - u) * t / (32 * f(t)), 1, x)[0]
            )

        for name, value in zip(
            ("outer_ticks_per_inner", "outer_bearing_sine", "bend_radians"),
            sky(f, ratio),
            strict=True,
        ):
            lo, hi = bounds[name]
            assert lo < value * m.UNIT < hi
        for key, control in (
            ("control_flat_space_same_clocks_radians", sky(lambda _: 1, ratio)),
            ("control_same_space_flat_clocks_radians", sky(f, lambda _: 1)),
        ):
            lo, hi = bounds[key]
            assert lo < control[2] * m.UNIT < hi
        for x in (1, 1.5, 2):
            v = (9 * w - 25 * u) / 16
            value = x * (1 - f(x) + x * x * v) / sqrt(f(x))
            lo, hi = bounds["twice_inward_acceleration_times_R_x_squared"]
            assert lo < value * m.UNIT < hi


def test_independent_survey_and_clock_controls():
    def f(x):
        return 1 - 0.01 / x

    def clock(x):
        return sqrt(f(x) / f(1))

    def one(x):
        return 1

    rate, sine, bend = sky(f, clock)
    assert abs((rate**2 - 1) / (rate**2 - 0.5) - 0.01) < 1e-14
    assert 0.002061 < bend < 0.002062
    a, b, c = sky(one, clock)
    assert (a, b) == (rate, sine) and 0.001031 < c < 0.001032
    assert 0.001028 < sky(f, one)[2] < 0.001029
    assert abs(sky(one, one)[2]) < 1e-14
    windows = m.window(Fraction(1, 100), Fraction(1, 10**6), Fraction(1, 10**6))
    for key, (_, hi) in windows.items():
        if key.startswith("control"):
            assert windows["bend_radians"][0] - hi > 2 * Fraction(4, 10_000)


def test_calibrated_mass_crossover():
    # Use rest and gamma=2 radial bounds at the endpoints. Independently
    # extremize interior and shell error integrals to cover all allowed profiles.
    h, e = Fraction(1, 100), Fraction(1, 10**6)
    delta = 2 * e / 3
    rho = delta + e / 3
    assert rho == e and 3 * h**2 / 10 == 30 * rho
    assert m.run()["inputs_per_million"] == dict(
        h=h * 10**6, rho=rho * 10**6, e=e * 10**6
    )
    for u, p in product((-e, e), repeat=2):
        v = (p - 4 * u) / 3
        assert (11 * u + 16 * p) / 27 == (25 * u + 16 * v) / 9
        assert abs(v) <= 5 * e / 3
    denominator = h - delta - 16 * e
    bound = 4 * (52 * e / 3) / denominator
    assert denominator > 0 and bound < Fraction(7, 1000)
    for a, b, c, d, t in product((-1, 1), repeat=5):
        inner = h + a * delta + b * e / 3
        outer = inner + c * 7 * e / 3
        # Scaled 2 R x² j at x=1 and 2.
        j1 = inner + d * 5 * e / 3
        j2 = outer + 8 * t * 5 * e / 3
        assert abs(j1 - h) <= delta + 2 * e
        assert abs(j2 - h) <= delta + 16 * e
        assert abs(4 * j1 / j2 - 4) <= bound
