"""Counterfactual optical geometry. The tests use no measured v4 metric input."""

import json
from math import asin, atanh, pi, sinh, sqrt, tanh
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from . import gate_ratio
from .compact_current import WIDTHS, odd

U, W, V = 1 / 4, 3 / 8, 1 / 2


def integrate(f, a=U, b=V):
    return quad(f, a, b, epsabs=1e-12)[0]


def p(r):
    return 1 / (r**2 * (1 - r**2) ** 1.5)


def d(r):
    return 1 / (r**2 * (1 - 2 * r**2) ** 1.5)


def survey(t, ell, moving=True):
    # Vary the de Sitter curvature. Compute actual finite-deadline hits
    # using the hyperbolic chord, independent of any short-time expansion.
    k = sqrt(1 + t)
    a = sqrt((1 - W**2) / (1 - (k * W) ** 2))

    def label(radius):
        return tanh(atanh(W) + (atanh(k * radius) - atanh(k * W)) / (a * k))

    def radius(r):
        return tanh(atanh(k * W) + a * k * (atanh(r) - atanh(W))) / k

    def hit(r, y):
        p_yes = (1 - (k * y) ** 2) * (sinh(k * a * ell / 2) / (k * y)) ** 2
        assert 0 < p_yes < 1
        return p_yes / (ell**2 * (1 - r**2) / (4 * r**2))

    lo, hi = (label(U), label(V)) if moving else (U, V)
    assert 0.249 < lo < W < hi < 0.501

    def spatial(r):
        return (1 + hit(r, radius(r))) / (2 * r * sqrt(1 - r**2))

    def volume(r):
        y = radius(r)
        z = a * sqrt((1 - (k * y) ** 2) / (1 - r**2))
        return r**2 * (3 * z - 1 - hit(r, y)) / sqrt(1 - r**2)

    def inside(r):
        rho = r * (1 + r**2) / (1 - 2 * r**2) ** 2.5
        return rho * (3 * (1 - r**2) / (1 + r**2) - hit(r, radius(r)))

    def end(r):
        return (1 - r**2) * hit(r, r) / (2 * (1 - 2 * r**2) ** 1.5)

    return np.array(
        [
            integrate(spatial, lo, W),
            integrate(spatial, W, hi),
            integrate(volume, lo, hi),
            end(V) - end(U) + integrate(inside, lo, hi),
        ]
    )


def test_finite_chords_all_scores():
    # m = r³/2, D = −r³ by the radial metric and de Sitter release law.
    def spatial(r):
        return p(r) * r**3 / 2

    goal = np.array(
        [
            integrate(spatial, U, W),
            integrate(spatial, W, V),
            integrate(lambda r: spatial(r) * r**3),
            -integrate(lambda r: r**3 * d(r)),
        ]
    )
    dt = 1e-5

    def error(ell, moving=True):
        slope = (survey(dt, ell, moving) - survey(-dt, ell, moving)) / (2 * dt)
        return abs(slope - goal)

    assert np.max(error(0.005)) < 2e-6
    assert np.max(error(0.000125)) < 2e-9
    assert np.min(error(0.000125, False)) > 1e-4


def test_why_each_sign_matters():
    def mean(f):
        return integrate(lambda r: d(r) * f(r)) / integrate(d)

    # Orthogonal cubic. Both split spatial means and the shell volume pass.
    moments = np.array(
        [
            [
                integrate(lambda r: p(r) * r**i * (8 * (r - W)) ** j, a, b)
                for j in range(4)
            ]
            for a, b, i in ((U, W, 0), (W, V, 0), (U, V, 3))
        ]
    )
    coeff = np.linalg.svd(moments)[2][-1]
    assert np.max(abs(moments @ coeff)) < 1e-12
    offset = np.polynomial.Polynomial(coeff, domain=[U, V])
    derivative = offset.deriv()
    correction = mean(lambda r: offset(r) - 2 * r * derivative(r))
    assert abs(correction) > 0.39
    sign = -np.sign(correction)
    samples = np.linspace(U, V, 51)
    assert min(sign * derivative(samples)) < 0 < max(sign * derivative(samples))

    def excess(r):
        return sign * (offset(r) - 2 * r * derivative(r) - correction)

    assert abs(mean(excess)) < 1e-12
    assert (
        min(
            excess(samples)
            - sign * offset(samples)
            + 2 * samples * sign * derivative(samples)
        )
        > 0.39
    )
    # The other control fixes m and violates only the boost test.
    centre = mean(float)
    assert U < centre < V and abs(mean(lambda r: r - centre)) < 1e-13


def test_source_and_held_angle_delay():
    # Direct flight at fixed launch sine 1/3. Normalize time separately at W.
    def flight(t):
        def f(y):
            return 1 - y**2 - 2 * t / y

        def sine(y):
            return W * sqrt(f(y) / f(W)) / (3 * y)

        def ratio(y):
            return 1 / sqrt(1 - sine(y) ** 2)

        phi = integrate(lambda y: sine(y) * ratio(y) / (y * sqrt(f(y))), W, V)
        delay = 2 * sqrt(f(W)) * integrate(lambda y: (ratio(y) - 1) / f(y), W, V)
        return np.array([phi + asin(sine(V)) - asin(1 / 3), delay])

    dt = 1e-6
    held = (flight(dt) - flight(-dt)) / (2 * dt)
    np.testing.assert_allclose(held, [0.39763057, 0.03749087], atol=1e-8, rtol=0)

    def inverse(r):
        return 1 / (r * (1 - r**2))

    def gate(r):
        shift = integrate(lambda y: (2 * inverse(y) - inverse(W)) / (1 - y**2), W, r)
        return 2 * (inverse(W) - inverse(r) + shift / r)

    for r in np.linspace(U, V, 9):
        assert abs(gate(r) - gate_ratio.clock(r)) < 1e-12
    # Independently read finite sign probabilities and predict the held replies.
    folder = Path(__file__).parent
    signs = json.loads((folder / "signed_marks.json").read_text())["pulses"]
    published = json.loads((folder / "six_marks.json").read_text())["measured"]
    for row, result in zip(signs, published, strict=True):
        n = row["sweeps_per_unit"]
        clock = 1 / 8 + np.arange(row["first_stop"], row["last_stop"] + 1) / n
        votes = 2 * np.asarray(row["agreement"]) - 1
        scale = n * (clock @ votes) / (2 * row["empty"] ** 2)
        trial = result["conditional_exterior_times_eta"]
        expected = [*trial["interval_ratio"], trial["bend"], trial["proper_excess"]]
        np.testing.assert_allclose(
            scale * np.array([gate(U), gate(V), *held]), expected, rtol=0, atol=2e-7
        )

    for scale, b in enumerate(WIDTHS, 1):
        target = pi * integrate(lambda x: odd(x, b) ** 2, 0, b) / 4
        moments = np.array(
            [integrate(p), integrate(lambda r: r**3 * p(r)), integrate(d)]
        )
        np.testing.assert_allclose(
            target * moments / scale, [8.734630, 0.432829, 11.387066], atol=2e-6, rtol=0
        )
