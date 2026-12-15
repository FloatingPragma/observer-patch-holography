"""Conditional held ray from Middle to an array on Outer and back."""

import json
from math import asin, sqrt
from pathlib import Path

from scipy.integrate import quad

W, V, S = 3 / 8, 1 / 2, 1 / 3
Q = sqrt(1 - W**2)
B = W * S / Q
OUT = Path(__file__).with_suffix(".json")


def integrate(f):
    return quad(f, W, V, epsabs=1e-13, epsrel=1e-13)[0]


def forecast(profile):
    """Shell data as (N, R, radar length density) in any outward label y."""

    def u(y):
        n, r, _ = profile(y)
        return (B * n / r) ** 2

    def c(y):
        return sqrt(1 - u(y))

    length = integrate(lambda y: profile(y)[2])
    phi = integrate(lambda y: profile(y)[2] * u(y) / (B * c(y)))
    beta = asin(sqrt(u(V)))
    excess = 2 * Q * integrate(lambda y: profile(y)[2] * (1 / c(y) - 1))
    return dict(
        radar=length,
        landing=phi,
        incidence=beta,
        bend=phi + beta - asin(S),
        proper_excess=excess,
        chart_return=2 * length + excess / Q,
    )


def bump(y):
    return (4 * (y - W) * (V - y) / (V - W) ** 2) ** 3


def example(mu, bulge=0):
    def f(y):
        return 1 - y * y - 2 * mu / y

    def profile(y):
        n = Q * sqrt(f(y) / f(W))
        return n, y * (1 + bulge * mu * bump(y)), 1 / (n * sqrt(f(y)))

    return profile


def signals(y):
    """Example fixed-radar (early frequency, spacing) slopes per unit mass."""

    def g(t):
        return 1 / (t * (1 - t * t))

    j = quad(lambda t: (2 * g(t) - g(W)) / (1 - t * t), W, y)[0]
    return 2 * (1 - y * y) * j / y, g(W) - g(y) + y * j


def slopes(read=signals):
    """Forecast from the two fixed-radar profiles alone."""

    def term(y, angle):
        u = B**2 * (1 - y * y) / (y * y)
        e, b = read(y)
        gain = (2 - u) / (2 * B) if angle else Q
        return gain * u * (e + 2 * b) / ((1 - u) ** 1.5 * (1 - y * y))

    e, b = read(V)
    j = V * e / (2 * (1 - V * V))
    s = B * sqrt(1 - V**2) / V
    c = sqrt(1 - s * s)
    dbeta = s * (b - V * j) / c
    return dict(
        bend=integrate(lambda y: term(y, True)) + j * s * s / (B * c) + dbeta,
        proper_excess=integrate(lambda y: term(y, False)) + 2 * Q * j * (1 / c - 1),
    )


def report():
    return dict(
        scope="Supplied stationary profiles, Middle launch sine 1/3, conditional predictions only",
        mass_step=1e-4,
        blank=forecast(example(0)),
        trial=forecast(example(1e-4)),
        bulge=forecast(example(1e-4, 5)),
        per_unit_mass=slopes(),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
