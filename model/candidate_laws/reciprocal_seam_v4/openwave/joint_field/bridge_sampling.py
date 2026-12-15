"""Predict a circulating contact's address and signed force from bridge addresses."""

from fractions import Fraction
from hashlib import sha256
import json
from math import factorial, gamma, pi, sqrt
from pathlib import Path

import numpy as np
from numpy.polynomial import Polynomial as Poly
from numpy.polynomial.hermite_e import hermegauss

from ... import dynamics
from . import first

OUT = Path(__file__).with_suffix(".json")
BETA = first.J * first.CHI
NODES = (-6, -3, -2, -1, 0, 3)
EPS = 1e-8


def bridge(x):
    # The pendant side holds only 16 and 12. Its charge fixes the link.
    a, b = (16, 0) if x <= -2 else (0, 16)
    q12 = x + 3 if a == 16 else -x
    if q12 not in (-3, 0, 1):
        raise ValueError("no such charge at 12")
    tree = dynamics.Sector([(a, b)], {a: 5, b: 4}, [x])
    assert tree.fluxes == ((x,), (x + 3,))
    inputs = (tree.launch(), np.array([1, 1]) / sqrt(2), np.array([1, 1j]) / sqrt(2))
    return dict(
        x=x,
        edge=[a, b],
        charge12=q12,
        address=[float(abs(tree.evolve(1, v)[1]) ** 2) for v in inputs],
    )


def recover(rates):
    p, r, j = rates
    b = sqrt(p)
    star = 1j * complex(r - 0.5, 0.5 - j) / b
    return np.array([[star.conjugate(), 1j * b], [1j * b, star]])


def sample_basis(nodes):
    for x in nodes:
        p = Poly.fromroots([y for y in nodes if y != x])
        yield p / p(x)


def bounds(mu, var, gain, noise):
    # Majorants in z=|X-mu|. Derivative of each Lagrange majorant bounds
    # the absolute derivative of the corresponding signed basis function.
    n = len(NODES)
    product = Poly.fromroots([-abs(mu - x) for x in NODES])
    lagrange = sum(
        Poly.fromroots([-abs(mu - y) for y in NODES if y != x])
        / abs(np.prod([x - y for y in NODES if y != x]))
        for x in NODES
    )
    value = BETA**n / factorial(n) * product + 4 * noise * lagrange
    slope = value.deriv() + BETA ** (n + 1) / factorial(n + 1) * product

    def average(p):
        return sum(
            c * (2 * var) ** (k / 2) * gamma((k + 1) / 2) / sqrt(pi)
            for k, c in enumerate(p.coef)
        )

    return [
        average(value * (2 + value)),
        gain * first.J * average(BETA * value + (1 + value) * slope) / (2 * BETA),
    ]


def predict(readings, mu, var, gain):
    """First and second words in the input have the lower at a and b."""
    z, weights = hermegauss(7)
    x = mu + sqrt(var) * z
    v, dv = np.zeros((2, len(x), 2, 2), complex)
    for row, poly in zip(readings, sample_basis(NODES), strict=True):
        m = recover(row["address"])
        v += poly(x)[:, None, None] * m
        dv += poly.deriv()(x)[:, None, None] * m
    unit = weights / sqrt(2 * pi)
    output = {}
    for name in ("sharp", "strict"):
        state = np.array(first.ARMS[name]) / np.linalg.norm(first.ARMS[name])
        wave = v @ state
        tip = float(unit @ abs(wave[:, 1]) ** 2)
        deriv = np.sum((1j * wave.conj() * (dv @ state)).real, axis=1)
        dwell = 0.5 + unit @ deriv / (2 * BETA) - state[1] ** 2
        output[name] = [tip, float(-gain * first.J * dwell)]
    return output


def report():
    source = first.check_chart()
    data = Path(first.__file__).with_suffix(".json").read_bytes()
    rec = json.loads(data)
    assert rec["level1"]["manifest_sha256"] == source["manifest_sha256"]
    var, gain = rec["variance"], float(Fraction(rec["gain"]))
    readings = [bridge(x) for x in NODES]
    # Nonlinear exchange g(1+sin²πx) is invisible at every integer bridge x.
    lower = 0.5 + (1 - np.exp(-2 * pi**2 * var)) / 4
    lower -= (pi / 2) ** 2 * BETA**2 * (var + (first.J / 2) ** 2) / 3
    trials = [
        dict(
            mu=mu,
            predicted=predict(readings, mu, var, gain),
            interpolation=bounds(mu, var, gain, 0),
            with_noise=bounds(mu, var, gain, EPS),
        )
        for mu in (-1, 0, 1)
    ]
    return dict(
        scope="Bridge calibration. Conditional one-visit predictions, no registered joint evolution.",
        release=source["release"],
        seed=source["seed"],
        manifest_sha256=source["manifest_sha256"],
        calibration_sha256=sha256(data).hexdigest(),
        bridge=readings,
        continuous_variance=var,
        response_gain=gain,
        assumed_max_rate_error=EPS,
        columns=["11 lower", "0-3 parked-subtracted electric half-contrast"],
        trials=trials,
        nonlinear_sharp_lower_mu_zero=float(lower),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
