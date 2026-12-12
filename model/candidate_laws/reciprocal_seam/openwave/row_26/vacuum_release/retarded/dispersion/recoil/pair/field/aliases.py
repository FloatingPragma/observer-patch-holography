"""Exit probabilities at the c5 stars. Angles in radians per paired appointment."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.special import ellipkm1, roots_legendre

HERE = Path(__file__).resolve().parent
TOP = np.pi / 3
SADDLE = 2 * np.arcsin(np.sqrt(8) / 6)
DELTA = {1: 1 / 162, 4: 2 / 81}


def density(theta):
    """One unit electric write, exact triangular density of mode angles."""
    lam = 36 * np.sin(theta / 2) ** 2
    x = np.sqrt(np.maximum(0, 9 - lam))
    b = (x - 1) ** 2 / 4
    high = (x + 1) ** 2 / 4
    lo, hi = np.minimum(1, high), np.maximum(1, high)
    norm = lo * (hi - b)
    return ellipkm1(b * (hi - lo) / norm) / (36 * np.pi**2 * np.sqrt(norm))


def quadrature(order):
    x, w = roots_legendre(order)
    t = (1 + x) / 2
    for width in (-SADDLE, TOP - SADDLE):
        theta = SADDLE + width * t**2
        yield theta, w * t * abs(width) * density(theta)


def moments(order, count):
    modes = np.arange(count)
    d = np.zeros(count, dtype=complex)
    for t, w in quadrature(order):
        for k in range(0, count, 128):
            lag = modes[k : k + 128]
            d[lag] += np.exp(-1j * lag[:, None] * t) @ w
    return d


def coef(d, q, cadence):
    """Coefficient of g^2, for one specified departure, all photon counts."""
    j = np.arange(0, len(d), cadence)
    kernel = np.exp(q * q * (d[j] - d[0]) - 1j * DELTA[q] * j)
    return float((len(j) + 2 * (len(j) - np.arange(1, len(j))) @ kernel[1:].real) / 4)


def rate(d, q, cadence=1):
    """Compute each wrapped density by summing all retained Fourier moments."""
    first = 6 // cadence
    assert cadence in (1, 2)
    idx = np.arange(0, len(d), cadence)
    phi = np.exp(-1j * DELTA[q] * idx)
    mass = float(d[0].real) * q**2
    row = {}
    for j in range(first, 16):
        terms = ((d[idx] * q**2) ** j * phi).real
        total = math.fsum([terms[0], *list(2 * terms[1:])])
        row[j] = math.exp(-mass) * total / (4 * math.factorial(j))
    return row


def proven_minimum(q):
    m = np.pi * np.sqrt(2) / (216 * np.sqrt(3))
    return (
        np.pi
        / 2
        * math.exp(-(q**2) * m)
        * (q**2 / (72 * np.pi)) ** 6
        * DELTA[q] ** 5
        / (math.factorial(6) * math.factorial(5))
    )


def data():
    fine = moments(1536, 2048)
    coarse = moments(768, 1024)
    out = dict(unit_cost=fine[0].real, lines={})
    for q in DELTA:
        info = dict(
            gap=DELTA[q],
            rigorous_lower=float(proven_minimum(q)),
            finite={str(n): coef(fine[:n], q, 1) for n in (1, 2, 12, 65, 300)},
        )
        for m in (1, 2):
            entries = rate(fine, q, m)
            info[f"cadence_{m}"] = dict(
                estimate=sum(entries.values()),
                coarse=sum(rate(coarse, q, m).values()),
                terms={str(i): v for i, v in entries.items() if i <= 10},
            )
        out["lines"][str(q)] = info
    return out


def compare(x, y):
    if isinstance(x, dict):
        assert set(x) == set(y)
        for key in x:
            compare(x[key], y[key])
    else:
        assert math.isclose(x, y, rel_tol=3e-3)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    results = data()
    if p.parse_args().verify:
        compare(results, json.loads((HERE / "aliases.json").read_text()))
        print("Verified one- and two-step star exit coefficients and wrapped rates.")
    else:
        print(json.dumps(results, indent=2, allow_nan=False))
