"""Retarded continuum check in regular triangular face pitches.

Time is measured in c2 comparisons. This file checks a continuum calculation,
without identifying comparison counts with physical elapsed time.
"""

import argparse
from cmath import sqrt as root
import json
from math import acos, ceil, cos, exp, pi, sin, sqrt
from pathlib import Path

from scipy.integrate import quad

HERE = Path(__file__).resolve().parent
AREA = sqrt(3) / 2
V = sqrt(3 / 2)
C = V / 3
KAPPA = 18
D = AREA / (4 * pi * KAPPA * V**3)
CASES = {
    "radial": (0.0, 1.0),
    "transverse": (1.0, 0.0),
    "parallel_oblique": (0.75, 0.25),
    "reflected_oblique": (-0.75, 0.25),
}


def window(x):
    """Smooth, compactly supported, exactly one across the arrival."""
    y = 2 - 4 * abs(x - 1)
    if y <= 0:
        return 0.0
    if y >= 1:
        return 1.0
    a = exp(-1 / y)
    return a / (a + exp(-1 / (1 - y)))


def raw(x, e, p, q):
    """Unitless transverse covariance from the continuum polar integral."""
    z = complex(e, x)
    h = root((z - 1j) * (z + 1j))
    return (p + q * z / h) / (h + z)


def angular(x, e, p, q):
    """Integrate over angular directions after doing the radial integral."""

    def f(a):
        return (p * sin(a) ** 2 + q * cos(a) ** 2) / complex(e, x - cos(a))

    points = [acos(x)] if abs(x) < 1 else []
    values = []
    for part in ("real", "imag"):
        val, error = quad(
            lambda a: getattr(f(a), part),
            0,
            pi,
            points=points,
            epsabs=2e-11,
            epsrel=2e-11,
            limit=120,
        )
        if error > 5e-9:
            raise ArithmeticError("Angular quadrature")
        values.append(val / pi)
    return complex(*values)


def corrected(x, e, p, q, kernel=raw):
    # Only the transverse part is Abel-damped. Subtract the actual
    # longitudinal phase, not an analytic continuation of that phase.
    return kernel(x, e, p, q) - 1j * x * (q - p)


def integral(e, p, q, kernel=raw):
    """Finite Abel regulator with the compact test function."""

    def f(x):
        z = corrected(x, e, p, q, kernel)
        return window(x) * (z * z).imag

    # Resolve both sides of the pole, even at the smallest regulator.
    points = {0.75, 1.0, 1.25}
    step = e
    while step < 0.5:
        points.update((1 - step, 1 + step))
        step *= 4
    val, error = quad(
        f, 0.5, 1.5, points=sorted(points), epsabs=2e-10, epsrel=2e-10, limit=160
    )
    if error > 2e-8:
        raise ArithmeticError("Time quadrature")
    return val


def bound(e, p, q):
    """Analytic Abel error for this window, before numerical integration."""
    if not (0 < e <= 1 / 8):
        raise ValueError("Use 0 < e <= 1/8")
    a = abs(p - q)
    return e * (4.5 * q * q + 6 * a * a + 6 * a * abs(q))


def response():
    result = {}
    for key, (p, q) in CASES.items():
        limit = -pi * q * q / 2
        rows = []
        for power in [4, 8, 12, 16, 20]:
            e = 2.0**-power
            v = integral(e, p, q)
            err = bound(e, p, q)
            if abs(v - limit) > err + 1e-9:
                raise ArithmeticError(key)
            if power == 4 and abs(v - integral(e, p, q, angular)) > 1e-9:
                raise ArithmeticError("Independent angular integration")
            rows.append([power, round(v, 10), ceil(1.0e10 * err) * 1.0e-10])
        result[key] = dict(P=p, Q=q, limit=round(limit, 10), values=rows)
    return dict(
        speed=C,
        coefficient=D,
        negative_isotropic_integral_at_unit_range=pi * D * D / (8 * C),
        columns=["negative log2 of regulator", "integral", "Abel error bound"],
        rows=result,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    data = response()
    if parser.parse_args().verify:
        if data != json.loads((HERE / "readings.json").read_text()):
            raise RuntimeError("Continuum readings changed")
        print(
            "Checked angular and time quadrature, both sides of the front and Abel bounds."
        )
    else:
        print(json.dumps(data, indent=2))
