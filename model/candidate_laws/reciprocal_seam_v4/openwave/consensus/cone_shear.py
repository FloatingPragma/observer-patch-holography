"""An eight-direction light comparison for the signed scalar stress.

A forecast and geometry controls. No propagation data are supplied by this file.
"""

from functools import lru_cache
import json
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
import sympy as s

from . import shear_source

OUT = Path(__file__).with_suffix(".json")
M, X, Y, Z = COORDS = s.symbols("m x y z", real=True)
T, DX, DY, DZ = DERIV = s.symbols("dt dx dy dz")
R = s.Rational


def rays():
    a, b = R(3, 5), R(4, 5)
    for z, x, y in ((b, a, 0), (-b, a * a, a * b)):
        for _ in range(4):
            yield s.Matrix([1, x, y, z])
            x, y = -y, x


def design(k):
    _, x, y, z = k
    return [1, 2 * z, 2 * x, 2 * y, 2 * x * z, 2 * y * z, 2 * x * y, (y**2 - x**2) / 2]


@lru_cache
def inverse():
    return s.Matrix([design(k) for k in rays()]).inv()


def readouts(H):
    return s.Matrix([(k.T * H * k)[0] for k in rays()])


def symbol(de_sitter):
    # Columns after the two nuisance terms are H_mx,H_my,H_xz,H_yz,H_xy,H_yy-H_xx.
    rate = 1 / M if de_sitter else 0
    c_m = DZ * (rate - T / 2)
    c_z = (T**2 - DX**2 - DY**2) / 2 - rate * T
    return s.Matrix(
        [
            [
                0,
                0,
                -DY * c_m,
                DX * c_m,
                -DY * c_z,
                DX * c_z,
                DZ * (DX**2 - DY**2) / 2,
                DZ * DX * DY / 2,
            ]
        ]
    )


@lru_cache
def weights(de_sitter):
    """Entries map a derivative multi-index to the eight simultaneous weights."""
    out = {}
    for j, entry in enumerate(symbol(de_sitter) * inverse()):
        for d, factor in s.Poly(entry, *DERIV).terms():
            out.setdefault(d, [0] * 8)[j] = factor
    return out


def recover(signals, de_sitter=False):
    value = 0
    for d, w in weights(de_sitter).items():
        # In the curved chart m-dependent coefficients stay outside the derivatives.
        args = list(zip(COORDS, d, strict=True))
        value += sum(u * s.diff(v, *args) for u, v in zip(w, signals, strict=True) if u)
    return s.factor(value / (M**2 if de_sitter else 1))


def control(de_sitter):
    """Supplied unit-coupling examples, never fitted to a measured front."""
    h = s.zeros(4)
    f = -(M**4) / 4 if de_sitter else (X**2 + Y**2) / 8
    h[1, 3] = h[3, 1] = Y * f
    h[2, 3] = h[3, 2] = -X * f
    return h


def flat_error():
    # L1 norms on [-1,1] for the unit-integral (1-s²)^3 window, by derivative order.
    sizes = [1, R(35, 16), R(84, 5) / s.sqrt(5), R(273, 8)]
    return sum(
        sum(map(abs, w)) * s.prod(sizes[t] for t in d)
        for d, w in weights(False).items()
    )


def window(points, width):
    x = s.Symbol("u")
    profile = (1 - x**2) ** 3
    return [
        np.broadcast_to(s.lambdify(x, s.diff(profile, x, i))(points), points.shape)
        / width**i
        for i in range(4)
    ]


def ring(de_sitter, order=10, strength=1, gauge=0):
    """Integrate the four bearings on an annulus. Controls are axisymmetric.

    The three signed weights work without that symmetry of the readings.
    """
    p, w = leggauss(order)
    half = 1 / 64
    m = (0.5 + half * p)[:, None, None]
    r = (1 / 16 + half * p)[None, :, None]
    area = w[:, None, None] * w[None, :, None] * w[None, None, :] * r
    t, dt, dtt, _ = window(p[:, None, None], half)
    q, dr, drr, drrr = window(p[None, :, None], half)
    u, dz, *_ = window(p[None, None, :], half)
    rate = 1 / m if de_sitter else 0
    a = dr * dz * (dt / 2 + rate * t)
    b = -u * (
        (dtt / 2 + rate * dt - rate**2 * t) * dr - t * (drrr + drr / r - dr / r**2) / 2
    )
    c = -t * dz * (drr - dr / r) / 2
    norm = np.sum(area * t * q * u * (m**2 if de_sitter else 1))
    size = np.hypot(b, c)
    safe = np.where(size == 0, 1, size)
    axial = np.where(size == 0, 1, b / safe)
    radial = c / safe
    z = (half * p)[None, None, :]
    # H_(z,phi) for a unit response, plus a chart change xi_phi = m² z r³.
    hz = -r * strength * (-(m**4) / 4 if de_sitter else r**2 / 8) + gauge * m**2 * r**3
    hr = gauge * 2 * m**2 * z * r**2
    ht = gauge * 2 * m * z * r**3
    alpha, beta = 0.6, 0.8

    def arrival(i, j):
        # H(k,k), including an azimuth-even nuisance term.
        return 2 * j * beta * (
            ht + i * alpha * (axial * hz + radial * hr)
        ) + gauge * r**3 * (1 + i * alpha * axial)

    d = [(arrival(i, 1) - arrival(i, -1)) / (4 * beta) for i in (1, -1)]
    scores = a * (d[0] + d[1]) / 2 + size * (d[0] - d[1]) / (2 * alpha)
    bound = np.maximum(abs(a), size / alpha) / (2 * beta)
    return dict(
        reading=float(np.sum(area * scores) / norm),
        error_gain=float(np.sum(area * bound) / norm),
        plateau_margin=float(
            shear_source.H / shear_source.N - half - np.hypot(1 / 16 + half, half)
        ),
    )


def report():
    panel = shear_source.panel()
    area = (2 * shear_source.SIDE) ** 2
    data = dict(
        directions=[[str(x) for x in k[1:]] for k in rays()],
        rank=inverse().rank(),
        same_front=int(recover(readouts(s.zeros(4)))),
        source_per_area=panel["circulation"] / area,
        error_multiplier=float(flat_error()),
    )
    for name, curved in (("flat", False), ("de_sitter", True)):
        data[name] = dict(
            supplied_unit_control=int(recover(readouts(control(curved)), curved)),
            terms=len(weights(curved)),
            four_bearings=ring(curved, gauge=1),
            chart_only=ring(curved, gauge=1, strength=0)["reading"],
        )
    return data


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
