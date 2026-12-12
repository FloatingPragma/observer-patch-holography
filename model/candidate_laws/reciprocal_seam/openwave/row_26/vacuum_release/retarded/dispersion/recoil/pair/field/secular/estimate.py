"""Applied and continuous openings, filtered lines and a two-sided pilot comparison."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.fft import rfft
from scipy.special import roots_legendre

from .. import aliases, flight

HERE = Path(__file__).resolve().parent
C = flight.mesh.C
J = C**2 * flight.mesh.K
WIDTH = 7200
STOP = 36 * WIDTH


def quadrature(edges, order):
    x, w = roots_legendre(order)
    points = []
    weights = []
    for a, b in zip(edges, edges[1:]):
        points.append(a + (b - a) * (1 + x) / 2)
        weights.append((b - a) * w / 2)
    return np.concatenate(points), np.concatenate(weights)


def lines(order):
    # The same edge spectrum at a fraction of a record and at positive Laplace time.
    theta, w = (np.concatenate(v) for v in zip(*aliases.quadrature(4 * order)))
    u, h = quadrature([0, 1], order)
    real_time = np.expm1(-1j * u[:, None] * theta) @ w
    s, a = quadrature([0, 0.5, 2, 8, 40, 200, 1000, 9000], order)
    laplace = np.expm1(-s[:, None] * theta) @ w
    response = {}
    for q, gap in aliases.DELTA.items():
        correlation = np.exp(-1j * gap * u + q**2 * real_time)
        chi = a @ (s**2 * np.exp(-gap * s + q**2 * laplace))
        response[q] = dict(
            spread=2 * (h * (1 - u)) @ correlation.real,
            susceptibility=chi,
            undressed=2 / gap**3,
        )
    return response


def filtered(size):
    # Each bin midpoint carries the sampled angle density. The FFT computes
    # the exact finite response for this approximation to the continuous spectrum.
    n = np.arange(1, STOP + 1)
    h = np.pi / (3 * size)
    theta = (np.arange(size) + 0.5) * h
    moments = rfft(aliases.density(theta) * h, 6 * size)
    d = moments[n] * np.exp(-0.5j * n * h) - moments[0]
    w = n**2 * np.exp(-n / WIDTH)
    return {
        q: w @ np.exp(q**2 * d - 1j * n * gap).imag for q, gap in aliases.DELTA.items()
    }


def kernels(radius, s, order):
    """Infinite triangular plane, stations separated by R in the second direction."""
    edges = flight.star()
    p = np.array([v[0] for v in edges])
    directions = np.array([flight.mesh.U[v[1]] for v in edges])
    limit = np.pi * radius
    t, w = quadrature(
        [v for v in (0, 0.08, 0.5, 2, 7, 18, 48, 96) if v < limit] + [limit], order
    )
    u = t / radius
    a = 4 + 4 * np.sin(u / 2) ** 2 + 9 * s
    b = 4 * np.cos(u / 2)
    sign = 1 if s >= 0 else -1
    aminus = (
        8 * np.sin(u / 4) ** 2 + 4 * np.sin(u / 2) ** 2 + 9 * s if s >= 0 else -a - b
    )
    z = np.arccosh(1 + aminus / b)
    factor = 1j * u / 2 - z + (1j * np.pi if sign < 0 else 0)
    vector = np.column_stack((1j * u, factor))
    left = np.exp(-vector @ p.T) * (-np.expm1(-vector @ directions.T))
    right = np.exp(vector @ p.T) * (-np.expm1(vector @ directions.T))
    k = (
        sign
        * w
        * np.exp(factor * radius)
        / (np.pi * radius * 54 * np.sqrt(aminus * (abs(a) + b)))
    )
    return (left.T @ (right * k[:, None])).real


def signal(radius, strength, order):
    t, w = quadrature([0, 0.1, 0.5, 2, 6, 14, 32, 60], order)
    weights = np.outer(strength, strength)
    parts = []
    for edge in (False, True):
        scale = 1 if edge else C / radius
        z = t * scale / 2
        s = -4 * np.cosh(z) ** 2 if edge else 4 * np.sinh(z) ** 2
        measures = np.array(
            [(weights * kernels(radius, r, order) ** 2).sum() for r in s]
        )
        parts.append(w @ measures * scale / (32 * np.pi))
    return parts[0] - parts[1], parts[1]


def amplitude(chi):
    polar = 3 * chi[1] + 24 * chi[4]
    return 171 * np.pi / 128 * (J * polar) ** 2 / (32 * C)


def weights(chi):
    return np.array([q**2 * chi[abs(q)] for _, _, q, _ in flight.star()])


def replay():
    fine = lines(128)
    control = lines(64)
    raw = filtered(2**19)
    low = filtered(2**18)
    chi = {q: row["susceptibility"] for q, row in fine.items()}
    out = dict(
        lines={
            str(q): dict(
                **row,
                discrete=raw[q],
                half_grid=low[q],
                half_quadrature=control[q]["susceptibility"],
            )
            for q, row in fine.items()
        },
        continuous=amplitude(chi),
        filtered=amplitude(raw),
        samples={},
    )
    for r in (8, 16, 32, 64, 128):
        v, upper = signal(r, weights(raw), 18)
        adjacent, _ = signal(r + 1, weights(raw), 18)
        reduced, _ = signal(r, weights(raw), 12)
        out["samples"][str(r)] = dict(
            pilot=v,
            upper=upper,
            check=reduced,
            ratio=v * r**5 / amplitude(raw),
            step_ratio=(v - adjacent) / ((r**-5 - (r + 1) ** -5) * amplitude(raw)),
        )
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    data = replay()
    if p.parse_args().verify:
        aliases.compare(data, json.loads((HERE / "readings.json").read_text()))
        print("Verified continuous response, recorded filter and two pilot contours.")
    else:
        print(json.dumps(data, indent=2, allow_nan=False))
