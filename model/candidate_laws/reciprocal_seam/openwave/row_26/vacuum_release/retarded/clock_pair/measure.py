"""Opening work, local phase and the current across a single colour bridge."""

import argparse
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.release.mesh import (
    C,
    K,
    U,
    V,
    grids,
    potential,
    propagate,
    window,
)

HERE = Path(__file__).resolve().parent
COEFF = 4**4 * np.pi * K**2 / (8 * C)
RADII = np.array([32, 40, 48, 56, 63])
POSITIONS = (RADII[:, None] + [0, 1]).reshape(-1, 1) * U[1]


def opening(i, side):
    c = V[(i + side) % 6]
    nodes = np.array([V[i - 1], V[i], c, 3 * U[i] - c])
    # Independent order-even and order-odd charge columns, plus is lower first.
    return nodes, np.array([[-1, -1, 1, 1], [-2, 2, 0, 0]])


def prices(E):
    # Work per field comparison. Axes station, direction, side, direction, side,
    # source sign power, receiver sign power.
    def cross(r, i, s, j, t):
        a, p = opening(i, s)
        b, q = opening(j, t)
        m = np.array([[potential(E, x, y + 3 * r) for y in b] for x in a])
        return p @ m @ q.T / 54

    return np.array(
        [
            [
                [
                    [[cross(r, i, s, j, t) for t in (1, -2)] for j in range(6)]
                    for s in (1, -2)
                ]
                for i in range(6)
            ]
            for r in POSITIONS
        ]
    )


def slope(D, Y, u, v, T, product=16):
    """Change of the receiver sign contrast per pair of gaps, per unit rate."""
    lag = np.arange(T + 1).reshape((-1,) + (1,) * u.ndim)
    s = T - lag
    a, b = 2 * s * u, 2 * T * v
    x, y = product * D[: T + 1], product * Y[: T + 1]
    kernel = np.sin(y) * (
        np.sinh(x) * np.cos(a) * np.cos(b) + np.cosh(x) * np.sin(a) * np.sin(b)
    )
    return -2 * (window(s * C / 64) * kernel).sum(axis=0)


def current(D, Y, X, T, F):
    # For current on the connecting edge, the other active colour must be
    # on that edge. The unpulsed pair therefore has a fixed order.
    P = X[:, :, :, 0, 0]
    plus = P[::2, :, :, 1, 0] + P[::2, :, :, 1, 1]
    minus = P[1::2, :, :, 1, 0] - P[1::2, :, :, 1, 1]
    arms = []
    for i, other in enumerate((minus, plus)):
        u = P[i::2, :, :, 1, 0] + other
        v = P[i::2, :, :, 0, 1]
        d = D[:, i::2, :, 0, None]
        y = Y[:, i::2, :, 0, None]
        shift = slope(d, y, u, v, T).mean(axis=(1, 2))
        # Also form the four complex crossed matrix elements independently.
        s = T - np.arange(T + 1)[:, None, None, None]
        read = 0
        for sigma in (-1, 1):
            for tau in (-1, 1):
                read += (
                    np.exp(
                        -16 * sigma * tau * (d[: T + 1] - 1j * y[: T + 1])
                        - 2j * (sigma * s * u + tau * T * v)
                    )
                    / 4
                )
        raw = (2 * window(s * C / 64) * read.imag).sum(axis=0).mean(axis=(1, 2))
        np.testing.assert_allclose(shift, raw, atol=1e-15, rtol=1e-9)
        arms.append(shift * F**2)
    return np.array(arms)


def run(T, F, D, Y, X):
    d = D[:, :, :, None, :, None]
    y = Y[:, :, :, None, :, None]
    u, v = X[..., 1, 0], X[..., 0, 1]

    def average(a, b):
        return slope(d, y, a, b, T).mean(axis=(1, 2, 3, 4))

    response = slope(d, y, u, v, T)
    axes = (1, 2, 3, 4)
    forward = response.mean(axis=axes)
    # Each station renews its own order and field cohort. First calculate
    # changes of unwrapped phase at that station, then average the readings.
    x0 = F * np.cos(2 * T * v) * np.cos(2 * T * X[..., 1, 1])
    b = 1 / 32
    z = np.cos(b) + 1j * x0 * np.sin(b)
    phase = (256 * F**2 * response * (1j * np.sin(b) / z).imag).mean(axis=axes)
    visibility = (abs(z) ** 256).min(axis=axes)
    blank = (256 * np.angle(z)).mean(axis=axes)
    reverse = average(v, u)
    quiet = slope(d, y, u, v, T, 0)
    assert np.max(abs(quiet)) == 0
    near, far = current(D, Y, X, T, F)
    rows = []
    for k, r in enumerate(RADII):
        j = 2 * k
        impulse = near[k] - far[k]
        aim = -(F**2) * COEFF / (2 * r * (r + 1))
        rows.append(
            dict(
                R=int(r),
                phase_change=phase[j : j + 2].tolist(),
                phase_blank=blank[j : j + 2].tolist(),
                visibility_min=visibility[j : j + 2].tolist(),
                gap_AB=forward[j : j + 2].tolist(),
                gap_BA=reverse[j : j + 2].tolist(),
                work_ratio=(forward[j + 1] - forward[j]) * r * (r + 1) / COEFF,
                near=near[k],
                far=far[k],
                kick=impulse,
                reversed=-impulse,
                bridge_difference=impulse / 4,
                velocity=impulse / 8,
                prediction=aim,
                kick_ratio=impulse / aim,
            )
        )
    return dict(wait=T, rows=rows)


def data():
    E, _, G2, G = grids(1024)
    X = prices(E)
    out = []
    for grid in (G2, G):
        F, _, (D, Y) = propagate(grid, POSITIONS, 392, single=True)
        assert not np.any(Y[:17])
        out.append(dict(gap=F, runs=[run(t, F, D, Y, X) for t in (334, 392)]))
    return dict(g=COEFF, period=1024, coarse=out[0], fine=out[1])


def check(a, b):
    if isinstance(a, dict):
        assert a.keys() == b.keys()
        for k in a:
            check(a[k], b[k])
    elif isinstance(a, list):
        for x, y in zip(a, b, strict=True):
            check(x, y)
    else:
        np.testing.assert_allclose(a, b, atol=2e-13, rtol=2e-6)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    result = data()
    if parser.parse_args().verify:
        check(result, json.loads((HERE / "readings.json").read_text()))
        print(
            "Verified both work directions and the adjacent current at two waits and two periods."
        )
    else:
        print(json.dumps(result, indent=2))
