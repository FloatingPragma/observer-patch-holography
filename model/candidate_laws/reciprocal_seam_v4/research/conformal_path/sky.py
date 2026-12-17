"""Two frames read the same angular current channels, with a held tensor comparison."""

import json
from itertools import combinations

import numpy as np

PAIRS = list(combinations(range(4), 2))


def channels(order):
    u, w = np.polynomial.legendre.leggauss(order)
    z = np.repeat(u, 2 * order)
    phi = np.tile(np.arange(2 * order) * (np.pi / order), order)
    r = np.sqrt(1 - z * z)
    n = np.column_stack((r * np.cos(phi), r * np.sin(phi), z))
    return np.repeat(w, 2 * order) * (np.pi / order), np.column_stack(
        (np.ones(len(z)), n)
    )


def from_delays(delays):
    """First four bearings are the vertices of a regular tetrahedron."""
    signs = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]])
    return np.r_[-np.mean(delays), np.sqrt(3) * (np.asarray(delays) @ signs) / 4]


def strength(directions, separation):
    # Complex separation is real spacetime separation minus i times a future timelike
    # smoothing vector. Use contravariant F, ordered 01,02,03,12,13,23.
    metric = np.array([-1, 1, 1, 1])
    z = -1j * (directions @ (metric * separation))
    assert np.all(z.real > 0)
    a = np.eye(4)[:, 1:]
    biv = np.stack(
        [
            directions[:, i, None] * a[j] - directions[:, j, None] * a[i]
            for i, j in PAIRS
        ],
        axis=1,
    )
    n = directions[:, 1:]
    projector = np.eye(3) - n[:, :, None] * n[:, None, :]
    angular = (biv @ projector) @ biv.transpose(0, 2, 1)
    return angular * (6 / (16 * np.pi**3 * z**4))[:, None, None]


def read(order):
    w, rays = channels(order)
    x = np.array([-1j, 0.0, 0.0, 0.6])
    eta = np.arctanh(0.6)
    boost = np.eye(4)
    boost[0, 0] = boost[1, 1] = np.cosh(eta)
    boost[0, 1] = boost[1, 0] = -np.sinh(eta)
    ext = np.array(
        [
            [boost[i, k] * boost[j, m] - boost[i, m] * boost[j, k] for k, m in PAIRS]
            for i, j in PAIRS
        ]
    )

    def total(weight, values):
        return np.einsum("i,ijk->jk", weight, values)

    ca = total(w, strength(rays, x))
    moved = rays @ boost.T
    d = moved[:, 0]
    new = moved / d[:, None]
    values = strength(new, boost @ x)
    cb = total(w / d**2, values)
    predicted = ext @ ca @ ext.T
    ctrl = total(w, values)
    # Drop all channels in a polar cap. Its missing oscillator is independent.
    mask = rays[:, 3] < 0.5
    cap = total(w * mask, strength(rays, np.array([-1j, 0.0, 0.0, 0.0])))
    return {
        "order": order,
        "rays": len(w),
        "transverse": ca[0, 0].real,
        "longitudinal": ca[2, 2].real,
        "residual": float(np.max(abs(predicted - cb))),
        "omit_weight": float(np.max(abs(ctrl - predicted))),
        "retained_fraction": float(cap[2, 2].real * np.pi**2),
    }


if __name__ == "__main__":
    print(json.dumps([read(k) for k in (3, 6, 12, 24, 48)], indent=2))
