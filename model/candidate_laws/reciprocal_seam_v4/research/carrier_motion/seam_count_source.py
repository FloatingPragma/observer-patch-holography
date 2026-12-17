"""Simulated clocked counts on the signed regular-patch field.

Integrate four spatial derivative amplitudes in a half-space. The detector
does not use a centre, velocity or analytical formula for a count contrast.
"""

import json
from functools import lru_cache
from math import pi, sqrt

import numpy as np
from scipy.special import roots_legendre

from .registration import HERE, digest

SHOTS = 2**40
SEED = 20261216373
MARKS = {"L": [0, 128], "R": [64, 192]}
SHIFT = {"L": 0, "R": 3}
DIRECTIONS = [(1, 2, -2), (-2, -1, 2), (2, -2, -1)]
ORD = 16


def inputs():
    out = [[1, 0, 0, k / sqrt(2)] for k in [1, -1, 1j, -1j]]
    out += [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0]]
    # Same centre and motion, different detection efficiency.
    out += [[1, 0.25, 0, 0], [1, 2, 0, 0]]
    for j in range(12):
        z = np.array(
            [
                complex((3 * j + 2 * k) % 7 - 3, (k * j + j + 2 * k) % 5 - 2)
                for k in range(3)
            ]
        )
        out.append([1, *list(z / (3 + j % 4))])
    a = np.array(out, dtype=complex)
    np.random.default_rng(SEED - 3).shuffle(a)
    return a / np.sqrt((abs(a) ** 2).sum(axis=1))[:, None]


@lru_cache(None)
def effects(time, axis, n=320):
    """Direct quadrature of the half-space effects in a four-mode bank."""
    w = 1 + 1j * time
    x = np.array(axis, dtype=float)
    x /= np.linalg.norm(x)
    u = np.eye(3)[np.argmin(abs(x))]
    y = np.cross(x, u)
    y /= np.linalg.norm(y)
    z = np.cross(x, y)
    a, b = roots_legendre(n)
    r = (1 + a) / (1 - a)
    dv = b * (2 / (1 - a) ** 2) * r**2
    v, h = roots_legendre(4)
    az = 2 * pi * np.arange(8) / 8
    results = []
    for side in [1, -1]:
        c = side * (1 + v) / 2
        rays = c[:, None, None] * x + np.sqrt(1 - c * c)[:, None, None] * (
            np.cos(az)[None, :, None] * y + np.sin(az)[None, :, None] * z
        )
        points = r[:, None, None, None] * rays[None, :, :, :]
        pts = points.reshape(-1, 3)
        weights = (
            dv[:, None, None] * h[None, :, None] * (pi / 8) * np.ones((1, 1, 8))
        ).reshape(-1)
        s = (pts * pts).sum(axis=1) + w * w
        du = np.empty((len(pts), 4, 4), complex)
        du[:, 0, 0] = -4j * w / s**2
        du[:, 0, 1:] = 16 * sqrt(2) * w * pts / s[:, None] ** 3
        du[:, 1:, 0] = -4 * pts / s[:, None] ** 2
        du[:, 1:, 1:] = (
            4j
            * sqrt(2)
            * (
                np.eye(3) / s[:, None, None] ** 2
                - 4 * pts[:, :, None] * pts[:, None, :] / s[:, None, None] ** 3
            )
        )
        results.append(
            np.einsum("n,nij,nik->jk", weights, du.conj(), du) / (8 * pi * pi)
        )
    total = sum(results)
    assert np.max(abs(total - np.diag([0.5, 1, 1, 1]))) < 1e-10
    effects = np.array([*results, np.eye(4) - total])
    assert np.min(np.linalg.eigvalsh(effects)) > -1e-10
    return effects


def sectors(effects, vectors):
    # Total number phase on each labelled group. A coherent mean in each
    # output mode gives the vacuum-calibrated phase characteristic below.
    means = np.einsum("sj,kji,si->sk", vectors.conj(), effects, vectors).real
    assert np.min(means) > -1e-10
    z = np.exp(2j * pi * np.arange(ORD) / ORD)
    bins = np.fft.fft(np.exp(means[:, :, None] * (z - 1)), axis=-1).real / ORD
    no = bins[:, :, 0].prod(axis=1, keepdims=True)
    one = no * bins[:, :, 1] / bins[:, :, 0]
    p = np.column_stack((no, one, 1 - no[:, 0] - one.sum(axis=1)))
    assert p.min() > -1e-10
    return np.maximum(p, 0)


def design(home):
    flip = np.array([[-1, 1, 1] if home == "R" else [1, 1, 1]])
    for role, times, directions in (
        ("training", MARKS[home], np.eye(3, dtype=int)),
        ("reserve", [384, 640], np.array(DIRECTIONS)),
    ):
        for t in times:
            for ray in directions:
                world = tuple(int(x) for x in (ray * flip)[0])
                yield role, t, ray.tolist(), world


def make():
    a = inputs()
    rng = np.random.default_rng(SEED)
    reports = {}
    for home in ["L", "R"]:
        out = []
        for role, t, ray, world in design(home):
            means = sectors(effects(t / 128, world), a)
            counts = [rng.multinomial(SHOTS, row).tolist() for row in means]
            out.append(
                {
                    "role": role,
                    "mark_128": t + SHIFT[home],
                    "axis": ray,
                    "draws": counts,
                }
            )
        reports[home] = out
    return {
        "seed": SEED,
        "shots": SHOTS,
        "modulus": ORD,
        "clock_comparison": digest(HERE / "seam_ranges_source.json"),
        "preparation": digest(HERE / "seam_drive.json"),
        "scope": "Simulated count frequencies for coherent displacements of one quantum on average. Regular limiting field with controlled comparisons. Panels report about a common fiducial at L.",
        "categories": [
            "all_zero",
            "one_positive",
            "one_negative",
            "one_unlocated",
            "remaining",
        ],
        "panels": reports,
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
