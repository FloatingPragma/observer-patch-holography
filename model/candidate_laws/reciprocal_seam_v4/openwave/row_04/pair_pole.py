"""A colour-pair transfer test and a two-overlap bound against free propagation."""

import json
from math import asin, cos, sqrt
from pathlib import Path

import numpy as np

from ...dynamics import Sector
from ..row_23 import mixed_probe as probe

OUT = Path(__file__).with_suffix(".json")


def path(size):
    edges = [(i, i + 1) for first in [0, 1] for i in range(first, size - 1, 2)]
    return Sector(edges, dict.fromkeys(range(size), 1) | {0: 2, 1: 3}, [0] * (size - 1))


def settings(sector, x, parity, taper=False):
    a, b = np.array([[w.index(k) for w in sector.words] for k in (2, 3)])
    i, j = np.minimum(a, b), np.maximum(a, b)
    u, v = probe.spin(x + 0.5j), probe.spin(x - 0.5j)
    z = (x * x - 1.25 + 2j * x) / (x * x - 1.25 - 2j * x)
    tail = (x * x - 0.25) / (x * x - 1.25 - 2j * x)
    w = z ** (i // 2 - 1) * tail ** (j // 2 - i // 2) * u ** (i % 2) * v ** (j % 2)
    w *= np.where(a < b, 1, parity)
    if taper:
        # Two clear cells, one at each end.
        q = i + j - 1
        w *= (
            q
            * (2 * len(sector.owners) - 4 - q)
            * ((i >= 2) & (j < len(sector.owners) - 2))
        )
    return a, b, w


def local():
    sector = probe.words(True)
    a, b, w = settings(sector, 1.5, 1)
    readings = probe.send(sector, w)[[0, 2, 3]]
    left = readings[:, (a == 10) & (b == 11)].ravel()
    right = readings[:, (a == 12) & (b == 13)].ravel()
    k = np.angle(right[0] / left[0])
    omega = -np.angle(left[1] / left[0])
    return dict(
        writes=[0, 2, 6],
        taps_10_11=probe.pack(left),
        taps_12_13=probe.pack(right),
        total_pitch=k,
        pair_angle=omega,
        free_floor=2 * asin((1 - cos(k / 2)) / 2),
    )


def packet(sector, x, parity):
    a, b, w = settings(sector, x, parity, True)
    shots = probe.send(sector, w)
    pos = {(i, j): r for r, (i, j) in enumerate(zip(a, b, strict=True))}
    start = shots[0]
    shifted = np.array(
        [
            start[pos[i - 2, j - 2]] if min(i, j) >= 2 else 0
            for i, j in zip(a, b, strict=True)
        ]
    )
    c = np.vdot(start, shifted).real
    t = np.vdot(start, shots[2]).real
    mean = abs(shots) ** 2
    return dict(
        x=x,
        symmetry=parity,
        writes=[0, 1, 2, 6],
        shift_bright=(1 + c) / 2,
        sweep_bright=(1 + t) / 2,
        free_ceiling=(1 - c) / 4 + sqrt((1 + c) / 2),
        linear_excess=t - 11 / 6 - 5 * c / 4,
        centre_cells=(mean @ ((a + b) / 4)).tolist(),
        close=(mean @ (abs(a - b) <= 3)).tolist(),
    )


def report():
    sector = path(32)
    return dict(
        scope="Supplied equal-charge A/B paths, 24 and 32 holders. Conditional exterior.",
        local=local(),
        launches=[packet(sector, x, p) for x, p in [(1.25, 1), (1.25, -1), (-1.25, 1)]],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
