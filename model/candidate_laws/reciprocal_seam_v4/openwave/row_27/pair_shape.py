"""Mixed colour comparisons and the remaining optical shape ambiguity."""

from hashlib import sha256
import json
from math import sqrt
from pathlib import Path

import numpy as np

from . import weak_clock as clock
from ..row_26 import one_visit

OUT = Path(__file__).with_suffix(".json")
ETA = 1 / 2
TILTS = (0, 1 / 4, 1 / 2)
SCALE = 10**12
SWAP = np.eye(9).reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)
U = (np.eye(9) + 1j * SWAP) / (1 + 1j)


def projector(v):
    return np.outer(v, np.conj(v))


MATCH = (
    sum(projector(np.kron(v, v)) for basis in one_visit.bases() for v in basis.T) / 4
)
HIT = np.kron(np.diag([0, 1, 0]), np.eye(3))


def tag(x, phase):
    return projector([sqrt(1 - x), phase * sqrt(x), 0])


def raw(rho):
    left = np.trace(rho.reshape(3, 3, 3, 3), axis1=1, axis2=3)
    right = np.trace(rho.reshape(3, 3, 3, 3), axis1=0, axis2=2)

    def probe(x, y, phase, effect, gate=U):
        a, b = tag(x, 1), tag(y, phase)
        pre = (1 - ETA) ** 2 * rho + ETA**2 * np.kron(a, b)
        pre += ETA * (1 - ETA) * (np.kron(a, right) + np.kron(left, b))
        return int(round(SCALE * np.trace(effect @ gate @ pre @ gate.conj().T).real))

    match = [[[probe(x, y, z, MATCH) for z in (1, -1)] for y in TILTS] for x in TILTS]
    hit = [
        [probe(TILTS[2], TILTS[2], z, HIT, gate) for z in (1j, -1j)]
        for gate in (U, U.conj())
    ]
    return dict(match=match, hit=hit)


def infer(table):
    """Use (1,1),(2,1),(1,2) only. Reserve the double high setting."""
    d = 2 * (1 - 2 * np.asarray(table) / SCALE) / ETA**2
    mixed = d - d[:1] - d[:, :1] + d[:1, :1]
    t = -mixed.sum(axis=2) / 4
    b = (mixed[:, :, 1] - mixed[:, :, 0]) / 4

    def tilt(i, j):
        h = t[i, j] / t[1, 1]
        k = (b[i, j] / b[1, 1]) ** 2 / h
        return (1 - k) / (h - k), h

    x, rx = tilt(2, 1)
    y, ry = tilt(1, 2)
    coefficient = t[1, 1] / (x * y)
    u, v = x * rx, y * ry
    fringe = coefficient * sqrt(u * v * (1 - u) * (1 - v))
    return np.array(
        [
            coefficient,
            x,
            y,
            u,
            v,
            coefficient * u * v,
            fringe,
            -2 * ETA**2 * fringe / coefficient,
        ]
    )


def optical_control():
    """Root of the folded Neumann problem, bracketed away from the flat root."""
    h = 2 * sqrt(2) - 2

    def shoot(a):
        b = (1 + h) * a - h * a**3
        c = (2 + h) * b - a - h * b**3
        return np.array([a, b, c]), (1 + h) * c - b - h * c**3

    lo, hi = 0.39285, 0.39286
    assert shoot(lo)[1] * shoot(hi)[1] < 0
    for _ in range(45):
        mid = (lo + hi) / 2
        if shoot(mid)[1] * shoot(lo)[1] <= 0:
            hi = mid
        else:
            lo = mid
    n = shoot(lo)[0]
    scale2 = 3 / sum(n**3)
    return dict(
        lapse=n.tolist(),
        gain_factor_squared=scale2,
        end_area_ratio=float((n[2] / n[0]) ** 2),
    )


def report():
    source = clock.OUT.read_bytes()
    data = json.loads(source)
    rows = {}
    for name in ["reference", *data["odd_slopes"]]:
        rho = np.eye(729) / 729
        if name != "reference":
            rho = rho + clock.marker(name) / 128
        edges = []
        for j in range(5):
            ids = np.moveaxis(clock.six.GRID, [j, j + 1], [0, 1]).reshape(9, -1)
            pair = np.einsum("ijk->ij", rho[ids[:, None], ids[None, :]])
            edges.append(raw(pair))
        rows[name] = edges
    return dict(
        chart=data["chart"],
        source_sha256=sha256(source).hexdigest(),
        unit=SCALE,
        tilts=TILTS,
        replace=ETA,
        arms=rows,
        synthetic=optical_control(),
    )


if __name__ == "__main__":
    print(json.dumps(report(), separators=(",", ":"), allow_nan=False))
