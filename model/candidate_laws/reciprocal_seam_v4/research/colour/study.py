"""Static current comparisons at equal incidence, and controls on the v4 contact."""

import json
from itertools import product
from math import sqrt

import numpy as np

from ...charts import booked_generators
from ...dynamics import RATE, Sector

eye, kron = np.eye, np.kron
H = booked_generators()
METRIC = np.linalg.inv(2 * np.einsum("aij,bji->ab", H, H).real)
EPS = np.cross(eye(3)[:, None], eye(3)[None]).reshape(9, 3)
ODD = EPS / sqrt(2)
DET = EPS.ravel() / sqrt(6)


def currents():
    colour = H[:, :3, :3]
    exterior = ODD.T @ (kron(colour, eye(3)) + kron(eye(3), colour)) @ ODD
    tag = kron(exterior, eye(2)) + kron(eye(3), H[:, 3:, 3:])
    simple = colour - eye(3) / 3
    return simple, exterior - 2 * eye(3) / 3, tag


def contract(t):
    single = np.einsum("ab,aij,bjk->ik", METRIC, t, t)
    d = len(single)
    cross = 2 * np.einsum("ab,aij,bkl->ikjl", METRIC, t, t).reshape(d * d, d * d)
    return single, cross


def path(t, sign, minority=None):
    # Three occupied seats, two incidences each including empty neighbours.
    c, interaction = contract(t)
    d = len(c)
    base = 2 * (
        kron(c, eye(d * d)) + kron(eye(d), kron(c, eye(d))) + kron(eye(d * d), c)
    )
    a, b = sign * kron(interaction, eye(d)), sign * kron(eye(d), interaction)
    if minority is not None:
        # Group by colour word, then by location of the exceptional weak reading.
        ids = [
            int(
                np.dot(
                    [36, 6, 1],
                    2 * np.array(word)
                    + np.where(np.arange(3) == k, minority, 1 - minority),
                )
            )
            for word in product(range(3), repeat=3)
            for k in range(3)
        ]
        base, a, b = (m[np.ix_(ids, ids)] for m in (base, a, b))
    return base, base + a, base + a + b


def physical():
    # One colour contact joins two different odd pairs. Keep both output arms.
    frame = kron(kron(ODD, ODD), ODD)
    x = frame @ DET
    y = x.reshape([3] * 6).swapaxes(1, 2).ravel()
    sector = Sector(((0, 1),), {0: 1, 1: 2}, (0,))
    return [
        float(np.linalg.norm(frame.T @ (a * x + b * y)) ** 2)
        for a, b in map(sector.evolve, (0, 1, 2))
    ]


def switched():
    # Conditional comparison on the projected tags with one visit per edge.
    v = np.array([1, -2, 1]) / sqrt(6)
    a, b = eye(3)[[1, 0, 2]], eye(3)[[0, 2, 1]]
    u = np.cos(RATE) * eye(3) - 1j * np.sin(RATE) * a
    w = np.cos(RATE) * eye(3) - 1j * np.sin(RATE) * b
    return [
        list(abs(x) ** 2) + [float(abs(v @ x) ** 2)] for x in (v, w @ u @ v, u @ w @ v)
    ]


def run():
    c, dual, t = currents()
    static = {}
    for name, code, bit in (
        ("colour", c, None),
        ("dual", dual, None),
        ("N", t, 0),
        ("P", t, 1),
    ):
        for sign in (1, -1):
            floors = []
            for m in path(code, sign, bit):
                e = np.linalg.eigvalsh(m)
                floors.append([round(float(e[0]), 9), int(sum(e < e[0] + 1e-8))])
            static[name + ("+" if sign > 0 else "-")] = floors
    return dict(static=static, odd_survival=physical(), weak_and_return=switched())


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
