"""Local checks of the commutator signs in the colour-vacuum proof.

Use two noncommuting faces and two path trees. These are derivative
checks at supplied smooth configurations, not samples of the vacuum.
"""

import json

import numpy as np
from colour_probe import dagger, generators
from scipy.linalg import expm

T = np.array(list(generators()))
LINKS = [(0, 1), (1, 4), (3, 4), (0, 3), (1, 2), (2, 5), (4, 5)]
FACES = [[1, 2, -3, -4], [5, 6, -7, -2]]
D = np.array([[1, 1, -1, -1, 0, 0, 0], [0, -1, 0, 0, 1, 1, -1]])
TREES = [
    {0: [], 1: [1], 2: [1, 5], 3: [4], 4: [4, 3]},
    {0: [], 1: [4, 3, -2], 2: [4, 3, 7, -6], 3: [1, 2, -3], 4: [1, 2]},
]


def product(u, path):
    out = np.eye(3, dtype=complex)
    for e in path:
        v = u[abs(e) - 1]
        out = out @ (dagger(v) if e < 0 else v)
    return out


def components(x):
    return 2 * np.einsum("aij,...ji->...a", T, x).imag


def fields(u, tree, g):
    r = [product(u, tree[i]) for i in (0, 1)]
    face = np.array([product(u, l) for l in FACES])
    v = np.linalg.norm(face - np.eye(3)) ** 2 / g**2
    return components(r @ face @ dagger(np.asarray(r))) / g, v


def displaced(u, tree, h, t):
    moved = []
    for i, (a, _) in enumerate(LINKS):
        r = product(u, tree[a])
        gen = dagger(r) @ np.einsum("a,aij->ij", h[i], T) @ r
        moved.append(expm(1j * t * gen) @ u[i])
    return np.array(moved)


def check(g):
    rng = np.random.default_rng(415)
    x = rng.standard_normal((len(LINKS), 8)) * 0.15
    h = rng.standard_normal(x.shape) * 0.25
    u = np.stack([expm(1j * g * mat) for mat in np.einsum("ea,aij->eij", x, T)])
    frame = np.stack(
        [
            expm(1j * mat)
            for mat in np.einsum("ea,aij->eij", rng.standard_normal((6, 8)), T)
        ]
    )
    frame[0] = np.eye(3)
    rotated = np.array(
        [frame[a] @ w @ dagger(frame[b]) for (a, b), w in zip(LINKS, u, strict=True)]
    )
    step = 1e-4
    tree = TREES[0]
    b, v = fields(rotated, tree, g)
    before = fields(displaced(rotated, tree, h, -g * step), tree, g)
    after = fields(displaced(rotated, tree, h, g * step), tree, g)
    db = (after[0] - before[0]) / (2 * step)
    dv = (after[1] - before[1]) / (2 * step)
    predicted = D @ h
    return {
        "g": g,
        "gauge_error": float(np.linalg.norm(fields(u, tree, g)[0] - b)),
        "path_change": float(np.linalg.norm(fields(rotated, TREES[1], g)[0] - b)),
        "field_error": float(np.linalg.norm(b - D @ x)),
        "magnetic_energy_error": float(abs(v - np.linalg.norm(D @ x) ** 2 / 2)),
        "commutator_error": float(np.linalg.norm(db - predicted)),
        "force_error": float(abs(dv - np.sum(b * predicted))),
        "opposite_sign_error": float(np.linalg.norm(db + predicted)),
    }


def report():
    return [check(2.0 ** (-j)) for j in (1, 3, 5, 7, 9)]


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
